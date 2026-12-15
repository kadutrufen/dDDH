#!/usr/bin/env python3
"""Launch a command under /usr/bin/time -v while sampling total process-tree VmRSS."""

import json
import os
import re
import subprocess
import sys
import tempfile
import time


def collect_proc_snapshot():
    """Return (parent_map, rss_kb_map, comm_map) across readable /proc/<pid> entries."""
    parent_map = {}
    rss_kb_map = {}
    comm_map = {}
    for entry_name in os.listdir("/proc"):
        if not entry_name.isdigit():
            continue
        process_id = int(entry_name)
        status_path = f"/proc/{process_id}/status"
        try:
            with open(status_path, "r", encoding="utf-8", errors="ignore") as status_file:
                status_text = status_file.read()
        except OSError:
            continue
        ppid_match = re.search(r"(?m)^PPid:\s+(\d+)", status_text)
        rss_match = re.search(r"(?m)^VmRSS:\s+(\d+)\s+kB", status_text)
        name_match = re.search(r"(?m)^Name:\s+(.+)", status_text)
        if ppid_match:
            parent_map[process_id] = int(ppid_match.group(1))
        if rss_match:
            rss_kb_map[process_id] = int(rss_match.group(1))
        if name_match:
            comm_map[process_id] = name_match.group(1).strip()
    return parent_map, rss_kb_map, comm_map


def collect_descendant_pids(root_pid, parent_map):
    """Return set of root_pid and all recursive descendant PIDs."""
    children_by_parent = {}
    for child_pid, parent_pid in parent_map.items():
        children_by_parent.setdefault(parent_pid, []).append(child_pid)
    visited_pids = set()
    traversal_stack = [root_pid]
    while traversal_stack:
        current_pid = traversal_stack.pop()
        if current_pid in visited_pids:
            continue
        visited_pids.add(current_pid)
        for next_child in children_by_parent.get(current_pid, []):
            traversal_stack.append(next_child)
    return visited_pids


def parse_gnu_time_output(time_log_path):
    """Extract Maximum resident set size (kbytes) and Percent of CPU from /usr/bin/time -v."""
    ru_maxrss_kb = 0
    cpu_percent = 0.0
    if not os.path.isfile(time_log_path):
        return ru_maxrss_kb, cpu_percent
    with open(time_log_path, "r", encoding="utf-8", errors="ignore") as time_handle:
        time_text = time_handle.read()
    rss_match = re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)", time_text)
    cpu_match = re.search(r"Percent of CPU this job got:\s*([0-9.]+)%", time_text)
    if rss_match:
        ru_maxrss_kb = int(rss_match.group(1))
    if cpu_match:
        cpu_percent = float(cpu_match.group(1))
    return ru_maxrss_kb, cpu_percent


def execute_and_sample_command(command_tokens, interval_sec, metrics_json_path):
    """Run command_tokens under /usr/bin/time -v and sample aggregate tree RSS."""
    with tempfile.NamedTemporaryFile(prefix="dddh_time_", suffix=".log", delete=False) as temp_time:
        time_log_path = temp_time.name

    wrapped_command = ["/usr/bin/time", "-v", "-o", time_log_path] + command_tokens
    start_monotonic = time.monotonic()
    child_process = subprocess.Popen(wrapped_command)

    peak_tree_rss_kb = 0
    peak_dddh_core_rss_kb = 0
    peak_children_rss_kb = 0
    peak_process_count = 0
    sample_count = 0

    try:
        while child_process.poll() is None:
            parent_map, rss_kb_map, comm_map = collect_proc_snapshot()
            tree_pids = collect_descendant_pids(child_process.pid, parent_map)
            # Exclude /usr/bin/time wrapper itself when summing workload RSS
            workload_pids = [
                member_pid
                for member_pid in tree_pids
                if member_pid != child_process.pid and member_pid in rss_kb_map
            ]
            tree_rss_kb = sum(rss_kb_map.get(member_pid, 0) for member_pid in workload_pids)
            dddh_core_rss_kb = sum(
                rss_kb_map.get(member_pid, 0)
                for member_pid in workload_pids
                if comm_map.get(member_pid, "").startswith("dddh-core")
            )
            children_rss_kb = tree_rss_kb - dddh_core_rss_kb
            if tree_rss_kb > peak_tree_rss_kb:
                peak_tree_rss_kb = tree_rss_kb
            if dddh_core_rss_kb > peak_dddh_core_rss_kb:
                peak_dddh_core_rss_kb = dddh_core_rss_kb
            if children_rss_kb > peak_children_rss_kb:
                peak_children_rss_kb = children_rss_kb
            if len(workload_pids) > peak_process_count:
                peak_process_count = len(workload_pids)
            sample_count += 1
            time.sleep(interval_sec)

        exit_status = child_process.wait()
        wall_clock_sec = time.monotonic() - start_monotonic
        ru_maxrss_kb, cpu_percent = parse_gnu_time_output(time_log_path)
    finally:
        if os.path.exists(time_log_path):
            os.unlink(time_log_path)

    payload = {
        "exit_code": exit_status,
        "wall_clock_sec": round(wall_clock_sec, 4),
        "single_process_ru_maxrss_mb": round(ru_maxrss_kb / 1024.0, 2),
        "dddh_core_peak_rss_mb": round(peak_dddh_core_rss_kb / 1024.0, 2),
        "children_peak_rss_mb": round(peak_children_rss_kb / 1024.0, 2),
        "tree_aggregate_peak_rss_mb": round(peak_tree_rss_kb / 1024.0, 2),
        "peak_process_count": peak_process_count,
        "cpu_pct": round(cpu_percent, 1),
        "sample_count": sample_count,
    }
    with open(metrics_json_path, "w", encoding="utf-8") as metrics_handle:
        json.dump(payload, metrics_handle, indent=2)
    return exit_status


def main():
    if len(sys.argv) < 4 or sys.argv[2] != "--":
        sys.stderr.write("Usage: sample_process_tree_rss.py <metrics_json_out> -- <command...>\n")
        sys.exit(2)
    metrics_json_path = sys.argv[1]
    command_tokens = sys.argv[3:]
    exit_status = execute_and_sample_command(command_tokens, interval_sec=0.10, metrics_json_path=metrics_json_path)
    sys.exit(exit_status)


if __name__ == "__main__":
    main()
