#!/usr/bin/env python3
"""Lightweight stdlib-only validator for Bioconda meta.yaml schema and policy checks."""

import pathlib
import re
import sys


def strip_jinja_lines(raw_text):
    """Expand simple {% set key = value %} directives and strip Jinja blocks."""
    variables = {}
    cleaned_lines = []
    set_pattern = re.compile(r"^\s*\{%-?\s*set\s+([A-Za-z_][A-Za-z0-9_]*)\s*=\s*['\"]([^'\"]+)['\"]\s*-?%\}\s*$")
    for raw_line in raw_text.splitlines():
        set_match = set_pattern.match(raw_line)
        if set_match:
            variables[set_match.group(1)] = set_match.group(2)
            continue
        substituted = raw_line
        for variable_key, variable_value in variables.items():
            substituted = substituted.replace("{{ " + variable_key + " }}", variable_value)
            substituted = substituted.replace("{{ " + variable_key + "|lower }}", variable_value.lower())
        cleaned_lines.append(substituted)
    return variables, "\n".join(cleaned_lines)


def check_recipe(recipe_path_string):
    """Validate required Bioconda sections, fields, placeholders, and zero-R runtime."""
    recipe_path = pathlib.Path(recipe_path_string)
    if not recipe_path.is_file():
        return [f"Missing recipe file: {recipe_path_string}"]

    raw_text = recipe_path.read_text(encoding="utf-8")
    errors = []

    if "\t" in raw_text:
        errors.append("Recipe contains literal tab characters (YAML requires spaces).")

    variables, expanded_text = strip_jinja_lines(raw_text)
    if "name" not in variables or "version" not in variables:
        errors.append("Expected Jinja {% set name = ... %} and {% set version = ... %} headers.")

    top_level_sections = {}
    current_section = None
    in_block_scalar = False
    block_indent = 0
    for line_number, text_line in enumerate(expanded_text.splitlines(), start=1):
        stripped_line = text_line.strip()
        if not stripped_line or stripped_line.startswith("#"):
            continue
        indent_width = len(text_line) - len(text_line.lstrip(" "))
        if in_block_scalar:
            if indent_width > block_indent:
                top_level_sections[current_section].append(text_line)
                continue
            in_block_scalar = False
        if indent_width == 0:
            if not re.match(r"^[a-z_]+:\s*$", stripped_line):
                errors.append(f"Line {line_number}: unexpected top-level entry '{stripped_line}'.")
                continue
            section_name = stripped_line[:-1]
            if section_name in top_level_sections:
                errors.append(f"Line {line_number}: duplicate top-level section '{section_name}'.")
            top_level_sections[section_name] = []
            current_section = section_name
        else:
            if current_section is None:
                errors.append(f"Line {line_number}: indented line before first top-level section.")
                continue
            top_level_sections[current_section].append(text_line)
            if stripped_line.endswith("|") or stripped_line.endswith(">"):
                in_block_scalar = True
                block_indent = indent_width

    required_sections = ["package", "source", "build", "requirements", "test", "about", "extra"]
    for section_name in required_sections:
        if section_name not in top_level_sections:
            errors.append(f"Missing required top-level section '{section_name}:'.")

    if errors:
        return errors

    def get_section_text(section_key):
        return "\n".join(top_level_sections[section_key])

    checks = [
        ("package", r"(?m)^\s{2}name:\s*dddh\s*$", "package.name must resolve to 'dddh'"),
        ("package", r"(?m)^\s{2}version:\s*[0-9]+\.[0-9]+\.[0-9]+\s*$", "package.version must be semver"),
        ("source", r"(?m)^\s{2}url:\s*https://github\.com/kadutrufen/dDDH/archive/refs/tags/v[0-9.]+\.tar\.gz\s*$", "source.url must point to GitHub release tag archive"),
        ("source", r"(?m)^\s{2}sha256:\s*(TODO_FILL_SHA256_AFTER_TAG_V0_1_0|[0-9a-f]{64})\s*$", "source.sha256 must be a 64-hex digest or documented TODO placeholder"),
        ("build", r"(?m)^\s{2}number:\s*[0-9]+\s*$", "build.number must be an integer"),
        ("build", r"run_exports:", "build.run_exports is required by Bioconda"),
        ("build", r"pin_subpackage\(\s*name\s*,\s*max_pin=['\"]x\.x['\"]\s*\)", "build.run_exports must pin subpackage to max_pin='x.x'"),
        ("requirements", r"stdlib\(\s*['\"]c['\"]\s*\)", "requirements.build must declare stdlib('c')"),
        ("requirements", r"compiler\(\s*['\"]rust['\"]\s*\)", "requirements.build must declare compiler('rust')"),
        ("requirements", r"compiler\(\s*['\"]c['\"]\s*\)", "requirements.build must declare compiler('c')"),
        ("requirements", r"(?m)^\s{4}-\s*blast\s*>=2\.12\s*$", "requirements.run must declare blast >=2.12"),
        ("requirements", r"(?m)^\s{4}-\s*skani\s*>=0\.3\s*$", "requirements.run must declare skani >=0.3"),
        ("test", r"(?m)^\s{2}commands:\s*$", "test.commands section is required"),
        ("test", r"dddh\s+pair", "test.commands must exercise 'dddh pair'"),
        ("test", r"GGDC3_VALIDATED_N56", "test.commands must verify native GGDC3_VALIDATED_N56 output"),
        ("about", r"(?m)^\s{2}home:\s*https://", "about.home URL is required"),
        ("about", r"(?m)^\s{2}dev_url:\s*https://", "about.dev_url URL is required"),
        ("about", r"(?m)^\s{2}doc_url:\s*https://", "about.doc_url URL is required"),
        ("about", r"(?m)^\s{2}license:\s*MIT\s*$", "about.license must be MIT"),
        ("about", r"(?m)^\s{2}license_family:\s*MIT\s*$", "about.license_family must be MIT"),
        ("about", r"(?m)^\s{2}license_file:\s*LICENSE\s*$", "about.license_file must be LICENSE"),
        ("about", r"(?m)^\s{2}summary:\s*.+$", "about.summary is required"),
        ("extra", r"(?m)^\s{2}recipe-maintainers:\s*$", "extra.recipe-maintainers is required"),
        ("extra", r"(?m)^\s{4}-\s*kadutrufen\s*$", "extra.recipe-maintainers must list kadutrufen"),
    ]
    for section_key, pattern_regex, message_text in checks:
        if not re.search(pattern_regex, get_section_text(section_key)):
            errors.append(f"Schema failure: {message_text}.")

    if re.search(r"(?m)^\s{4}-\s*r-(base|data\.table|optparse|jsonlite)\b", get_section_text("requirements")):
        errors.append("Zero-R runtime violation: Bioconda requirements must not pull R packages.")

    return errors


def main():
    target_path = sys.argv[1] if len(sys.argv) > 1 else "05_admin/bioconda/meta.yaml"
    found_errors = check_recipe(target_path)
    if found_errors:
        for error_item in found_errors:
            print(f"FAIL: {error_item}", file=sys.stderr)
        sys.exit(1)
    print(f"PASS: Bioconda recipe schema & zero-R checks passed for {target_path}")


if __name__ == "__main__":
    main()
