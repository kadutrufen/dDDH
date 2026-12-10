//! GBDP greedy-with-trimming HSP overlap resolver and d0 / d4 / d6 distance math.

use std::collections::HashMap;

use crate::sha256_digest::compute_sha256_string;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TrimMode {
    BtopExact,
    BtopQueryOnly,
    IntervalProportional,
    IntervalQueryOnly,
    GreedyDrop,
}

impl TrimMode {
    pub fn as_str(self) -> &'static str {
        match self {
            TrimMode::BtopExact => "btop_exact",
            TrimMode::BtopQueryOnly => "btop_query_only",
            TrimMode::IntervalProportional => "interval_proportional",
            TrimMode::IntervalQueryOnly => "interval_query_only",
            TrimMode::GreedyDrop => "greedy_drop",
        }
    }

    pub fn from_str(mode_text: &str) -> Result<Self, String> {
        match mode_text.to_ascii_lowercase().as_str() {
            "btop" | "btop_exact" => Ok(TrimMode::BtopExact),
            "btop_query_only" | "query_only" => Ok(TrimMode::BtopQueryOnly),
            "interval" | "interval_proportional" => Ok(TrimMode::IntervalProportional),
            "interval_query_only" => Ok(TrimMode::IntervalQueryOnly),
            "greedy" | "greedy_drop" => Ok(TrimMode::GreedyDrop),
            other_mode => Err(format!(
                "Invalid --trim-mode '{}'; expected btop_exact | btop_query_only | interval_proportional | interval_query_only | greedy_drop",
                other_mode
            )),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HspLengthMetric {
    MeanSpan,
    QuerySpan,
    AlignmentLength,
}

impl HspLengthMetric {
    pub fn as_str(self) -> &'static str {
        match self {
            HspLengthMetric::MeanSpan => "mean_span",
            HspLengthMetric::QuerySpan => "query_span",
            HspLengthMetric::AlignmentLength => "aln_len",
        }
    }

    pub fn from_str(metric_text: &str) -> Result<Self, String> {
        match metric_text.to_ascii_lowercase().as_str() {
            "mean_span" | "mean" => Ok(HspLengthMetric::MeanSpan),
            "query_span" | "query" => Ok(HspLengthMetric::QuerySpan),
            "aln_len" | "aln" => Ok(HspLengthMetric::AlignmentLength),
            other_metric => Err(format!(
                "Invalid --hsp-len-metric '{}'; expected mean_span | query_span | aln_len",
                other_metric
            )),
        }
    }
}

#[derive(Clone, Debug)]
pub struct HspRecord {
    pub query_contig_id: String,
    pub subject_contig_id: String,
    #[allow(dead_code)]
    pub percent_identity: f64,
    pub alignment_length: u64,
    pub query_start: u64,
    pub query_end: u64,
    pub subject_start: u64,
    pub subject_end: u64,
    pub expect_value: f64,
    pub bit_score: f64,
    pub identical_count: u64,
    pub btop_operations: Option<String>,
}

impl HspRecord {
    pub fn query_low(&self) -> u64 {
        self.query_start.min(self.query_end)
    }
    pub fn query_high(&self) -> u64 {
        self.query_start.max(self.query_end)
    }
    pub fn subject_low(&self) -> u64 {
        self.subject_start.min(self.subject_end)
    }
    pub fn subject_high(&self) -> u64 {
        self.subject_start.max(self.subject_end)
    }
    pub fn is_query_reversed(&self) -> bool {
        self.query_start > self.query_end
    }
    pub fn is_subject_reversed(&self) -> bool {
        self.subject_start > self.subject_end
    }

    /// Parse a single BLAST tabular line (13 or 14 columns):
    /// qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore nident [btop]
    pub fn parse_tabular_line(tabular_line: &str) -> Result<Self, String> {
        let columns: Vec<&str> = tabular_line.split('\t').collect();
        if columns.len() < 13 {
            return Err(format!(
                "Expected >= 13 BLAST tabular columns, got {}: '{}'",
                columns.len(),
                tabular_line
            ));
        }
        let parse_integer = |column_index: usize, column_name: &str| -> Result<u64, String> {
            columns[column_index].trim().parse::<u64>().map_err(|parse_error| {
                format!(
                    "Invalid {} '{}' in BLAST row: {}",
                    column_name, columns[column_index], parse_error
                )
            })
        };
        let parse_float = |column_index: usize, column_name: &str| -> Result<f64, String> {
            columns[column_index].trim().parse::<f64>().map_err(|parse_error| {
                format!(
                    "Invalid {} '{}' in BLAST row: {}",
                    column_name, columns[column_index], parse_error
                )
            })
        };

        let btop_operations = if columns.len() >= 14 {
            let trimmed_btop = columns[13].trim();
            if trimmed_btop.is_empty() || trimmed_btop == "-" {
                None
            } else {
                Some(trimmed_btop.to_string())
            }
        } else {
            None
        };

        Ok(Self {
            query_contig_id: columns[0].trim().to_string(),
            subject_contig_id: columns[1].trim().to_string(),
            percent_identity: parse_float(2, "pident")?,
            alignment_length: parse_integer(3, "length")?,
            query_start: parse_integer(6, "qstart")?,
            query_end: parse_integer(7, "qend")?,
            subject_start: parse_integer(8, "sstart")?,
            subject_end: parse_integer(9, "send")?,
            expect_value: parse_float(10, "evalue")?,
            bit_score: parse_float(11, "bitscore")?,
            identical_count: parse_integer(12, "nident")?,
            btop_operations,
        })
    }
}

/// Sorted, merged set of disjoint 1-based closed intervals `[range_start, range_end]`.
#[derive(Clone, Debug, Default)]
pub struct IntervalSet {
    intervals: Vec<(u64, u64)>,
}

impl IntervalSet {
    #[allow(dead_code)]
    pub fn new() -> Self {
        Self {
            intervals: Vec::new(),
        }
    }

    pub fn overlaps(&self, range_start: u64, range_end: u64) -> bool {
        if range_start > range_end {
            return false;
        }
        for &(interval_start, interval_end) in &self.intervals {
            if interval_end < range_start {
                continue;
            }
            if interval_start > range_end {
                break;
            }
            return true;
        }
        false
    }

    /// Return all claimed sub-intervals intersecting `[range_start, range_end]`, clipped to those bounds.
    pub fn find_intersections(&self, range_start: u64, range_end: u64) -> Vec<(u64, u64)> {
        if range_start > range_end {
            return Vec::new();
        }
        let mut overlapping_pieces = Vec::new();
        for &(interval_start, interval_end) in &self.intervals {
            if interval_end < range_start {
                continue;
            }
            if interval_start > range_end {
                break;
            }
            overlapping_pieces.push((
                interval_start.max(range_start),
                interval_end.min(range_end),
            ));
        }
        overlapping_pieces
    }

    /// Subtract all claimed intervals from closed interval `[range_start, range_end]`.
    pub fn subtract(&self, range_start: u64, range_end: u64) -> Vec<(u64, u64)> {
        if range_start > range_end {
            return Vec::new();
        }
        let mut remaining_pieces = Vec::new();
        let mut cursor_position = range_start;
        for &(interval_start, interval_end) in &self.intervals {
            if interval_end < cursor_position {
                continue;
            }
            if interval_start > range_end {
                break;
            }
            if interval_start > cursor_position {
                remaining_pieces.push((cursor_position, interval_start - 1));
            }
            if interval_end >= range_end {
                return remaining_pieces;
            }
            cursor_position = interval_end + 1;
        }
        if cursor_position <= range_end {
            remaining_pieces.push((cursor_position, range_end));
        }
        remaining_pieces
    }

    /// Insert closed interval `[range_start, range_end]` while preserving sorted disjoint invariant.
    pub fn insert(&mut self, range_start: u64, range_end: u64) {
        if range_start > range_end {
            return;
        }
        self.intervals.push((range_start, range_end));
        self.intervals.sort_unstable();
        let mut merged_intervals: Vec<(u64, u64)> = Vec::with_capacity(self.intervals.len());
        for (interval_start, interval_end) in self.intervals.drain(..) {
            if let Some(last_interval) = merged_intervals.last_mut() {
                if interval_start <= last_interval.1.saturating_add(1) {
                    last_interval.1 = last_interval.1.max(interval_end);
                    continue;
                }
            }
            merged_intervals.push((interval_start, interval_end));
        }
        self.intervals = merged_intervals;
    }

    pub fn count_total_covered_bases(&self) -> u64 {
        self.intervals
            .iter()
            .map(|&(interval_start, interval_end)| interval_end - interval_start + 1)
            .sum()
    }
}

#[derive(Clone, Debug)]
struct BtopRun {
    column_start: u64,
    column_end: u64,
    operation_kind: BtopOperationKind,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum BtopOperationKind {
    Match {
        query_start: u64,
        query_step: i64,
        subject_start: u64,
        subject_step: i64,
    },
    Mismatch {
        query_position: u64,
        subject_position: u64,
    },
    GapInQuery {
        subject_position: u64,
    },
    GapInSubject {
        query_position: u64,
    },
}

fn parse_btop_runs(hsp_record: &HspRecord, btop_text: &str) -> Result<(Vec<BtopRun>, u64), String> {
    let query_step: i64 = if hsp_record.query_start <= hsp_record.query_end {
        1
    } else {
        -1
    };
    let subject_step: i64 = if hsp_record.subject_start <= hsp_record.subject_end {
        1
    } else {
        -1
    };
    let mut query_cursor = hsp_record.query_start as i64;
    let mut subject_cursor = hsp_record.subject_start as i64;
    let mut column_cursor = 0u64;

    let btop_bytes = btop_text.as_bytes();
    let mut byte_index = 0usize;
    let mut parsed_runs = Vec::new();

    while byte_index < btop_bytes.len() {
        if btop_bytes[byte_index].is_ascii_digit() {
            let number_start = byte_index;
            while byte_index < btop_bytes.len() && btop_bytes[byte_index].is_ascii_digit() {
                byte_index += 1;
            }
            let match_length: u64 = std::str::from_utf8(&btop_bytes[number_start..byte_index])
                .map_err(|utf8_error| format!("Invalid UTF-8 in btop: {}", utf8_error))?
                .parse::<u64>()
                .map_err(|parse_error| {
                    format!("Invalid integer in btop '{}': {}", btop_text, parse_error)
                })?;
            if match_length > 0 {
                parsed_runs.push(BtopRun {
                    column_start: column_cursor,
                    column_end: column_cursor + match_length,
                    operation_kind: BtopOperationKind::Match {
                        query_start: query_cursor as u64,
                        query_step,
                        subject_start: subject_cursor as u64,
                        subject_step,
                    },
                });
                column_cursor += match_length;
                query_cursor += (match_length as i64) * query_step;
                subject_cursor += (match_length as i64) * subject_step;
            }
        } else {
            if byte_index + 1 >= btop_bytes.len() {
                return Err(format!("Truncated 2-char token at end of btop '{}'", btop_text));
            }
            let query_char = btop_bytes[byte_index];
            let subject_char = btop_bytes[byte_index + 1];
            byte_index += 2;
            match (query_char == b'-', subject_char == b'-') {
                (true, false) => {
                    parsed_runs.push(BtopRun {
                        column_start: column_cursor,
                        column_end: column_cursor + 1,
                        operation_kind: BtopOperationKind::GapInQuery {
                            subject_position: subject_cursor as u64,
                        },
                    });
                    subject_cursor += subject_step;
                }
                (false, true) => {
                    parsed_runs.push(BtopRun {
                        column_start: column_cursor,
                        column_end: column_cursor + 1,
                        operation_kind: BtopOperationKind::GapInSubject {
                            query_position: query_cursor as u64,
                        },
                    });
                    query_cursor += query_step;
                }
                (false, false) => {
                    parsed_runs.push(BtopRun {
                        column_start: column_cursor,
                        column_end: column_cursor + 1,
                        operation_kind: BtopOperationKind::Mismatch {
                            query_position: query_cursor as u64,
                            subject_position: subject_cursor as u64,
                        },
                    });
                    query_cursor += query_step;
                    subject_cursor += subject_step;
                }
                (true, true) => {
                    return Err(format!("Invalid '--' token in btop '{}'", btop_text));
                }
            }
            column_cursor += 1;
        }
    }

    let expected_query_cursor = hsp_record.query_end as i64 + query_step;
    let expected_subject_cursor = hsp_record.subject_end as i64 + subject_step;
    if query_cursor != expected_query_cursor || subject_cursor != expected_subject_cursor {
        return Err(format!(
            "BTOP coordinate mismatch for {}:{}..{} vs {}:{}..{} (got query={}, subject={}, expected {}, {})",
            hsp_record.query_contig_id,
            hsp_record.query_start,
            hsp_record.query_end,
            hsp_record.subject_contig_id,
            hsp_record.subject_start,
            hsp_record.subject_end,
            query_cursor,
            subject_cursor,
            expected_query_cursor,
            expected_subject_cursor
        ));
    }

    Ok((parsed_runs, column_cursor))
}

fn extract_coordinate_range_from_run(
    run_start: u64,
    step_direction: i64,
    offset_start: u64,
    offset_end_exclusive: u64,
) -> (u64, u64) {
    let first_coord = (run_start as i64 + (offset_start as i64) * step_direction) as u64;
    let last_coord =
        (run_start as i64 + ((offset_end_exclusive - 1) as i64) * step_direction) as u64;
    (first_coord.min(last_coord), first_coord.max(last_coord))
}

fn map_coordinate_subrange_to_columns(
    column_start: u64,
    run_start: u64,
    step_direction: i64,
    run_length: u64,
    subrange_low: u64,
    subrange_high: u64,
) -> (u64, u64) {
    if step_direction > 0 {
        let offset_start = subrange_low - run_start;
        let offset_end = subrange_high - run_start + 1;
        (column_start + offset_start, column_start + offset_end)
    } else {
        let offset_start = run_start - subrange_high;
        let offset_end = run_start - subrange_low + 1;
        debug_assert!(offset_end <= run_length);
        (column_start + offset_start, column_start + offset_end)
    }
}

fn merge_half_open_intervals(mut raw_intervals: Vec<(u64, u64)>) -> Vec<(u64, u64)> {
    if raw_intervals.is_empty() {
        return raw_intervals;
    }
    raw_intervals.sort_unstable();
    let mut merged_intervals: Vec<(u64, u64)> = Vec::with_capacity(raw_intervals.len());
    for (interval_start, interval_end) in raw_intervals {
        if interval_start >= interval_end {
            continue;
        }
        if let Some(last_interval) = merged_intervals.last_mut() {
            if interval_start <= last_interval.1 {
                last_interval.1 = last_interval.1.max(interval_end);
                continue;
            }
        }
        merged_intervals.push((interval_start, interval_end));
    }
    merged_intervals
}

fn complement_half_open_intervals(
    total_columns: u64,
    excluded_intervals: &[(u64, u64)],
) -> Vec<(u64, u64)> {
    let mut surviving_intervals = Vec::new();
    let mut column_cursor = 0u64;
    for &(excluded_start, excluded_end) in excluded_intervals {
        if excluded_start > column_cursor {
            surviving_intervals.push((column_cursor, excluded_start.min(total_columns)));
        }
        if excluded_end > column_cursor {
            column_cursor = excluded_end;
        }
        if column_cursor >= total_columns {
            return surviving_intervals;
        }
    }
    if column_cursor < total_columns {
        surviving_intervals.push((column_cursor, total_columns));
    }
    surviving_intervals
}

#[derive(Clone, Debug)]
struct SurvivingPiece {
    query_low: u64,
    query_high: u64,
    subject_low: u64,
    subject_high: u64,
    query_span: u64,
    subject_span: u64,
    alignment_length: u64,
    identical_bases: f64,
}

fn compute_segment_length(
    length_metric: HspLengthMetric,
    query_span: u64,
    subject_span: u64,
    alignment_length: u64,
) -> f64 {
    match length_metric {
        HspLengthMetric::MeanSpan => 0.5 * (query_span as f64 + subject_span as f64),
        HspLengthMetric::QuerySpan => query_span as f64,
        HspLengthMetric::AlignmentLength => alignment_length as f64,
    }
}

fn trim_hsp_btop_exact(
    hsp_record: &HspRecord,
    btop_text: &str,
    claimed_query_intervals: &IntervalSet,
    claimed_subject_intervals: &IntervalSet,
) -> Result<Vec<SurvivingPiece>, String> {
    let (parsed_runs, total_columns) = parse_btop_runs(hsp_record, btop_text)?;
    let mut excluded_columns: Vec<(u64, u64)> = Vec::new();

    for current_run in &parsed_runs {
        match current_run.operation_kind {
            BtopOperationKind::Match {
                query_start,
                query_step,
                subject_start,
                subject_step,
            } => {
                let run_length = current_run.column_end - current_run.column_start;
                let (query_range_low, query_range_high) =
                    extract_coordinate_range_from_run(query_start, query_step, 0, run_length);
                for (overlap_query_low, overlap_query_high) in
                    claimed_query_intervals.find_intersections(query_range_low, query_range_high)
                {
                    excluded_columns.push(map_coordinate_subrange_to_columns(
                        current_run.column_start,
                        query_start,
                        query_step,
                        run_length,
                        overlap_query_low,
                        overlap_query_high,
                    ));
                }
                let (subject_range_low, subject_range_high) =
                    extract_coordinate_range_from_run(subject_start, subject_step, 0, run_length);
                for (overlap_subject_low, overlap_subject_high) in
                    claimed_subject_intervals.find_intersections(subject_range_low, subject_range_high)
                {
                    excluded_columns.push(map_coordinate_subrange_to_columns(
                        current_run.column_start,
                        subject_start,
                        subject_step,
                        run_length,
                        overlap_subject_low,
                        overlap_subject_high,
                    ));
                }
            }
            BtopOperationKind::Mismatch {
                query_position,
                subject_position,
            } => {
                if claimed_query_intervals.overlaps(query_position, query_position)
                    || claimed_subject_intervals.overlaps(subject_position, subject_position)
                {
                    excluded_columns.push((current_run.column_start, current_run.column_end));
                }
            }
            BtopOperationKind::GapInQuery { subject_position } => {
                if claimed_subject_intervals.overlaps(subject_position, subject_position) {
                    excluded_columns.push((current_run.column_start, current_run.column_end));
                }
            }
            BtopOperationKind::GapInSubject { query_position } => {
                if claimed_query_intervals.overlaps(query_position, query_position) {
                    excluded_columns.push((current_run.column_start, current_run.column_end));
                }
            }
        }
    }

    let merged_excluded = merge_half_open_intervals(excluded_columns);
    let surviving_column_slices = complement_half_open_intervals(total_columns, &merged_excluded);

    let mut surviving_pieces = Vec::new();
    let mut scan_run_index = 0usize;

    for (slice_start, slice_end) in surviving_column_slices {
        while scan_run_index < parsed_runs.len()
            && parsed_runs[scan_run_index].column_end <= slice_start
        {
            scan_run_index += 1;
        }
        let mut active_run_index = scan_run_index;
        let mut identical_count = 0u64;
        let mut query_span = 0u64;
        let mut subject_span = 0u64;
        let mut piece_query_low = u64::MAX;
        let mut piece_query_high = 0u64;
        let mut piece_subject_low = u64::MAX;
        let mut piece_subject_high = 0u64;
        let mut first_non_gap_column: Option<u64> = None;
        let mut last_non_gap_column_exclusive: u64 = 0;

        while active_run_index < parsed_runs.len()
            && parsed_runs[active_run_index].column_start < slice_end
        {
            let active_run = &parsed_runs[active_run_index];
            let clipped_start = slice_start.max(active_run.column_start);
            let clipped_end = slice_end.min(active_run.column_end);
            if clipped_start < clipped_end {
                let offset_start = clipped_start - active_run.column_start;
                let offset_end = clipped_end - active_run.column_start;
                let column_count = clipped_end - clipped_start;
                match active_run.operation_kind {
                    BtopOperationKind::Match {
                        query_start,
                        query_step,
                        subject_start,
                        subject_step,
                    } => {
                        let (coord_query_low, coord_query_high) = extract_coordinate_range_from_run(
                            query_start,
                            query_step,
                            offset_start,
                            offset_end,
                        );
                        let (coord_subject_low, coord_subject_high) = extract_coordinate_range_from_run(
                            subject_start,
                            subject_step,
                            offset_start,
                            offset_end,
                        );
                        piece_query_low = piece_query_low.min(coord_query_low);
                        piece_query_high = piece_query_high.max(coord_query_high);
                        piece_subject_low = piece_subject_low.min(coord_subject_low);
                        piece_subject_high = piece_subject_high.max(coord_subject_high);
                        query_span += column_count;
                        subject_span += column_count;
                        identical_count += column_count;
                        if first_non_gap_column.is_none() {
                            first_non_gap_column = Some(clipped_start);
                        }
                        last_non_gap_column_exclusive = clipped_end;
                    }
                    BtopOperationKind::Mismatch {
                        query_position,
                        subject_position,
                    } => {
                        piece_query_low = piece_query_low.min(query_position);
                        piece_query_high = piece_query_high.max(query_position);
                        piece_subject_low = piece_subject_low.min(subject_position);
                        piece_subject_high = piece_subject_high.max(subject_position);
                        query_span += 1;
                        subject_span += 1;
                        if first_non_gap_column.is_none() {
                            first_non_gap_column = Some(clipped_start);
                        }
                        last_non_gap_column_exclusive = clipped_end;
                    }
                    BtopOperationKind::GapInQuery { subject_position } => {
                        if first_non_gap_column.is_some() {
                            piece_subject_low = piece_subject_low.min(subject_position);
                            piece_subject_high = piece_subject_high.max(subject_position);
                            subject_span += 1;
                        }
                    }
                    BtopOperationKind::GapInSubject { query_position } => {
                        if first_non_gap_column.is_some() {
                            piece_query_low = piece_query_low.min(query_position);
                            piece_query_high = piece_query_high.max(query_position);
                            query_span += 1;
                        }
                    }
                }
            }
            active_run_index += 1;
        }

        if let Some(first_nongap_col) = first_non_gap_column {
            if last_non_gap_column_exclusive < slice_end {
                piece_query_low = u64::MAX;
                piece_query_high = 0;
                piece_subject_low = u64::MAX;
                piece_subject_high = 0;
                query_span = 0;
                subject_span = 0;
                identical_count = 0;
                let mut rescan_index = scan_run_index;
                while rescan_index < parsed_runs.len()
                    && parsed_runs[rescan_index].column_start < last_non_gap_column_exclusive
                {
                    let active_run = &parsed_runs[rescan_index];
                    let clipped_start = first_nongap_col.max(active_run.column_start);
                    let clipped_end = last_non_gap_column_exclusive.min(active_run.column_end);
                    if clipped_start < clipped_end {
                        let offset_start = clipped_start - active_run.column_start;
                        let offset_end = clipped_end - active_run.column_start;
                        let column_count = clipped_end - clipped_start;
                        match active_run.operation_kind {
                            BtopOperationKind::Match {
                                query_start,
                                query_step,
                                subject_start,
                                subject_step,
                            } => {
                                let (coord_query_low, coord_query_high) =
                                    extract_coordinate_range_from_run(
                                        query_start,
                                        query_step,
                                        offset_start,
                                        offset_end,
                                    );
                                let (coord_subject_low, coord_subject_high) =
                                    extract_coordinate_range_from_run(
                                        subject_start,
                                        subject_step,
                                        offset_start,
                                        offset_end,
                                    );
                                piece_query_low = piece_query_low.min(coord_query_low);
                                piece_query_high = piece_query_high.max(coord_query_high);
                                piece_subject_low = piece_subject_low.min(coord_subject_low);
                                piece_subject_high = piece_subject_high.max(coord_subject_high);
                                query_span += column_count;
                                subject_span += column_count;
                                identical_count += column_count;
                            }
                            BtopOperationKind::Mismatch {
                                query_position,
                                subject_position,
                            } => {
                                piece_query_low = piece_query_low.min(query_position);
                                piece_query_high = piece_query_high.max(query_position);
                                piece_subject_low = piece_subject_low.min(subject_position);
                                piece_subject_high = piece_subject_high.max(subject_position);
                                query_span += 1;
                                subject_span += 1;
                            }
                            BtopOperationKind::GapInQuery { subject_position } => {
                                piece_subject_low = piece_subject_low.min(subject_position);
                                piece_subject_high = piece_subject_high.max(subject_position);
                                subject_span += 1;
                            }
                            BtopOperationKind::GapInSubject { query_position } => {
                                piece_query_low = piece_query_low.min(query_position);
                                piece_query_high = piece_query_high.max(query_position);
                                query_span += 1;
                            }
                        }
                    }
                    rescan_index += 1;
                }
            }
            if query_span > 0 && subject_span > 0 {
                let alignment_length = last_non_gap_column_exclusive - first_nongap_col;
                surviving_pieces.push(SurvivingPiece {
                    query_low: piece_query_low,
                    query_high: piece_query_high,
                    subject_low: piece_subject_low,
                    subject_high: piece_subject_high,
                    query_span,
                    subject_span,
                    alignment_length,
                    identical_bases: identical_count as f64,
                });
            }
        }
    }

    Ok(surviving_pieces)
}

fn map_linear_coordinates(
    source_start: u64,
    source_end: u64,
    source_bound_low: u64,
    source_bound_high: u64,
    target_bound_low: u64,
    target_bound_high: u64,
    opposite_orientation: bool,
) -> (u64, u64) {
    let source_total = (source_bound_high - source_bound_low + 1) as f64;
    let target_total = (target_bound_high - target_bound_low + 1) as f64;
    let fraction_start = (source_start - source_bound_low) as f64 / source_total;
    let fraction_end = (source_end - source_bound_low + 1) as f64 / source_total;

    if !opposite_orientation {
        let offset_start = (fraction_start * target_total).floor() as u64;
        let offset_end = (fraction_end * target_total).ceil().max(1.0) as u64;
        let mapped_start = (target_bound_low + offset_start).min(target_bound_high);
        let mapped_end = (target_bound_low + offset_end.saturating_sub(1))
            .min(target_bound_high)
            .max(mapped_start);
        (mapped_start, mapped_end)
    } else {
        let offset_start = (fraction_start * target_total).floor() as u64;
        let offset_end = (fraction_end * target_total).ceil().max(1.0) as u64;
        let mapped_end = target_bound_high
            .saturating_sub(offset_start)
            .max(target_bound_low);
        let mapped_start = target_bound_high
            .saturating_add(1)
            .saturating_sub(offset_end)
            .max(target_bound_low)
            .min(mapped_end);
        (mapped_start, mapped_end)
    }
}

fn trim_hsp_interval_proportional(
    hsp_record: &HspRecord,
    claimed_query_intervals: &IntervalSet,
    claimed_subject_intervals: &IntervalSet,
) -> Vec<SurvivingPiece> {
    let query_bound_low = hsp_record.query_low();
    let query_bound_high = hsp_record.query_high();
    let subject_bound_low = hsp_record.subject_low();
    let subject_bound_high = hsp_record.subject_high();
    if query_bound_low > query_bound_high || subject_bound_low > subject_bound_high {
        return Vec::new();
    }

    let query_total = (query_bound_high - query_bound_low + 1) as f64;
    let subject_total = (subject_bound_high - subject_bound_low + 1) as f64;
    let opposite_strands = hsp_record.is_query_reversed() ^ hsp_record.is_subject_reversed();

    let mut surviving_pieces = Vec::new();
    for (query_piece_low, query_piece_high) in
        claimed_query_intervals.subtract(query_bound_low, query_bound_high)
    {
        let (mapped_subject_low, mapped_subject_high) = map_linear_coordinates(
            query_piece_low,
            query_piece_high,
            query_bound_low,
            query_bound_high,
            subject_bound_low,
            subject_bound_high,
            opposite_strands,
        );
        for (subject_final_low, subject_final_high) in
            claimed_subject_intervals.subtract(mapped_subject_low, mapped_subject_high)
        {
            let (mapped_query_low, mapped_query_high) = map_linear_coordinates(
                subject_final_low,
                subject_final_high,
                subject_bound_low,
                subject_bound_high,
                query_bound_low,
                query_bound_high,
                opposite_strands,
            );
            let query_final_low = mapped_query_low.max(query_piece_low).min(query_piece_high);
            let query_final_high = mapped_query_high.max(query_final_low).min(query_piece_high);
            let query_span = query_final_high - query_final_low + 1;
            let subject_span = subject_final_high - subject_final_low + 1;
            let surviving_fraction =
                0.5 * ((query_span as f64 / query_total) + (subject_span as f64 / subject_total));
            let alignment_length = ((hsp_record.alignment_length as f64) * surviving_fraction)
                .round()
                .max(1.0) as u64;
            let maximum_identities = query_span.min(subject_span) as f64;
            let identical_bases = ((hsp_record.identical_count as f64) * surviving_fraction)
                .clamp(0.0, maximum_identities);
            surviving_pieces.push(SurvivingPiece {
                query_low: query_final_low,
                query_high: query_final_high,
                subject_low: subject_final_low,
                subject_high: subject_final_high,
                query_span,
                subject_span,
                alignment_length,
                identical_bases,
            });
        }
    }
    surviving_pieces
}

#[derive(Clone, Debug, Default)]
pub struct DirectionalStats {
    pub raw_hsp_count: usize,
    pub trimmed_hsp_count: usize,
    pub trimmed_length_sum: f64,
    pub identical_bases_sum: f64,
    pub query_covered_bases: u64,
    pub subject_covered_bases: u64,
    pub trimmed_segments: Vec<(f64, f64)>,
}

pub fn resolve_overlaps(
    hsp_records: &[HspRecord],
    trim_mode: TrimMode,
    length_metric: HspLengthMetric,
    minimum_hsp_length: u64,
) -> Result<DirectionalStats, String> {
    let mut sorted_hsps: Vec<&HspRecord> = hsp_records.iter().collect();
    sorted_hsps.sort_by(|left_hsp, right_hsp| {
        right_hsp
            .bit_score
            .total_cmp(&left_hsp.bit_score)
            .then_with(|| left_hsp.expect_value.total_cmp(&right_hsp.expect_value))
            .then_with(|| right_hsp.identical_count.cmp(&left_hsp.identical_count))
            .then_with(|| right_hsp.alignment_length.cmp(&left_hsp.alignment_length))
            .then_with(|| left_hsp.query_contig_id.cmp(&right_hsp.query_contig_id))
            .then_with(|| left_hsp.query_low().cmp(&right_hsp.query_low()))
            .then_with(|| left_hsp.subject_contig_id.cmp(&right_hsp.subject_contig_id))
            .then_with(|| left_hsp.subject_low().cmp(&right_hsp.subject_low()))
            .then_with(|| {
                left_hsp
                    .is_subject_reversed()
                    .cmp(&right_hsp.is_subject_reversed())
            })
    });

    let mut claimed_query_map: HashMap<String, IntervalSet> = HashMap::new();
    let mut claimed_subject_map: HashMap<String, IntervalSet> = HashMap::new();
    let empty_subject_intervals = IntervalSet::default();

    let mut trimmed_hsp_count = 0usize;
    let mut trimmed_length_sum = 0.0f64;
    let mut identical_bases_sum = 0.0f64;
    let mut trimmed_segments: Vec<(f64, f64)> = Vec::new();

    for hsp_record in sorted_hsps {
        let claimed_query_intervals = claimed_query_map
            .entry(hsp_record.query_contig_id.clone())
            .or_default();
        let claimed_subject_intervals = claimed_subject_map
            .entry(hsp_record.subject_contig_id.clone())
            .or_default();

        let surviving_pieces = match trim_mode {
            TrimMode::GreedyDrop => {
                if claimed_query_intervals.overlaps(hsp_record.query_low(), hsp_record.query_high())
                    || claimed_subject_intervals
                        .overlaps(hsp_record.subject_low(), hsp_record.subject_high())
                {
                    Vec::new()
                } else {
                    let query_span = hsp_record.query_high() - hsp_record.query_low() + 1;
                    let subject_span = hsp_record.subject_high() - hsp_record.subject_low() + 1;
                    let maximum_identities = query_span.min(subject_span) as f64;
                    vec![SurvivingPiece {
                        query_low: hsp_record.query_low(),
                        query_high: hsp_record.query_high(),
                        subject_low: hsp_record.subject_low(),
                        subject_high: hsp_record.subject_high(),
                        query_span,
                        subject_span,
                        alignment_length: hsp_record.alignment_length,
                        identical_bases: (hsp_record.identical_count as f64)
                            .min(maximum_identities),
                    }]
                }
            }
            TrimMode::IntervalProportional => trim_hsp_interval_proportional(
                hsp_record,
                claimed_query_intervals,
                claimed_subject_intervals,
            ),
            TrimMode::IntervalQueryOnly => trim_hsp_interval_proportional(
                hsp_record,
                claimed_query_intervals,
                &empty_subject_intervals,
            ),
            TrimMode::BtopExact => {
                if let Some(ref btop_text) = hsp_record.btop_operations {
                    trim_hsp_btop_exact(
                        hsp_record,
                        btop_text,
                        claimed_query_intervals,
                        claimed_subject_intervals,
                    )?
                } else {
                    trim_hsp_interval_proportional(
                        hsp_record,
                        claimed_query_intervals,
                        claimed_subject_intervals,
                    )
                }
            }
            TrimMode::BtopQueryOnly => {
                if let Some(ref btop_text) = hsp_record.btop_operations {
                    trim_hsp_btop_exact(
                        hsp_record,
                        btop_text,
                        claimed_query_intervals,
                        &empty_subject_intervals,
                    )?
                } else {
                    trim_hsp_interval_proportional(
                        hsp_record,
                        claimed_query_intervals,
                        &empty_subject_intervals,
                    )
                }
            }
        };

        for piece in surviving_pieces {
            let segment_length = compute_segment_length(
                length_metric,
                piece.query_span,
                piece.subject_span,
                piece.alignment_length,
            );
            if segment_length < (minimum_hsp_length as f64) {
                continue;
            }
            let clamped_identities = piece.identical_bases.min(segment_length).max(0.0);
            claimed_query_intervals.insert(piece.query_low, piece.query_high);
            claimed_subject_intervals.insert(piece.subject_low, piece.subject_high);
            trimmed_hsp_count += 1;
            trimmed_length_sum += segment_length;
            identical_bases_sum += clamped_identities;
            trimmed_segments.push((segment_length, clamped_identities));
        }
    }

    let query_covered_bases = claimed_query_map
        .values()
        .map(|interval_set| interval_set.count_total_covered_bases())
        .sum();
    let subject_covered_bases = claimed_subject_map
        .values()
        .map(|interval_set| interval_set.count_total_covered_bases())
        .sum();

    Ok(DirectionalStats {
        raw_hsp_count: hsp_records.len(),
        trimmed_hsp_count,
        trimmed_length_sum,
        identical_bases_sum,
        query_covered_bases,
        subject_covered_bases,
        trimmed_segments,
    })
}

#[derive(Clone, Debug)]
pub struct GbdpMetrics {
    pub distance_d0: f64,
    pub distance_d4: f64,
    pub distance_d6: f64,
    pub total_trimmed_length: f64,
    pub total_identical_bases: f64,
    pub raw_hsp_count: usize,
    pub trimmed_hsp_count: usize,
    pub first_genome_coverage: f64,
    pub second_genome_coverage: f64,
    pub mean_coverage: f64,
    pub hsp_identity_percentage: f64,
}

pub fn compute_gbdp_distances(
    first_genome_length: u64,
    second_genome_length: u64,
    forward_stats: &DirectionalStats,
    reverse_stats: &DirectionalStats,
) -> GbdpMetrics {
    let combined_genome_length = (first_genome_length + second_genome_length) as f64;
    let total_trimmed_length = forward_stats.trimmed_length_sum + reverse_stats.trimmed_length_sum;
    let total_identical_bases =
        forward_stats.identical_bases_sum + reverse_stats.identical_bases_sum;

    let distance_d0 = if combined_genome_length > 0.0 {
        (1.0 - (total_trimmed_length / combined_genome_length)).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let distance_d4 = if total_trimmed_length > 0.0 {
        (1.0 - (total_identical_bases / total_trimmed_length)).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let distance_d6 = if combined_genome_length > 0.0 {
        (1.0 - (total_identical_bases / combined_genome_length)).clamp(0.0, 1.0)
    } else {
        1.0
    };

    let first_genome_coverage = if first_genome_length > 0 {
        (0.5 * ((forward_stats.query_covered_bases + reverse_stats.subject_covered_bases) as f64)
            / (first_genome_length as f64))
            .clamp(0.0, 1.0)
    } else {
        0.0
    };
    let second_genome_coverage = if second_genome_length > 0 {
        (0.5 * ((reverse_stats.query_covered_bases + forward_stats.subject_covered_bases) as f64)
            / (second_genome_length as f64))
            .clamp(0.0, 1.0)
    } else {
        0.0
    };
    let mean_coverage = 0.5 * (first_genome_coverage + second_genome_coverage);
    let hsp_identity_percentage = if total_trimmed_length > 0.0 {
        100.0 * (total_identical_bases / total_trimmed_length).clamp(0.0, 1.0)
    } else {
        0.0
    };

    GbdpMetrics {
        distance_d0,
        distance_d4,
        distance_d6,
        total_trimmed_length,
        total_identical_bases,
        raw_hsp_count: forward_stats.raw_hsp_count + reverse_stats.raw_hsp_count,
        trimmed_hsp_count: forward_stats.trimmed_hsp_count + reverse_stats.trimmed_hsp_count,
        first_genome_coverage,
        second_genome_coverage,
        mean_coverage,
        hsp_identity_percentage,
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BootstrapMetrics {
    pub d0_boot_low: f64,
    pub d0_boot_high: f64,
    pub d4_boot_low: f64,
    pub d4_boot_high: f64,
    pub d4_boot_sd: f64,
    pub d6_boot_low: f64,
    pub d6_boot_high: f64,
}

/// Pure-std deterministic SplitMix64 PRNG seeded from the canonical 256-bit `pair_id`.
struct SplitMix64 {
    internal_state: u64,
}

impl SplitMix64 {
    fn from_pair_identifier(pair_identifier: &str) -> Self {
        let canonical_hex = if pair_identifier.len() == 64
            && pair_identifier
                .bytes()
                .all(|byte_val| byte_val.is_ascii_hexdigit())
        {
            pair_identifier.to_ascii_lowercase()
        } else {
            compute_sha256_string(pair_identifier)
        };

        let parse_word = |word_index: usize| -> u64 {
            let start_offset = word_index * 16;
            let end_offset = start_offset + 16;
            u64::from_str_radix(&canonical_hex[start_offset..end_offset], 16).unwrap_or(0)
        };

        let first_word = parse_word(0);
        let second_word = parse_word(1);
        let third_word = parse_word(2);
        let fourth_word = parse_word(3);
        let combined_seed = first_word
            ^ second_word.rotate_left(17)
            ^ third_word.rotate_left(34)
            ^ fourth_word.rotate_left(51)
            ^ 0x9E37_79B9_7F4A_7C15;

        let mut generator = Self {
            internal_state: combined_seed,
        };
        let _warmup_value = generator.next_u64();
        generator
    }

    fn next_u64(&mut self) -> u64 {
        self.internal_state = self.internal_state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut mixed_value = self.internal_state;
        mixed_value = (mixed_value ^ (mixed_value >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        mixed_value = (mixed_value ^ (mixed_value >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        mixed_value ^ (mixed_value >> 31)
    }

    fn next_index(&mut self, upper_bound: usize) -> usize {
        debug_assert!(upper_bound > 0);
        let bound_u64 = upper_bound as u64;
        let rejection_zone = u64::MAX - (u64::MAX % bound_u64);
        loop {
            let candidate_word = self.next_u64();
            if candidate_word < rejection_zone {
                return (candidate_word % bound_u64) as usize;
            }
        }
    }
}

fn snap_floating_noise(candidate_value: f64, anchor_value: f64) -> f64 {
    if (candidate_value - anchor_value).abs() < 1e-12 {
        anchor_value.clamp(0.0, 1.0)
    } else {
        candidate_value.clamp(0.0, 1.0)
    }
}

fn compute_sorted_percentile_type7(sorted_values: &[f64], probability: f64) -> f64 {
    if sorted_values.is_empty() {
        return 1.0;
    }
    if sorted_values.len() == 1 {
        return sorted_values[0].clamp(0.0, 1.0);
    }
    let scaled_position = probability * ((sorted_values.len() - 1) as f64);
    let lower_index = scaled_position.floor() as usize;
    let upper_index = scaled_position.ceil() as usize;
    let interpolation_weight = scaled_position - (lower_index as f64);
    let quantile_value = sorted_values[lower_index] * (1.0 - interpolation_weight)
        + sorted_values[upper_index] * interpolation_weight;
    quantile_value.clamp(0.0, 1.0)
}

fn compute_sample_standard_deviation(sample_values: &[f64]) -> f64 {
    if sample_values.len() <= 1 {
        return 0.0;
    }
    let sample_mean = sample_values.iter().sum::<f64>() / (sample_values.len() as f64);
    let squared_deviation_sum: f64 = sample_values
        .iter()
        .map(|entry_value| {
            let deviation = entry_value - sample_mean;
            deviation * deviation
        })
        .sum();
    let sample_variance = squared_deviation_sum / ((sample_values.len() - 1) as f64);
    if sample_variance <= 1e-24 {
        0.0
    } else {
        sample_variance.sqrt()
    }
}

/// Deterministic GBDP HSP pseudo-bootstrapping across pooled canonical trimmed segments
/// `(G1 -> G2)` and `(G2 -> G1)`.
pub fn compute_gbdp_bootstrap(
    first_genome_length: u64,
    second_genome_length: u64,
    forward_stats: &DirectionalStats,
    reverse_stats: &DirectionalStats,
    pair_identifier: &str,
    bootstrap_replicates: usize,
    point_metrics: &GbdpMetrics,
) -> BootstrapMetrics {
    let pooled_capacity =
        forward_stats.trimmed_segments.len() + reverse_stats.trimmed_segments.len();
    if pooled_capacity == 0 {
        return BootstrapMetrics {
            d0_boot_low: 1.0,
            d0_boot_high: 1.0,
            d4_boot_low: 1.0,
            d4_boot_high: 1.0,
            d4_boot_sd: 0.0,
            d6_boot_low: 1.0,
            d6_boot_high: 1.0,
        };
    }
    if bootstrap_replicates == 0 {
        return BootstrapMetrics {
            d0_boot_low: point_metrics.distance_d0,
            d0_boot_high: point_metrics.distance_d0,
            d4_boot_low: point_metrics.distance_d4,
            d4_boot_high: point_metrics.distance_d4,
            d4_boot_sd: 0.0,
            d6_boot_low: point_metrics.distance_d6,
            d6_boot_high: point_metrics.distance_d6,
        };
    }

    let mut pooled_segments: Vec<(f64, f64)> = Vec::with_capacity(pooled_capacity);
    pooled_segments.extend_from_slice(&forward_stats.trimmed_segments);
    pooled_segments.extend_from_slice(&reverse_stats.trimmed_segments);
    let segment_count = pooled_segments.len();
    let combined_genome_length = (first_genome_length + second_genome_length) as f64;

    let mut pseudo_rng = SplitMix64::from_pair_identifier(pair_identifier);
    let mut d0_replicates: Vec<f64> = Vec::with_capacity(bootstrap_replicates);
    let mut d4_replicates: Vec<f64> = Vec::with_capacity(bootstrap_replicates);
    let mut d6_replicates: Vec<f64> = Vec::with_capacity(bootstrap_replicates);

    for _replicate_index in 0..bootstrap_replicates {
        let mut sampled_length_sum = 0.0f64;
        let mut sampled_ident_sum = 0.0f64;
        for _draw_index in 0..segment_count {
            let chosen_index = pseudo_rng.next_index(segment_count);
            let (segment_length, segment_identities) = pooled_segments[chosen_index];
            sampled_length_sum += segment_length;
            sampled_ident_sum += segment_identities;
        }

        let replicate_d0 = if combined_genome_length > 0.0 {
            snap_floating_noise(
                1.0 - (sampled_length_sum / combined_genome_length),
                point_metrics.distance_d0,
            )
        } else {
            1.0
        };
        let replicate_d4 = if sampled_length_sum > 0.0 {
            snap_floating_noise(
                1.0 - (sampled_ident_sum / sampled_length_sum),
                point_metrics.distance_d4,
            )
        } else {
            1.0
        };
        let replicate_d6 = if combined_genome_length > 0.0 {
            snap_floating_noise(
                1.0 - (sampled_ident_sum / combined_genome_length),
                point_metrics.distance_d6,
            )
        } else {
            1.0
        };

        d0_replicates.push(replicate_d0);
        d4_replicates.push(replicate_d4);
        d6_replicates.push(replicate_d6);
    }

    let d4_boot_sd = compute_sample_standard_deviation(&d4_replicates);
    d0_replicates.sort_by(|left_val, right_val| left_val.total_cmp(right_val));
    d4_replicates.sort_by(|left_val, right_val| left_val.total_cmp(right_val));
    d6_replicates.sort_by(|left_val, right_val| left_val.total_cmp(right_val));

    let d0_boot_low = snap_floating_noise(
        compute_sorted_percentile_type7(&d0_replicates, 0.025),
        point_metrics.distance_d0,
    );
    let d0_boot_high = snap_floating_noise(
        compute_sorted_percentile_type7(&d0_replicates, 0.975),
        point_metrics.distance_d0,
    )
    .max(d0_boot_low);

    let d4_boot_low = snap_floating_noise(
        compute_sorted_percentile_type7(&d4_replicates, 0.025),
        point_metrics.distance_d4,
    );
    let d4_boot_high = snap_floating_noise(
        compute_sorted_percentile_type7(&d4_replicates, 0.975),
        point_metrics.distance_d4,
    )
    .max(d4_boot_low);

    let d6_boot_low = snap_floating_noise(
        compute_sorted_percentile_type7(&d6_replicates, 0.025),
        point_metrics.distance_d6,
    );
    let d6_boot_high = snap_floating_noise(
        compute_sorted_percentile_type7(&d6_replicates, 0.975),
        point_metrics.distance_d6,
    )
    .max(d6_boot_low);

    BootstrapMetrics {
        d0_boot_low,
        d0_boot_high,
        d4_boot_low,
        d4_boot_high,
        d4_boot_sd,
        d6_boot_low,
        d6_boot_high,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn build_repeat_pair_hsps() -> [HspRecord; 2] {
        let first_repeat_hit = HspRecord {
            query_contig_id: "q1".into(),
            subject_contig_id: "s1".into(),
            percent_identity: 100.0,
            alignment_length: 1000,
            query_start: 1,
            query_end: 1000,
            subject_start: 501,
            subject_end: 1500,
            expect_value: 0.0,
            bit_score: 1847.0,
            identical_count: 1000,
            btop_operations: Some("1000".into()),
        };
        let second_repeat_hit = HspRecord {
            query_contig_id: "q1".into(),
            subject_contig_id: "s1".into(),
            percent_identity: 100.0,
            alignment_length: 1000,
            query_start: 2001,
            query_end: 3000,
            subject_start: 501,
            subject_end: 1500,
            expect_value: 0.0,
            bit_score: 1847.0,
            identical_count: 1000,
            btop_operations: Some("1000".into()),
        };
        [first_repeat_hit, second_repeat_hit]
    }

    #[test]
    fn test_interval_set_subtract_edge_cases() {
        let mut interval_set = IntervalSet::new();
        interval_set.insert(101, 200);
        interval_set.insert(401, 600);

        assert_eq!(interval_set.subtract(1, 100), vec![(1, 100)]);
        assert_eq!(interval_set.subtract(1, 101), vec![(1, 100)]);
        assert_eq!(interval_set.subtract(101, 200), Vec::<(u64, u64)>::new());
        assert_eq!(
            interval_set.subtract(1, 1000),
            vec![(1, 100), (201, 400), (601, 1000)]
        );
        assert_eq!(
            interval_set.subtract(300, 700),
            vec![(300, 400), (601, 700)]
        );
    }

    #[test]
    fn test_repeat_subject_double_count_blocked() {
        let repeat_hsps = build_repeat_pair_hsps();
        for trim_mode in [
            TrimMode::BtopExact,
            TrimMode::IntervalProportional,
            TrimMode::GreedyDrop,
        ] {
            let directional_stats = resolve_overlaps(
                &repeat_hsps,
                trim_mode,
                HspLengthMetric::MeanSpan,
                1,
            )
            .unwrap();
            assert_eq!(directional_stats.trimmed_hsp_count, 1);
            assert!((directional_stats.trimmed_length_sum - 1000.0).abs() < 1e-9);
            assert!((directional_stats.identical_bases_sum - 1000.0).abs() < 1e-9);
            assert_eq!(directional_stats.subject_covered_bases, 1000);
        }
    }

    #[test]
    fn test_query_only_vs_dual_repeat_trimming() {
        let repeat_hsps = build_repeat_pair_hsps();
        for query_only_mode in [TrimMode::BtopQueryOnly, TrimMode::IntervalQueryOnly] {
            let directional_stats = resolve_overlaps(
                &repeat_hsps,
                query_only_mode,
                HspLengthMetric::MeanSpan,
                1,
            )
            .unwrap();
            assert_eq!(directional_stats.trimmed_hsp_count, 2);
            assert!((directional_stats.trimmed_length_sum - 2000.0).abs() < 1e-9);
            assert!((directional_stats.identical_bases_sum - 2000.0).abs() < 1e-9);
        }
    }

    #[test]
    fn test_minus_strand_trimming_and_evalue_zero_tie() {
        let main_syntenic_hit = HspRecord {
            query_contig_id: "q1".into(),
            subject_contig_id: "s1".into(),
            percent_identity: 100.0,
            alignment_length: 10000,
            query_start: 1,
            query_end: 10000,
            subject_start: 1001,
            subject_end: 11000,
            expect_value: 0.0,
            bit_score: 18000.0,
            identical_count: 10000,
            btop_operations: Some("10000".into()),
        };
        let reverse_repeat_hit = HspRecord {
            query_contig_id: "q1".into(),
            subject_contig_id: "s1".into(),
            percent_identity: 95.0,
            alignment_length: 2000,
            query_start: 12001,
            query_end: 14000,
            subject_start: 2000,
            subject_end: 1,
            expect_value: 0.0,
            bit_score: 3600.0,
            identical_count: 1900,
            btop_operations: Some("1000AC999".into()),
        };

        let stats_btop = resolve_overlaps(
            &[reverse_repeat_hit.clone(), main_syntenic_hit.clone()],
            TrimMode::BtopExact,
            HspLengthMetric::MeanSpan,
            1,
        )
        .unwrap();
        assert_eq!(stats_btop.trimmed_hsp_count, 2);
        assert!((stats_btop.trimmed_length_sum - 11000.0).abs() < 1e-9);
        assert!((stats_btop.identical_bases_sum - 10999.0).abs() < 1e-9);

        let stats_interval = resolve_overlaps(
            &[reverse_repeat_hit, main_syntenic_hit],
            TrimMode::IntervalProportional,
            HspLengthMetric::MeanSpan,
            1,
        )
        .unwrap();
        assert_eq!(stats_interval.trimmed_hsp_count, 2);
        assert!((stats_interval.trimmed_length_sum - 11000.0).abs() < 1e-9);
        assert!(stats_interval.identical_bases_sum <= stats_interval.trimmed_length_sum);
    }

    #[test]
    fn test_zero_hsps_yields_unit_distances() {
        let empty_stats = DirectionalStats::default();
        let gbdp_metrics = compute_gbdp_distances(5000, 6000, &empty_stats, &empty_stats);
        assert_eq!(gbdp_metrics.distance_d0, 1.0);
        assert_eq!(gbdp_metrics.distance_d4, 1.0);
        assert_eq!(gbdp_metrics.distance_d6, 1.0);
        assert_eq!(gbdp_metrics.first_genome_coverage, 0.0);
        assert_eq!(gbdp_metrics.second_genome_coverage, 0.0);

        let zero_boot = compute_gbdp_bootstrap(
            5000,
            6000,
            &empty_stats,
            &empty_stats,
            "0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef",
            100,
            &gbdp_metrics,
        );
        assert_eq!(zero_boot.d0_boot_low, 1.0);
        assert_eq!(zero_boot.d0_boot_high, 1.0);
        assert_eq!(zero_boot.d4_boot_low, 1.0);
        assert_eq!(zero_boot.d4_boot_high, 1.0);
        assert_eq!(zero_boot.d4_boot_sd, 0.0);
        assert_eq!(zero_boot.d6_boot_low, 1.0);
        assert_eq!(zero_boot.d6_boot_high, 1.0);
    }

    #[test]
    fn test_gbdp_bootstrap_determinism_symmetry_and_identical_bounds() {
        let synthetic_pair_id =
            "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaabbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb";
        let forward_identical = DirectionalStats {
            raw_hsp_count: 3,
            trimmed_hsp_count: 3,
            trimmed_length_sum: 3000.0,
            identical_bases_sum: 3000.0,
            query_covered_bases: 3000,
            subject_covered_bases: 3000,
            trimmed_segments: vec![(1000.0, 1000.0), (1500.0, 1500.0), (500.0, 500.0)],
        };
        let identical_point =
            compute_gbdp_distances(3000, 3000, &forward_identical, &forward_identical);
        let identical_boot = compute_gbdp_bootstrap(
            3000,
            3000,
            &forward_identical,
            &forward_identical,
            synthetic_pair_id,
            100,
            &identical_point,
        );
        assert_eq!(identical_boot.d4_boot_low, 0.0);
        assert_eq!(identical_boot.d4_boot_high, 0.0);
        assert_eq!(identical_boot.d4_boot_sd, 0.0);
        assert!(identical_boot.d0_boot_low >= 0.0);
        assert!(identical_boot.d0_boot_low <= identical_point.distance_d0);
        assert!(identical_point.distance_d0 <= identical_boot.d0_boot_high);
        assert!(identical_boot.d0_boot_high <= 1.0);

        let forward_diverged = DirectionalStats {
            raw_hsp_count: 4,
            trimmed_hsp_count: 4,
            trimmed_length_sum: 4000.0,
            identical_bases_sum: 3720.0,
            query_covered_bases: 4000,
            subject_covered_bases: 4000,
            trimmed_segments: vec![
                (1000.0, 980.0),
                (1000.0, 940.0),
                (1000.0, 910.0),
                (1000.0, 890.0),
            ],
        };
        let reverse_diverged = DirectionalStats {
            raw_hsp_count: 4,
            trimmed_hsp_count: 4,
            trimmed_length_sum: 3900.0,
            identical_bases_sum: 3630.0,
            query_covered_bases: 3900,
            subject_covered_bases: 3900,
            trimmed_segments: vec![
                (900.0, 870.0),
                (1000.0, 950.0),
                (1000.0, 920.0),
                (1000.0, 890.0),
            ],
        };
        let point_forward_order =
            compute_gbdp_distances(5000, 5200, &forward_diverged, &reverse_diverged);
        let first_boot = compute_gbdp_bootstrap(
            5000,
            5200,
            &forward_diverged,
            &reverse_diverged,
            synthetic_pair_id,
            100,
            &point_forward_order,
        );
        let second_boot = compute_gbdp_bootstrap(
            5000,
            5200,
            &forward_diverged,
            &reverse_diverged,
            synthetic_pair_id,
            100,
            &point_forward_order,
        );
        assert_eq!(first_boot, second_boot);
        assert!(first_boot.d4_boot_sd > 0.0);
        assert!(first_boot.d0_boot_low <= point_forward_order.distance_d0);
        assert!(point_forward_order.distance_d0 <= first_boot.d0_boot_high);
        assert!(first_boot.d4_boot_low <= point_forward_order.distance_d4);
        assert!(point_forward_order.distance_d4 <= first_boot.d4_boot_high);
        assert!(first_boot.d6_boot_low <= point_forward_order.distance_d6);
        assert!(point_forward_order.distance_d6 <= first_boot.d6_boot_high);
    }
}
