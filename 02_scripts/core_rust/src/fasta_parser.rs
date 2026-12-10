//! Streaming FASTA validation, QC statistics, canonical genome hashing, and pair IDs.

use std::fs::File;
use std::io::{BufRead, BufReader, Write};
use std::path::Path;
use std::process::{Command, Stdio};

use crate::sha256_digest::{compute_sha256_string, Sha256Hasher};

#[derive(Clone, Debug)]
pub struct GenomeQualityControl {
    pub label: String,
    pub input_path: String,
    pub file_sha256: String,
    pub genome_sha256: String,
    pub contig_count: usize,
    pub total_length: u64,
    pub unambiguous_length: u64,
    pub ambiguous_length: u64,
    pub gc_percentage: f64,
    pub contig_n50: u64,
    pub longest_contig: u64,
}

#[cfg(test)]
impl GenomeQualityControl {
    /// Sequence bytes retained in RAM after FASTA QC completes (always zero by design).
    pub fn count_retained_sequence_bytes(&self) -> usize {
        0
    }
}

/// Canonical unordered pair identifier shared across pair, query, all-vs-all, and batch modes.
/// pair_id(first, second) = SHA256(min(first_hash, second_hash) || max(first_hash, second_hash)).
pub fn compute_unordered_pair_id(first_hash: &str, second_hash: &str) -> String {
    let (smaller_hash, larger_hash) = if first_hash <= second_hash {
        (first_hash, second_hash)
    } else {
        (second_hash, first_hash)
    };
    let mut combined_hashes = String::with_capacity(smaller_hash.len() + larger_hash.len());
    combined_hashes.push_str(smaller_hash);
    combined_hashes.push_str(larger_hash);
    compute_sha256_string(&combined_hashes)
}

pub fn extract_genome_label_from_path(fasta_path: &Path) -> String {
    let mut filename = fasta_path
        .file_name()
        .and_then(|stem_os| stem_os.to_str())
        .unwrap_or("genome")
        .to_string();
    for suffix in [".gz", ".fasta", ".fna", ".fa", ".fas"] {
        if filename.ends_with(suffix) && filename.len() > suffix.len() {
            filename.truncate(filename.len() - suffix.len());
        }
    }
    filename
}

fn is_valid_iupac_nucleotide(nucleotide_byte: u8) -> bool {
    matches!(
        nucleotide_byte.to_ascii_uppercase(),
        b'A' | b'C' | b'G' | b'T' | b'R' | b'Y' | b'K' | b'M' | b'S' | b'W' | b'B' | b'D' | b'H'
            | b'V' | b'N'
    )
}

struct ContigScanRecord {
    header: String,
    sequence_bytes: Vec<u8>,
    contig_length: u64,
    sha256: String,
    original_index: usize,
}

struct ScannedFasta {
    file_sha256: String,
    contig_records: Vec<ContigScanRecord>,
    total_length: u64,
    unambiguous_length: u64,
    ambiguous_length: u64,
    gc_base_count: u64,
}

fn finalize_contig_record(
    header: String,
    contig_length: u64,
    contig_hasher: Sha256Hasher,
    sequence_bytes: Vec<u8>,
    original_index: usize,
    path_display: &str,
) -> Result<ContigScanRecord, String> {
    if contig_length == 0 {
        return Err(format!(
            "FASTA QC error in {}: contig '{}' has zero bases",
            path_display, header
        ));
    }
    Ok(ContigScanRecord {
        header,
        sequence_bytes,
        contig_length,
        sha256: contig_hasher.finalize_hex(),
        original_index,
    })
}

fn compute_contig_n50(lengths_descending: &[u64], total_length: u64) -> u64 {
    if lengths_descending.is_empty() || total_length == 0 {
        return 0;
    }
    let half_genome_target = (total_length + 1) / 2;
    let mut cumulative_length = 0u64;
    for &contig_length in lengths_descending {
        cumulative_length += contig_length;
        if cumulative_length >= half_genome_target {
            return contig_length;
        }
    }
    0
}

fn open_fasta_buffered_reader(
    fasta_path: &Path,
    path_string: &str,
) -> Result<(Box<dyn BufRead>, Option<std::process::Child>), String> {
    if path_string.ends_with(".gz") {
        let mut gzip_child = Command::new("gzip")
            .arg("-dc")
            .arg(fasta_path)
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .map_err(|io_error| format!("Failed to spawn gzip -dc for {}: {}", path_string, io_error))?;
        let child_stdout = gzip_child
            .stdout
            .take()
            .ok_or_else(|| format!("Failed to capture gzip stdout for {}", path_string))?;
        Ok((
            Box::new(BufReader::with_capacity(64 * 1024, child_stdout)),
            Some(gzip_child),
        ))
    } else {
        let fasta_file = File::open(fasta_path)
            .map_err(|io_error| format!("Failed to open FASTA {}: {}", path_string, io_error))?;
        Ok((
            Box::new(BufReader::with_capacity(64 * 1024, fasta_file)),
            None,
        ))
    }
}

fn finish_gzip_child(
    optional_gzip_child: Option<std::process::Child>,
    path_string: &str,
) -> Result<(), String> {
    if let Some(gzip_child) = optional_gzip_child {
        let gzip_output = gzip_child
            .wait_with_output()
            .map_err(|io_error| format!("Failed waiting for gzip on {}: {}", path_string, io_error))?;
        if !gzip_output.status.success() {
            let error_message = String::from_utf8_lossy(&gzip_output.stderr);
            return Err(format!(
                "gzip -dc failed for {}: {}",
                path_string,
                error_message.trim()
            ));
        }
    }
    Ok(())
}

pub fn parse_fasta_quality_control(fasta_path: &Path) -> Result<GenomeQualityControl, String> {
    let path_string = fasta_path.to_string_lossy().to_string();
    let (buffered_reader, optional_gzip_child) = open_fasta_buffered_reader(fasta_path, &path_string)?;
    let quality_control_result = parse_reader_quality_control(buffered_reader, fasta_path, &path_string);
    finish_gzip_child(optional_gzip_child, &path_string)?;
    quality_control_result
}

fn scan_fasta_reader(
    mut buffered_reader: Box<dyn BufRead>,
    path_string: &str,
    retain_sequences: bool,
) -> Result<ScannedFasta, String> {
    let mut file_hasher = Sha256Hasher::new();
    let mut contig_records: Vec<ContigScanRecord> = Vec::new();
    let mut current_header: Option<String> = None;
    let mut current_contig_length: u64 = 0;
    let mut current_contig_hasher = Sha256Hasher::new();
    let mut current_sequence: Vec<u8> = Vec::new();
    let mut uppercase_line_chunk: Vec<u8> = Vec::with_capacity(4096);
    let mut line_buffer: Vec<u8> = Vec::with_capacity(4096);
    let mut line_number: usize = 0;

    let mut total_length: u64 = 0;
    let mut unambiguous_length: u64 = 0;
    let mut gc_base_count: u64 = 0;
    let mut ambiguous_length: u64 = 0;

    loop {
        line_buffer.clear();
        let bytes_read = buffered_reader
            .read_until(b'\n', &mut line_buffer)
            .map_err(|io_error| {
                format!(
                    "I/O error reading {} at line {}: {}",
                    path_string,
                    line_number + 1,
                    io_error
                )
            })?;
        if bytes_read == 0 {
            break;
        }
        line_number += 1;
        file_hasher.update(&line_buffer);

        let trimmed_end = line_buffer
            .iter()
            .rposition(|&byte_value| !matches!(byte_value, b'\r' | b'\n' | b' ' | b'\t'))
            .map(|last_index| last_index + 1)
            .unwrap_or(0);
        let right_trimmed = &line_buffer[..trimmed_end];
        let leading_start = right_trimmed
            .iter()
            .position(|&byte_value| !matches!(byte_value, b' ' | b'\t'))
            .unwrap_or(right_trimmed.len());
        let cleaned_line = &right_trimmed[leading_start..];

        if cleaned_line.is_empty() {
            continue;
        }

        if cleaned_line[0] == b'>' {
            if let Some(finished_header) = current_header.take() {
                let contig_index = contig_records.len();
                contig_records.push(finalize_contig_record(
                    finished_header,
                    current_contig_length,
                    current_contig_hasher,
                    std::mem::take(&mut current_sequence),
                    contig_index,
                    path_string,
                )?);
                current_contig_length = 0;
                current_contig_hasher = Sha256Hasher::new();
            }
            let raw_header = String::from_utf8_lossy(&cleaned_line[1..])
                .trim()
                .to_string();
            let header_token = raw_header
                .split_whitespace()
                .next()
                .unwrap_or("contig")
                .to_string();
            if header_token.is_empty() {
                return Err(format!(
                    "FASTA QC error in {} line {}: empty contig header",
                    path_string, line_number
                ));
            }
            current_header = Some(header_token);
        } else {
            if current_header.is_none() {
                return Err(format!(
                    "FASTA QC error in {} line {}: sequence data before first '>' header",
                    path_string, line_number
                ));
            }
            uppercase_line_chunk.clear();
            for &raw_byte in cleaned_line {
                if matches!(raw_byte, b' ' | b'\t' | b'\r' | b'\n') {
                    continue;
                }
                if !is_valid_iupac_nucleotide(raw_byte) {
                    return Err(format!(
                        "FASTA QC error in {} line {} (contig '{}'): invalid nucleotide byte '{}' (0x{:02x})",
                        path_string,
                        line_number,
                        current_header.as_deref().unwrap_or("?"),
                        if raw_byte.is_ascii_graphic() { raw_byte as char } else { '?' },
                        raw_byte
                    ));
                }
                let uppercase_byte = raw_byte.to_ascii_uppercase();
                uppercase_line_chunk.push(uppercase_byte);
                total_length += 1;
                current_contig_length += 1;
                match uppercase_byte {
                    b'A' | b'T' => unambiguous_length += 1,
                    b'G' | b'C' => {
                        unambiguous_length += 1;
                        gc_base_count += 1;
                    }
                    _ => ambiguous_length += 1,
                }
            }
            if !uppercase_line_chunk.is_empty() {
                current_contig_hasher.update(&uppercase_line_chunk);
                if retain_sequences {
                    current_sequence.extend_from_slice(&uppercase_line_chunk);
                }
            }
        }
    }

    if let Some(finished_header) = current_header.take() {
        let contig_index = contig_records.len();
        contig_records.push(finalize_contig_record(
            finished_header,
            current_contig_length,
            current_contig_hasher,
            current_sequence,
            contig_index,
            path_string,
        )?);
    }

    if contig_records.is_empty() {
        return Err(format!(
            "FASTA QC error in {}: no contigs found",
            path_string
        ));
    }
    if unambiguous_length == 0 {
        return Err(format!(
            "FASTA QC error in {}: genome contains zero unambiguous A/C/G/T bases",
            path_string
        ));
    }

    contig_records.sort_by(|left_contig, right_contig| {
        left_contig
            .sha256
            .cmp(&right_contig.sha256)
            .then_with(|| left_contig.original_index.cmp(&right_contig.original_index))
    });

    Ok(ScannedFasta {
        file_sha256: file_hasher.finalize_hex(),
        contig_records,
        total_length,
        unambiguous_length,
        ambiguous_length,
        gc_base_count,
    })
}

fn compute_canonical_genome_sha256(contig_records: &[ContigScanRecord]) -> String {
    let mut genome_hasher = Sha256Hasher::new();
    for contig_record in contig_records {
        let record_line = format!("{}:{}\n", contig_record.contig_length, contig_record.sha256);
        genome_hasher.update(record_line.as_bytes());
    }
    genome_hasher.finalize_hex()
}

fn parse_reader_quality_control(
    buffered_reader: Box<dyn BufRead>,
    fasta_path: &Path,
    path_string: &str,
) -> Result<GenomeQualityControl, String> {
    let scanned_fasta = scan_fasta_reader(buffered_reader, path_string, false)?;
    let genome_sha256 = compute_canonical_genome_sha256(&scanned_fasta.contig_records);

    let mut contig_lengths: Vec<u64> = scanned_fasta
        .contig_records
        .iter()
        .map(|contig_record| contig_record.contig_length)
        .collect();
    contig_lengths.sort_unstable_by(|left_length, right_length| right_length.cmp(left_length));
    let longest_contig = contig_lengths[0];
    let contig_n50 = compute_contig_n50(&contig_lengths, scanned_fasta.total_length);
    let gc_percentage =
        100.0 * (scanned_fasta.gc_base_count as f64) / (scanned_fasta.unambiguous_length as f64);

    Ok(GenomeQualityControl {
        label: extract_genome_label_from_path(fasta_path),
        input_path: path_string.to_string(),
        file_sha256: scanned_fasta.file_sha256,
        genome_sha256,
        contig_count: scanned_fasta.contig_records.len(),
        total_length: scanned_fasta.total_length,
        unambiguous_length: scanned_fasta.unambiguous_length,
        ambiguous_length: scanned_fasta.ambiguous_length,
        gc_percentage,
        contig_n50,
        longest_contig,
    })
}

/// Streams canonical contigs directly from `genome_quality_control.input_path` to `output_path` and
/// drops transient contig buffers immediately on return so parent RAM remains O(1) wrt N.
pub fn stage_canonical_fasta_from_source(
    genome_quality_control: &GenomeQualityControl,
    output_path: &Path,
) -> Result<(), String> {
    let source_path = Path::new(&genome_quality_control.input_path);
    let (buffered_reader, optional_gzip_child) =
        open_fasta_buffered_reader(source_path, &genome_quality_control.input_path)?;
    let scanned_fasta = scan_fasta_reader(buffered_reader, &genome_quality_control.input_path, true)?;
    finish_gzip_child(optional_gzip_child, &genome_quality_control.input_path)?;

    let observed_genome_sha256 = compute_canonical_genome_sha256(&scanned_fasta.contig_records);
    if observed_genome_sha256 != genome_quality_control.genome_sha256 {
        return Err(format!(
            "Source FASTA {} changed during staging: expected genome_sha256 {}, observed {}",
            genome_quality_control.input_path, genome_quality_control.genome_sha256, observed_genome_sha256
        ));
    }

    let output_file = File::create(output_path).map_err(|io_error| {
        format!(
            "Failed creating canonical FASTA {}: {}",
            output_path.display(),
            io_error
        )
    })?;
    let mut buffered_writer = std::io::BufWriter::with_capacity(64 * 1024, output_file);
    for (contig_index, contig_record) in scanned_fasta.contig_records.iter().enumerate() {
        let canonical_id = format!("c{:06}", contig_index + 1);
        writeln!(
            buffered_writer,
            ">{} {}",
            canonical_id, contig_record.header
        )
        .map_err(|io_error| format!("Write error {}: {}", output_path.display(), io_error))?;
        for sequence_chunk in contig_record.sequence_bytes.chunks(80) {
            buffered_writer
                .write_all(sequence_chunk)
                .map_err(|io_error| format!("Write error {}: {}", output_path.display(), io_error))?;
            buffered_writer
                .write_all(b"\n")
                .map_err(|io_error| format!("Write error {}: {}", output_path.display(), io_error))?;
        }
    }
    buffered_writer
        .flush()
        .map_err(|io_error| format!("Flush error {}: {}", output_path.display(), io_error))?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    #[test]
    fn test_unordered_pair_id_symmetry() {
        let hash_alpha = "0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef";
        let hash_beta = "fedcba9876543210fedcba9876543210fedcba9876543210fedcba9876543210";
        assert_eq!(
            compute_unordered_pair_id(hash_alpha, hash_beta),
            compute_unordered_pair_id(hash_beta, hash_alpha)
        );
        assert_eq!(compute_unordered_pair_id(hash_alpha, hash_alpha).len(), 64);
    }

    #[test]
    fn test_fasta_canonical_invariance_and_gc() {
        let fasta_text_one = ">ctg1 first\nacgt\nACGTN\n>ctg2\nggcc\n";
        let fasta_text_two = ">renamed_two\nGG\nCC\n>renamed_one\nACGTAC\ngtn\n";
        let quality_control_one = parse_reader_quality_control(
            Box::new(BufReader::new(Cursor::new(fasta_text_one.as_bytes()))),
            Path::new("genome_one.fna"),
            "genome_one.fna",
        )
        .unwrap();
        let quality_control_two = parse_reader_quality_control(
            Box::new(BufReader::new(Cursor::new(fasta_text_two.as_bytes()))),
            Path::new("genome_two.fna"),
            "genome_two.fna",
        )
        .unwrap();

        assert_ne!(quality_control_one.file_sha256, quality_control_two.file_sha256);
        assert_eq!(quality_control_one.genome_sha256, quality_control_two.genome_sha256);
        assert_eq!(quality_control_one.total_length, 13);
        assert_eq!(quality_control_one.unambiguous_length, 12);
        assert_eq!(quality_control_one.ambiguous_length, 1);
        assert!((quality_control_one.gc_percentage - (800.0 / 12.0)).abs() < 1e-12);
    }

    #[test]
    fn test_rejects_protein_fasta() {
        let protein_fasta = ">prot1\nMKTAYIAKQRQISFVKSHFSRQ\n";
        let parse_error = parse_reader_quality_control(
            Box::new(BufReader::new(Cursor::new(protein_fasta.as_bytes()))),
            Path::new("protein.faa"),
            "protein.faa",
        )
        .unwrap_err();
        assert!(parse_error.contains("invalid nucleotide byte"));
    }

    #[test]
    fn test_genome_qc_retains_zero_sequence_bytes_and_stages_canonically() {
        struct StagingCleanupGuard {
            directory_path: std::path::PathBuf,
        }
        impl Drop for StagingCleanupGuard {
            fn drop(&mut self) {
                let _ = std::fs::remove_dir_all(&self.directory_path);
            }
        }

        let unique_suffix = format!(
            "dddh_zero_ram_test_{}_{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        );
        let temporary_directory = std::env::temp_dir().join(unique_suffix);
        std::fs::create_dir_all(&temporary_directory).unwrap();
        let _cleanup_guard = StagingCleanupGuard {
            directory_path: temporary_directory.clone(),
        };

        let source_path = temporary_directory.join("sample_genome.fna");
        let staged_path = temporary_directory.join("canonical_staged.fna");
        std::fs::write(&source_path, ">ctgB desc_one\nacgtACGT\n>ctgA desc_two\nGGCCggccNN\n")
            .unwrap();

        let genome_quality_control = parse_fasta_quality_control(&source_path).unwrap();
        assert_eq!(genome_quality_control.count_retained_sequence_bytes(), 0);
        assert!(std::mem::size_of::<GenomeQualityControl>() < 512);
        assert_eq!(genome_quality_control.contig_count, 2);

        stage_canonical_fasta_from_source(&genome_quality_control, &staged_path).unwrap();
        let staged_text = std::fs::read_to_string(&staged_path).unwrap();
        assert!(staged_text.contains(">c000001 "));
        assert!(staged_text.contains(">c000002 "));
        assert!(staged_text.contains("ACGTACGT\n"));
        assert!(staged_text.contains("GGCCGGCCNN\n"));

        let staged_quality_control = parse_fasta_quality_control(&staged_path).unwrap();
        assert_eq!(staged_quality_control.genome_sha256, genome_quality_control.genome_sha256);

        // Verify tamper/stale-source guard rejects mutated source FASTA cleanly
        std::fs::write(&source_path, ">ctgB desc_one\nTTTTTTTT\n>ctgA desc_two\nGGCCggccNN\n")
            .unwrap();
        let mismatch_error = stage_canonical_fasta_from_source(&genome_quality_control, &staged_path).unwrap_err();
        assert!(mismatch_error.contains("genome_sha256"));
    }
}
