//! Optional skani ANI computation and prefiltering integration.

use std::collections::HashMap;
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;

use crate::fasta_parser::{write_canonical_fasta, GenomeQualityControl};

#[derive(Clone, Copy, Debug)]
pub struct SkaniPairHit {
    pub ani_percent: f64,
    pub aligned_fraction_query: f64,
    pub aligned_fraction_reference: f64,
}

pub fn query_skani_version(skani_binary: &Path) -> String {
    match Command::new(skani_binary).arg("--version").output() {
        Ok(command_output) if command_output.status.success() => {
            String::from_utf8_lossy(&command_output.stdout)
                .lines()
                .next()
                .unwrap_or("unknown")
                .trim()
                .to_string()
        }
        _ => "unknown".to_string(),
    }
}

fn hash_from_staged_path(raw_path: &str) -> String {
    let staged_path = Path::new(raw_path.trim());
    staged_path
        .file_stem()
        .and_then(|stem_os| stem_os.to_str())
        .unwrap_or("")
        .to_string()
}

/// Run `skani` across unique canonicalized genomes and return symmetric ANI/AF lookup keyed by `(hash_query, hash_ref)`.
pub fn compute_skani_pairwise(
    skani_binary: &Path,
    genome_list: &[&GenomeQualityControl],
    working_directory: &Path,
    thread_count: usize,
    prefilter_ani_cutoff: f64,
) -> Result<HashMap<(String, String), SkaniPairHit>, String> {
    let mut skani_hits: HashMap<(String, String), SkaniPairHit> = HashMap::new();
    if genome_list.is_empty() {
        return Ok(skani_hits);
    }

    let skani_staging_dir = working_directory.join("skani_staging");
    fs::create_dir_all(&skani_staging_dir).map_err(|io_error| {
        format!(
            "Failed creating skani staging dir {}: {}",
            skani_staging_dir.display(),
            io_error
        )
    })?;

    let mut staged_fasta_paths: Vec<PathBuf> = Vec::with_capacity(genome_list.len());
    for genome_qc in genome_list {
        let staged_path = skani_staging_dir.join(format!("{}.fna", genome_qc.genome_sha256));
        if !staged_path.is_file() {
            write_canonical_fasta(genome_qc, &staged_path)?;
        }
        staged_fasta_paths.push(staged_path);
    }

    if genome_list.len() == 1 {
        let sole_hash = genome_list[0].genome_sha256.clone();
        let skani_output = Command::new(skani_binary)
            .arg("dist")
            .arg("-q")
            .arg(&staged_fasta_paths[0])
            .arg("-r")
            .arg(&staged_fasta_paths[0])
            .arg("--min-af")
            .arg("0")
            .arg("-t")
            .arg(thread_count.max(1).to_string())
            .output()
            .map_err(|io_error| format!("Failed running skani dist: {}", io_error))?;
        if !skani_output.status.success() {
            return Err(format!(
                "skani dist failed: {}",
                String::from_utf8_lossy(&skani_output.stderr).trim()
            ));
        }
        let stdout_text = String::from_utf8_lossy(&skani_output.stdout);
        for output_line in stdout_text.lines().skip(1) {
            let columns: Vec<&str> = output_line.split('\t').collect();
            if columns.len() >= 5 {
                if let (Ok(ani_val), Ok(af_ref_val), Ok(af_query_val)) = (
                    columns[2].trim().parse::<f64>(),
                    columns[3].trim().parse::<f64>(),
                    columns[4].trim().parse::<f64>(),
                ) {
                    skani_hits.insert(
                        (sole_hash.clone(), sole_hash.clone()),
                        SkaniPairHit {
                            ani_percent: ani_val,
                            aligned_fraction_query: af_query_val,
                            aligned_fraction_reference: af_ref_val,
                        },
                    );
                }
            }
        }
        return Ok(skani_hits);
    }

    let fasta_list_path = skani_staging_dir.join("fasta_list.txt");
    {
        let mut list_file = fs::File::create(&fasta_list_path).map_err(|io_error| {
            format!(
                "Failed creating skani list {}: {}",
                fasta_list_path.display(),
                io_error
            )
        })?;
        for staged_path in &staged_fasta_paths {
            writeln!(list_file, "{}", staged_path.display())
                .map_err(|io_error| format!("Failed writing skani list: {}", io_error))?;
        }
    }

    let screen_percent = if prefilter_ani_cutoff > 0.0 {
        (prefilter_ani_cutoff - 5.0).clamp(50.0, 80.0)
    } else {
        65.0
    };

    let skani_output = Command::new(skani_binary)
        .arg("triangle")
        .arg("-l")
        .arg(&fasta_list_path)
        .arg("-E")
        .arg("--diagonal")
        .arg("--min-af")
        .arg("0")
        .arg("-s")
        .arg(format!("{:.1}", screen_percent))
        .arg("-t")
        .arg(thread_count.max(1).to_string())
        .output()
        .map_err(|io_error| format!("Failed running skani triangle: {}", io_error))?;

    if !skani_output.status.success() {
        return Err(format!(
            "skani triangle failed: {}",
            String::from_utf8_lossy(&skani_output.stderr).trim()
        ));
    }

    let stdout_text = String::from_utf8_lossy(&skani_output.stdout);
    for (line_index, output_line) in stdout_text.lines().enumerate() {
        if line_index == 0 && output_line.starts_with("Ref_file") {
            continue;
        }
        let trimmed_line = output_line.trim();
        if trimmed_line.is_empty() {
            continue;
        }
        let columns: Vec<&str> = trimmed_line.split('\t').collect();
        if columns.len() < 5 {
            continue;
        }
        let reference_file_hash = hash_from_staged_path(columns[0]);
        let query_file_hash = hash_from_staged_path(columns[1]);
        if let (Ok(ani_val), Ok(af_ref_val), Ok(af_query_val)) = (
            columns[2].trim().parse::<f64>(),
            columns[3].trim().parse::<f64>(),
            columns[4].trim().parse::<f64>(),
        ) {
            skani_hits
                .entry((query_file_hash.clone(), reference_file_hash.clone()))
                .or_insert(SkaniPairHit {
                    ani_percent: ani_val,
                    aligned_fraction_query: af_query_val,
                    aligned_fraction_reference: af_ref_val,
                });
            skani_hits
                .entry((reference_file_hash, query_file_hash))
                .or_insert(SkaniPairHit {
                    ani_percent: ani_val,
                    aligned_fraction_query: af_ref_val,
                    aligned_fraction_reference: af_query_val,
                });
        }
    }

    Ok(skani_hits)
}
