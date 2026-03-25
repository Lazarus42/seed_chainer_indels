use anyhow::{anyhow, bail, Context, Result};
use std::collections::{BTreeSet, HashSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{SystemTime, UNIX_EPOCH};

static RUN_COUNTER: AtomicU64 = AtomicU64::new(0);

pub const DEFAULT_ROOT_NAME: &str = "ROOT";
pub const DEFAULT_TIP_NAME: &str = "ONLYTIP";

#[derive(Clone, Debug)]
pub struct IndelibleConfig {
    pub branch_length: f64,
    pub substitution_model: SubstitutionModel,
    pub indel_model: IndelModel,
    pub output_prefix: String,
    pub random_seed: u64,
    pub root_name: String,
    pub tip_name: String,
}

impl IndelibleConfig {
    pub fn fixed_substring_experiment() -> Self {
        Self {
            branch_length: 0.10,
            substitution_model: SubstitutionModel::HKY {
                kappa: 2.0,
                base_freqs: [0.3, 0.2, 0.2, 0.3],
            },
            indel_model: IndelModel::PowerLaw {
                raw_model_line: "[indelmodel] POW 1.8 100".to_string(),
                raw_rate_line: "[indelrate] 0.05".to_string(),
            },
            output_prefix: "output".to_string(),
            random_seed: 424242,
            root_name: DEFAULT_ROOT_NAME.to_string(),
            tip_name: DEFAULT_TIP_NAME.to_string(),
        }
    }

    pub fn with_random_seed(&self, random_seed: u64) -> Self {
        let mut cloned = self.clone();
        cloned.random_seed = random_seed;
        cloned
    }
}

#[derive(Clone, Debug)]
pub enum SubstitutionModel {
    HKY {
        kappa: f64,
        base_freqs: [f64; 4],
    },
    GTR {
        rates: [f64; 6],
        base_freqs: [f64; 4],
    },
}

#[derive(Clone, Debug)]
pub enum IndelModel {
    PowerLaw {
        raw_model_line: String,
        raw_rate_line: String,
    },
}

pub fn derive_indelible_seed(base_seed: u64, k: usize, iter_idx: usize) -> u64 {
    base_seed
        .wrapping_add((k as u64) << 32)
        .wrapping_add(iter_idx as u64)
}

pub fn gen_mutated_string_indelible(
    offset: usize,
    source_len: usize,
    indelible_bin: &Path,
    work_dir: &Path,
    config: &IndelibleConfig,
) -> Result<(Vec<u8>, HashSet<(usize, usize)>)> {
    let (_s_root, s_tip, hom_path) =
        gen_mutated_string_indelible_with_root(offset, source_len, indelible_bin, work_dir, config)?;
    Ok((s_tip, hom_path))
}

pub fn gen_mutated_string_indelible_from_sequence(
    offset: usize,
    source_sequence: &[u8],
    indelible_bin: &Path,
    work_dir: &Path,
    config: &IndelibleConfig,
) -> Result<(Vec<u8>, Vec<u8>, HashSet<(usize, usize)>)> {
    let run_dir = create_indelible_run_dir(work_dir)?;
    let root_path = run_dir.join("root_sequence.txt");
    write_indelible_root_sequence_file(&root_path, source_sequence)?;
    let control_path = run_dir.join("control.txt");
    write_indelible_control_file_with_root_file(&control_path, &root_path, config)?;
    run_indelible(indelible_bin, &run_dir)?;
    let (_fasta_path, true_alignment_path) =
        find_indelible_output_files(&run_dir, &config.output_prefix)?;
    let (s_root, s_tip, hom_path) = parse_indelible_true_alignment(
        &true_alignment_path,
        &config.root_name,
        &config.tip_name,
        offset,
    )?;
    if s_root != source_sequence {
        bail!(
            "INDELible root sequence mismatch in {}: parsed root differs from provided root sequence",
            run_dir.display()
        );
    }
    validate_indelible_result(&s_root, &s_tip, &hom_path, offset)?;
    Ok((s_root, s_tip, hom_path))
}

pub fn gen_mutated_string_indelible_with_root(
    offset: usize,
    source_len: usize,
    indelible_bin: &Path,
    work_dir: &Path,
    config: &IndelibleConfig,
) -> Result<(Vec<u8>, Vec<u8>, HashSet<(usize, usize)>)> {
    let run_dir = create_indelible_run_dir(work_dir)?;
    let control_path = run_dir.join("control.txt");
    write_indelible_control_file(&control_path, source_len, config)?;
    run_indelible(indelible_bin, &run_dir)?;
    let (_fasta_path, true_alignment_path) =
        find_indelible_output_files(&run_dir, &config.output_prefix)?;
    let (s_root, s_tip, hom_path) = parse_indelible_true_alignment(
        &true_alignment_path,
        &config.root_name,
        &config.tip_name,
        offset,
    )?;
    if s_root.len() != source_len {
        bail!(
            "INDELible root length mismatch in {}: expected {}, got {}",
            run_dir.display(),
            source_len,
            s_root.len()
        );
    }
    validate_indelible_result(&s_root, &s_tip, &hom_path, offset)?;
    Ok((s_root, s_tip, hom_path))
}

pub fn create_indelible_run_dir(base: &Path) -> Result<PathBuf> {
    fs::create_dir_all(base)
        .with_context(|| format!("failed to create INDELible base dir {}", base.display()))?;
    let counter = RUN_COUNTER.fetch_add(1, Ordering::Relaxed);
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .context("system time before unix epoch")?
        .as_nanos();
    let pid = std::process::id();
    let run_dir = base.join(format!("run_{pid}_{nanos}_{counter}"));
    fs::create_dir_all(&run_dir)
        .with_context(|| format!("failed to create INDELible run dir {}", run_dir.display()))?;
    Ok(run_dir)
}

pub fn write_indelible_control_file(
    path: &Path,
    source_len: usize,
    config: &IndelibleConfig,
) -> Result<()> {
    write_indelible_control_file_inner(path, &source_len.to_string(), config)
}

pub fn write_indelible_control_file_with_root_file(
    path: &Path,
    root_sequence_path: &Path,
    config: &IndelibleConfig,
) -> Result<()> {
    let root_sequence_path = root_sequence_path
        .file_name()
        .ok_or_else(|| anyhow!("invalid root sequence filename {}", root_sequence_path.display()))?;
    write_indelible_control_file_inner(
        path,
        &root_sequence_path.to_string_lossy(),
        config,
    )
}

fn write_indelible_control_file_inner(
    path: &Path,
    partition_root_arg: &str,
    config: &IndelibleConfig,
) -> Result<()> {
    let model_block = match &config.substitution_model {
        SubstitutionModel::HKY { kappa, base_freqs } => format!(
            "[MODEL] realism_moderate\n  [submodel] HKY {kappa}\n  [statefreq] {}\n",
            format_probabilities(base_freqs)?
        ),
        SubstitutionModel::GTR { rates, base_freqs } => format!(
            "[MODEL] realism_moderate\n  [submodel] GTR {}\n  [statefreq] {}\n",
            format_probabilities(rates)?,
            format_probabilities(base_freqs)?
        ),
    };
    let indel_block = match &config.indel_model {
        IndelModel::PowerLaw {
            raw_model_line,
            raw_rate_line,
        } => format!("  {raw_model_line}\n  {raw_rate_line}\n"),
    };
    let contents = format!(
        "[TYPE] NUCLEOTIDE 1\n\n[SETTINGS]\n  [ancestralprint] SAME\n  [output] PHYLIP\n  [phylipextension] phy\n  [fastaextension] fas\n  [fileperrep] TRUE\n  [insertaslowercase] FALSE\n  [markdeletedinsertions] FALSE\n  [randomseed] {}\n\n{}{indel_block}\n[TREE] one_tip ({}:{});\n",
        config.random_seed,
        model_block,
        config.tip_name,
        config.branch_length,
    );
    let contents = format!(
        "{contents}\n[PARTITIONS] p1\n  [one_tip realism_moderate {partition_root_arg}]\n\n[EVOLVE] p1 1 {}\n",
        config.output_prefix
    );
    fs::write(path, contents)
        .with_context(|| format!("failed to write INDELible control file {}", path.display()))
}

pub fn write_indelible_root_sequence_file(path: &Path, source_sequence: &[u8]) -> Result<()> {
    if source_sequence.is_empty() {
        bail!("cannot write empty INDELible root sequence to {}", path.display());
    }
    for &b in source_sequence {
        if !matches!(b, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't') {
            bail!(
                "invalid nucleotide '{}' in INDELible root sequence for {}",
                b as char,
                path.display()
            );
        }
    }
    fs::write(path, source_sequence)
        .with_context(|| format!("failed to write INDELible root sequence {}", path.display()))
}

pub fn run_indelible(indelible_bin: &Path, run_dir: &Path) -> Result<()> {
    let indelible_bin = fs::canonicalize(indelible_bin).with_context(|| {
        format!(
            "failed to resolve INDELible binary path {}",
            indelible_bin.display()
        )
    })?;
    let output = Command::new(&indelible_bin)
        .current_dir(run_dir)
        .output()
        .with_context(|| {
            format!(
                "failed to launch INDELible binary {} in {}",
                indelible_bin.display(),
                run_dir.display()
            )
        })?;
    if !output.status.success() {
        bail!(
            "INDELible exited with status {:?} in {}\nstdout:\n{}\nstderr:\n{}",
            output.status.code(),
            run_dir.display(),
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        );
    }
    let entries = fs::read_dir(run_dir)
        .with_context(|| format!("failed to inspect INDELible run dir {}", run_dir.display()))?;
    let mut saw_fasta = false;
    let mut saw_true = false;
    for entry in entries {
        let entry = entry?;
        let name = entry.file_name();
        let name = name.to_string_lossy();
        if name.ends_with("_1.fas") {
            saw_fasta = true;
        }
        if name.ends_with("_TRUE_1.phy") {
            saw_true = true;
        }
    }
    if !saw_fasta || !saw_true {
        bail!(
            "INDELible completed in {} but expected outputs were missing (_1.fas: {}, _TRUE_1.phy: {})",
            run_dir.display(),
            saw_fasta,
            saw_true
        );
    }
    Ok(())
}

pub fn find_indelible_output_files(run_dir: &Path, prefix: &str) -> Result<(PathBuf, PathBuf)> {
    let fasta = run_dir.join(format!("{prefix}_1.fas"));
    let true_alignment = run_dir.join(format!("{prefix}_TRUE_1.phy"));
    if !fasta.exists() {
        bail!("missing INDELible FASTA output {}", fasta.display());
    }
    if !true_alignment.exists() {
        bail!(
            "missing INDELible true-alignment output {}",
            true_alignment.display()
        );
    }
    Ok((fasta, true_alignment))
}

pub fn parse_indelible_true_alignment(
    true_alignment_path: &Path,
    root_name: &str,
    tip_name: &str,
    offset: usize,
) -> Result<(Vec<u8>, Vec<u8>, HashSet<(usize, usize)>)> {
    let records = parse_phylip_records(true_alignment_path)?;
    let root_row = records
        .iter()
        .find(|(name, _)| name == root_name)
        .map(|(_, seq)| seq.clone())
        .ok_or_else(|| anyhow!("missing root record {root_name} in {}", true_alignment_path.display()))?;
    let tip_row = records
        .iter()
        .find(|(name, _)| name == tip_name)
        .map(|(_, seq)| seq.clone())
        .ok_or_else(|| anyhow!("missing tip record {tip_name} in {}", true_alignment_path.display()))?;
    if root_row.len() != tip_row.len() {
        bail!(
            "mismatched alignment row lengths in {}: root {} vs tip {}",
            true_alignment_path.display(),
            root_row.len(),
            tip_row.len()
        );
    }

    let mut x = offset;
    let mut y = 0usize;
    let mut hom_path = HashSet::new();
    hom_path.insert((x, y));

    for (r, t) in root_row.bytes().zip(tip_row.bytes()) {
        match (r, t) {
            (b'-', b'-') => continue,
            (rr, tt) if rr != b'-' && tt != b'-' => {
                x += 1;
                y += 1;
                hom_path.insert((x, y));
            }
            (rr, b'-') if rr != b'-' => {
                x += 1;
                hom_path.insert((x, y));
            }
            (b'-', tt) if tt != b'-' => {
                y += 1;
                hom_path.insert((x, y));
            }
            _ => unreachable!(),
        }
    }

    let s_root: Vec<u8> = root_row.bytes().filter(|&c| c != b'-').collect();
    let s_tip: Vec<u8> = tip_row.bytes().filter(|&c| c != b'-').collect();
    Ok((s_root, s_tip, hom_path))
}

pub fn parse_phylip_records(path: &Path) -> Result<Vec<(String, String)>> {
    let contents = fs::read_to_string(path)
        .with_context(|| format!("failed to read PHYLIP file {}", path.display()))?;
    let mut records = Vec::new();
    for (idx, line) in contents.lines().enumerate() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if idx == 0 && looks_like_phylip_header(trimmed) {
            continue;
        }
        let mut parts = trimmed.split_whitespace();
        let name = match parts.next() {
            Some(name) => name.to_string(),
            None => continue,
        };
        let seq: String = parts.collect();
        if seq.is_empty() {
            bail!(
                "malformed PHYLIP record without sequence in {}: {}",
                path.display(),
                trimmed
            );
        }
        records.push((name, seq));
    }
    if records.is_empty() {
        bail!("no PHYLIP records found in {}", path.display());
    }
    Ok(records)
}

pub fn validate_indelible_result(
    s_root: &[u8],
    s_tip: &[u8],
    hom_path: &HashSet<(usize, usize)>,
    offset: usize,
) -> Result<()> {
    if hom_path.is_empty() {
        bail!("hom_path is empty");
    }
    if !hom_path.contains(&(offset, 0)) {
        bail!("hom_path is missing required start point ({offset}, 0)");
    }

    let mut ordered: BTreeSet<(usize, usize)> = BTreeSet::new();
    ordered.extend(hom_path.iter().copied());
    let ordered: Vec<_> = ordered.into_iter().collect();
    if ordered.first().copied() != Some((offset, 0)) {
        bail!("hom_path does not start at ({offset}, 0) after sorting");
    }
    let terminal = ordered
        .last()
        .copied()
        .ok_or_else(|| anyhow!("hom_path unexpectedly empty after sorting"))?;
    let expected_terminal = (offset + s_root.len(), s_tip.len());
    if terminal != expected_terminal {
        bail!(
            "hom_path terminal point mismatch: expected {:?}, got {:?}",
            expected_terminal,
            terminal
        );
    }
    for pair in ordered.windows(2) {
        let dx = pair[1].0 as isize - pair[0].0 as isize;
        let dy = pair[1].1 as isize - pair[0].1 as isize;
        let valid = matches!((dx, dy), (1, 0) | (0, 1) | (1, 1));
        if !valid {
            bail!(
                "invalid hom_path transition from {:?} to {:?}",
                pair[0],
                pair[1]
            );
        }
    }
    Ok(())
}

pub fn smoke_test_indelible(
    indelible_bin: &Path,
    work_dir: &Path,
    config: &IndelibleConfig,
    offset: usize,
    source_len: usize,
) -> Result<()> {
    let (s_root, s_tip, hom_path) =
        gen_mutated_string_indelible_with_root(offset, source_len, indelible_bin, work_dir, config)?;
    if s_root.len() != source_len {
        bail!(
            "smoke test root length mismatch: expected {}, got {}",
            source_len,
            s_root.len()
        );
    }
    validate_indelible_result(&s_root, &s_tip, &hom_path, offset)?;
    Ok(())
}

fn looks_like_phylip_header(line: &str) -> bool {
    let mut parts = line.split_whitespace();
    match (parts.next(), parts.next(), parts.next()) {
        (Some(a), Some(b), None) => a.parse::<usize>().is_ok() && b.parse::<usize>().is_ok(),
        _ => false,
    }
}

fn format_probabilities<const N: usize>(vals: &[f64; N]) -> Result<String> {
    let sum: f64 = vals.iter().sum();
    if (sum - 1.0).abs() > 1e-6 && N == 4 {
        bail!("base frequencies must sum to 1.0, got {}", sum);
    }
    Ok(vals
        .iter()
        .map(|v| format!("{:.6}", v))
        .collect::<Vec<_>>()
        .join(" "))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_true_alignment_skips_double_gaps() {
        let dir = std::env::temp_dir();
        let path = dir.join("indelible_parser_test.phy");
        fs::write(
            &path,
            "1 6\nONLYTIP A-CG-T\nROOT A--GTT\n",
        )
        .unwrap();
        let (s_root, s_tip, hom_path) =
            parse_indelible_true_alignment(&path, "ROOT", "ONLYTIP", 3).unwrap();
        assert_eq!(s_root, b"AGTT");
        assert_eq!(s_tip, b"ACGT");
        assert!(hom_path.contains(&(3, 0)));
        assert!(hom_path.contains(&(7, 4)));
        fs::remove_file(path).unwrap();
    }

    #[test]
    fn derive_indelible_seed_varies_by_k_and_iteration() {
        let s00 = derive_indelible_seed(424242, 20, 0);
        let s01 = derive_indelible_seed(424242, 20, 1);
        let s10 = derive_indelible_seed(424242, 21, 0);
        assert_ne!(s00, s01);
        assert_ne!(s00, s10);
        assert_eq!(s01, s00 + 1);
    }

    #[test]
    fn indelible_smoke_test_local_binary() {
        let bin = PathBuf::from("tmp/indelible_probe/indelible_src/indelible");
        if !bin.exists() {
            return;
        }
        let work_dir = PathBuf::from("tmp/indelible_smoke_test");
        let config = IndelibleConfig::fixed_substring_experiment();
        smoke_test_indelible(&bin, &work_dir, &config, 0, 24).unwrap();
    }
}
