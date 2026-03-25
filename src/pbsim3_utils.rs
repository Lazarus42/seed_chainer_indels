use anyhow::{anyhow, bail, Context, Result};
use bio::io::fasta;
use flate2::read::GzDecoder;
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use std::collections::HashSet;
use std::fs;
use std::io::{BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{SystemTime, UNIX_EPOCH};

static RUN_COUNTER: AtomicU64 = AtomicU64::new(0);

pub const DEFAULT_PBSIM3_PREFIX: &str = "sd";
pub const DEFAULT_PBSIM3_ID_PREFIX: &str = "S";

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TemplateWindow {
    pub chrom: String,
    pub start: usize,
    pub end: usize,
    pub id: String,
    pub sequence: Vec<u8>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Strand {
    Forward,
    Reverse,
}

#[derive(Clone, Debug)]
pub struct Pbsim3Config {
    pub qshmm_model: PathBuf,
    pub output_prefix: String,
    pub id_prefix: String,
    pub seed: u64,
}

#[derive(Clone, Debug)]
pub struct Pbsim3OutputFiles {
    pub index: Option<usize>,
    pub fq_gz_path: PathBuf,
    pub maf_gz_path: PathBuf,
}

#[derive(Clone, Debug)]
pub struct MafRow {
    pub src: String,
    pub start: usize,
    pub size: usize,
    pub strand: Strand,
    pub src_size: usize,
    pub aligned: String,
}

#[derive(Clone, Debug)]
pub struct MafBlock {
    pub template_row: MafRow,
    pub read_row: MafRow,
}

#[derive(Clone, Debug)]
pub struct Pbsim3TruthPath {
    pub template_name: String,
    pub chrom: String,
    pub template_start: usize,
    pub template_end: usize,
    pub read_name: String,
    pub read_strand: Strand,
    pub maf_template_start: usize,
    pub maf_template_size: usize,
    pub maf_template_src_size: usize,
    pub maf_read_start: usize,
    pub maf_read_size: usize,
    pub maf_read_src_size: usize,
    pub template_sequence: Vec<u8>,
    pub emitted_read: Vec<u8>,
    pub ordered_path: Vec<(usize, usize)>,
    pub hom_path: HashSet<(usize, usize)>,
}

pub fn default_config(qshmm_model: impl AsRef<Path>) -> Pbsim3Config {
    Pbsim3Config {
        qshmm_model: qshmm_model.as_ref().to_path_buf(),
        output_prefix: DEFAULT_PBSIM3_PREFIX.to_string(),
        id_prefix: DEFAULT_PBSIM3_ID_PREFIX.to_string(),
        seed: 424242,
    }
}

pub fn create_pbsim3_run_dir(base: &Path) -> Result<PathBuf> {
    fs::create_dir_all(base)
        .with_context(|| format!("failed to create PBSIM3 base dir {}", base.display()))?;
    let counter = RUN_COUNTER.fetch_add(1, Ordering::Relaxed);
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .context("system time before unix epoch")?
        .as_nanos();
    let pid = std::process::id();
    let run_dir = base.join(format!("run_{pid}_{nanos}_{counter}"));
    fs::create_dir_all(&run_dir)
        .with_context(|| format!("failed to create PBSIM3 run dir {}", run_dir.display()))?;
    Ok(run_dir)
}

pub fn read_named_fasta_record(path: &Path, target_name: &str) -> Result<(String, Vec<u8>)> {
    let reader = fasta::Reader::from_file(path)
        .with_context(|| format!("failed to open FASTA {}", path.display()))?;
    let mut first: Option<(String, Vec<u8>)> = None;
    for record in reader.records() {
        let record = record?;
        let id = record.id().to_string();
        let seq = record.seq().to_vec();
        if first.is_none() {
            first = Some((id.clone(), seq.clone()));
        }
        if id == target_name {
            return Ok((id, seq));
        }
    }
    first.ok_or_else(|| anyhow!("no FASTA records found in {}", path.display()))
}

pub fn extract_chr1_template_windows(
    chr1_fasta: &Path,
    n: usize,
    m: usize,
    seed: u64,
) -> Result<Vec<TemplateWindow>> {
    if n == 0 {
        bail!("n must be at least 1");
    }
    if m == 0 {
        bail!("m must be at least 1");
    }
    let (chrom, sequence) = read_named_fasta_record(chr1_fasta, "chr1")?;
    sample_valid_windows(&chrom, &sequence, n, m, seed)
}

pub fn sample_valid_windows(
    chrom: &str,
    sequence: &[u8],
    n: usize,
    m: usize,
    seed: u64,
) -> Result<Vec<TemplateWindow>> {
    if m > sequence.len() {
        bail!(
            "requested template length {} exceeds sequence length {}",
            m,
            sequence.len()
        );
    }
    let is_valid = |b: u8| matches!(b, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't');
    let mut invalid = 0usize;
    for &b in &sequence[..m] {
        if !is_valid(b) {
            invalid += 1;
        }
    }
    let mut rng = StdRng::seed_from_u64(seed);
    let mut starts: Vec<usize> = Vec::with_capacity(n);
    let mut seen = 0usize;

    if invalid == 0 {
        starts.push(0);
        seen = 1;
    }
    for i in m..sequence.len() {
        if !is_valid(sequence[i - m]) {
            invalid -= 1;
        }
        if !is_valid(sequence[i]) {
            invalid += 1;
        }
        if invalid == 0 {
            let start = i + 1 - m;
            seen += 1;
            if starts.len() < n {
                starts.push(start);
            } else {
                let j = rng.gen_range(0..seen);
                if j < n {
                    starts[j] = start;
                }
            }
        }
    }

    if starts.len() < n {
        bail!(
            "found only {} valid chr1 windows of length {}, needed {}",
            starts.len(),
            m,
            n
        );
    }

    starts.sort_unstable();
    let windows = starts
        .into_iter()
        .map(|start| {
            let end = start + m;
            let seq = sequence[start..end]
                .iter()
                .map(|b| b.to_ascii_uppercase())
                .collect::<Vec<u8>>();
            TemplateWindow {
                chrom: chrom.to_string(),
                start,
                end,
                id: format!("{chrom}:{start}:{end}"),
                sequence: seq,
            }
        })
        .collect();
    Ok(windows)
}

pub fn write_template_windows_fasta(path: &Path, templates: &[TemplateWindow]) -> Result<()> {
    let mut writer = fasta::Writer::to_file(path)
        .with_context(|| format!("failed to create template FASTA {}", path.display()))?;
    for template in templates {
        writer.write(&template.id, None, &template.sequence)?;
    }
    Ok(())
}

pub fn run_pbsim3_template_mode(
    pbsim3_bin: &Path,
    run_dir: &Path,
    template_fasta: &Path,
    config: &Pbsim3Config,
) -> Result<()> {
    let bin = fs::canonicalize(pbsim3_bin)
        .with_context(|| format!("failed to resolve PBSIM3 binary {}", pbsim3_bin.display()))?;
    let model = fs::canonicalize(&config.qshmm_model).with_context(|| {
        format!(
            "failed to resolve PBSIM3 qshmm model {}",
            config.qshmm_model.display()
        )
    })?;
    let template_fasta = fs::canonicalize(template_fasta).with_context(|| {
        format!(
            "failed to resolve PBSIM3 template FASTA {}",
            template_fasta.display()
        )
    })?;
    let output = Command::new(&bin)
        .current_dir(run_dir)
        .arg("--strategy")
        .arg("templ")
        .arg("--method")
        .arg("qshmm")
        .arg("--qshmm")
        .arg(&model)
        .arg("--template")
        .arg(&template_fasta)
        .arg("--prefix")
        .arg(&config.output_prefix)
        .arg("--id-prefix")
        .arg(&config.id_prefix)
        .arg("--seed")
        .arg(config.seed.to_string())
        .output()
        .with_context(|| {
            format!(
                "failed to launch PBSIM3 {} in {}",
                bin.display(),
                run_dir.display()
            )
        })?;
    if !output.status.success() {
        bail!(
            "PBSIM3 exited with status {:?} in {}\nstdout:\n{}\nstderr:\n{}",
            output.status.code(),
            run_dir.display(),
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        );
    }
    let outputs = find_pbsim3_output_files(run_dir, &config.output_prefix)?;
    if outputs.is_empty() {
        bail!(
            "PBSIM3 completed in {} but no usable {} output files were found",
            run_dir.display(),
            config.output_prefix
        );
    }
    Ok(())
}

pub fn find_pbsim3_output_files(run_dir: &Path, prefix: &str) -> Result<Vec<Pbsim3OutputFiles>> {
    let combined_fq = run_dir.join(format!("{prefix}.fq.gz"));
    let combined_maf = run_dir.join(format!("{prefix}.maf.gz"));
    if combined_fq.exists() && combined_maf.exists() {
        return Ok(vec![Pbsim3OutputFiles {
            index: None,
            fq_gz_path: combined_fq,
            maf_gz_path: combined_maf,
        }]);
    }

    let mut indices = std::collections::BTreeSet::new();
    for entry in fs::read_dir(run_dir)
        .with_context(|| format!("failed to read PBSIM3 run dir {}", run_dir.display()))?
    {
        let entry = entry?;
        let name = entry.file_name();
        let name = name.to_string_lossy();
        if let Some(index) = parse_pbsim3_output_index(&name, prefix) {
            indices.insert(index);
        }
    }
    let mut outputs = Vec::new();
    for index in indices {
        let fq_gz_path = run_dir.join(format!("{prefix}_{index:04}.fq.gz"));
        let maf_gz_path = run_dir.join(format!("{prefix}_{index:04}.maf.gz"));
        if fq_gz_path.exists() && maf_gz_path.exists() {
            outputs.push(Pbsim3OutputFiles {
                index: Some(index),
                fq_gz_path,
                maf_gz_path,
            });
        }
    }
    Ok(outputs)
}

fn parse_pbsim3_output_index(name: &str, prefix: &str) -> Option<usize> {
    let rest = name.strip_prefix(prefix)?;
    let rest = rest.strip_prefix('_')?;
    let digits = rest.get(..4)?;
    if !digits.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    let suffix = &rest[4..];
    if suffix != ".ref" && suffix != ".fq.gz" && suffix != ".maf.gz" {
        return None;
    }
    digits.parse().ok()
}

pub fn parse_single_fasta_record(path: &Path) -> Result<(String, Vec<u8>)> {
    let reader = fasta::Reader::from_file(path)
        .with_context(|| format!("failed to open FASTA {}", path.display()))?;
    let mut records = reader.records();
    let first = records
        .next()
        .transpose()?
        .ok_or_else(|| anyhow!("no FASTA records found in {}", path.display()))?;
    if records.next().transpose()?.is_some() {
        bail!("expected exactly one FASTA record in {}", path.display());
    }
    Ok((first.id().to_string(), first.seq().to_vec()))
}

pub fn parse_fastq_gz_records(path: &Path) -> Result<Vec<(String, Vec<u8>)>> {
    let file = fs::File::open(path)
        .with_context(|| format!("failed to open gzipped FASTQ {}", path.display()))?;
    let reader = BufReader::new(GzDecoder::new(file));
    let mut lines = reader.lines();
    let mut records = Vec::new();
    loop {
        let Some(header) = lines.next().transpose()? else {
            break;
        };
        let seq = lines
            .next()
            .transpose()?
            .ok_or_else(|| anyhow!("truncated FASTQ sequence in {}", path.display()))?;
        let plus = lines
            .next()
            .transpose()?
            .ok_or_else(|| anyhow!("truncated FASTQ plus line in {}", path.display()))?;
        let _qual = lines
            .next()
            .transpose()?
            .ok_or_else(|| anyhow!("truncated FASTQ quality line in {}", path.display()))?;
        if !header.starts_with('@') {
            bail!("invalid FASTQ header '{}' in {}", header, path.display());
        }
        if !plus.starts_with('+') {
            bail!("invalid FASTQ plus line '{}' in {}", plus, path.display());
        }
        records.push((header[1..].to_string(), seq.into_bytes()));
    }
    Ok(records)
}

pub fn parse_maf_gz_blocks(path: &Path) -> Result<Vec<MafBlock>> {
    let file = fs::File::open(path)
        .with_context(|| format!("failed to open gzipped MAF {}", path.display()))?;
    let reader = BufReader::new(GzDecoder::new(file));
    let mut block_lines = Vec::new();
    let mut blocks = Vec::new();
    for line in reader.lines() {
        let line = line?;
        if line.trim().is_empty() {
            if !block_lines.is_empty() {
                blocks.push(parse_maf_block(&block_lines, path)?);
                block_lines.clear();
            }
        } else {
            block_lines.push(line);
        }
    }
    if !block_lines.is_empty() {
        blocks.push(parse_maf_block(&block_lines, path)?);
    }
    Ok(blocks)
}

fn parse_maf_block(lines: &[String], path: &Path) -> Result<MafBlock> {
    let s_rows = lines
        .iter()
        .filter(|line| line.starts_with("s "))
        .map(|line| parse_maf_row(line, path))
        .collect::<Result<Vec<_>>>()?;
    if s_rows.len() != 2 {
        bail!(
            "expected exactly two s-rows per PBSIM3 MAF block in {}, got {}",
            path.display(),
            s_rows.len()
        );
    }
    Ok(MafBlock {
        template_row: s_rows[0].clone(),
        read_row: s_rows[1].clone(),
    })
}

fn parse_maf_row(line: &str, path: &Path) -> Result<MafRow> {
    let parts = line.split_whitespace().collect::<Vec<_>>();
    if parts.len() != 7 || parts[0] != "s" {
        bail!("invalid MAF s-row '{}' in {}", line, path.display());
    }
    let strand = match parts[4] {
        "+" => Strand::Forward,
        "-" => Strand::Reverse,
        other => bail!("invalid strand '{}' in {}", other, path.display()),
    };
    Ok(MafRow {
        src: parts[1].to_string(),
        start: parts[2]
            .parse()
            .with_context(|| format!("invalid MAF start '{}' in {}", parts[2], path.display()))?,
        size: parts[3]
            .parse()
            .with_context(|| format!("invalid MAF size '{}' in {}", parts[3], path.display()))?,
        strand,
        src_size: parts[5].parse().with_context(|| {
            format!("invalid MAF source size '{}' in {}", parts[5], path.display())
        })?,
        aligned: parts[6].to_string(),
    })
}

pub fn reconstruct_truth_paths(
    run_dir: &Path,
    prefix: &str,
    templates: &[TemplateWindow],
) -> Result<Vec<Pbsim3TruthPath>> {
    let outputs = find_pbsim3_output_files(run_dir, prefix)?;
    if outputs.len() == 1 && outputs[0].index.is_none() {
        return parse_combined_template_outputs(&outputs[0], templates);
    }
    if outputs.len() != templates.len() {
        bail!(
            "PBSIM3 output count mismatch in {}: expected {}, found {}",
            run_dir.display(),
            templates.len(),
            outputs.len()
        );
    }
    let mut truths = Vec::with_capacity(outputs.len());
    for (output, template) in outputs.iter().zip(templates.iter()) {
        truths.push(parse_output_triplet(output, template)?);
    }
    Ok(truths)
}

fn parse_output_triplet(output: &Pbsim3OutputFiles, template: &TemplateWindow) -> Result<Pbsim3TruthPath> {
    let fastq_records = parse_fastq_gz_records(&output.fq_gz_path)?;
    if fastq_records.len() != 1 {
        bail!(
            "expected exactly one FASTQ record in {}, got {}",
            output.fq_gz_path.display(),
            fastq_records.len()
        );
    }
    let (read_name, emitted_read) = fastq_records[0].clone();

    let maf_blocks = parse_maf_gz_blocks(&output.maf_gz_path)?;
    if maf_blocks.len() != 1 {
        bail!(
            "expected exactly one MAF block in {}, got {}",
            output.maf_gz_path.display(),
            maf_blocks.len()
        );
    }
    let maf = &maf_blocks[0];
    if maf.template_row.src != template.id {
        bail!(
            "MAF template name mismatch in {}: expected '{}', got '{}'",
            output.maf_gz_path.display(),
            template.id,
            maf.template_row.src
        );
    }
    if maf.read_row.src != read_name {
        bail!(
            "MAF read name mismatch in {}: FASTQ '{}', MAF '{}'",
            output.maf_gz_path.display(),
            read_name,
            maf.read_row.src
        );
    }

    let canonical = canonicalize_rows(&maf.template_row.aligned, &maf.read_row.aligned, maf.read_row.strand)?;
    let template_sequence = ungap_bytes(&canonical.0);
    let read_sequence = ungap_bytes(&canonical.1);
    let ordered_path = build_ordered_path(&canonical.0, &canonical.1)?;
    let hom_path = ordered_path.iter().copied().collect::<HashSet<_>>();

    let expected_template = match maf.read_row.strand {
        Strand::Forward => template.sequence.clone(),
        Strand::Reverse => reverse_complement_bytes(&template.sequence)?,
    };
    if template_sequence != expected_template {
        bail!(
            "canonical template sequence mismatch for {} from {}",
            template.id,
            output.maf_gz_path.display()
        );
    }
    if read_sequence != emitted_read {
        bail!(
            "canonical read sequence mismatch for {} from {}",
            read_name,
            output.fq_gz_path.display()
        );
    }

    let truth = Pbsim3TruthPath {
        template_name: template.id.clone(),
        chrom: template.chrom.clone(),
        template_start: template.start,
        template_end: template.end,
        read_name,
        read_strand: maf.read_row.strand,
        maf_template_start: maf.template_row.start,
        maf_template_size: maf.template_row.size,
        maf_template_src_size: maf.template_row.src_size,
        maf_read_start: maf.read_row.start,
        maf_read_size: maf.read_row.size,
        maf_read_src_size: maf.read_row.src_size,
        template_sequence,
        emitted_read,
        ordered_path,
        hom_path,
    };
    validate_truth_path(&truth, template)?;
    Ok(truth)
}

fn parse_combined_template_outputs(
    output: &Pbsim3OutputFiles,
    templates: &[TemplateWindow],
) -> Result<Vec<Pbsim3TruthPath>> {
    let fastq_records = parse_fastq_gz_records(&output.fq_gz_path)?;
    let maf_blocks = parse_maf_gz_blocks(&output.maf_gz_path)?;
    if fastq_records.len() != templates.len() || maf_blocks.len() != templates.len() {
        bail!(
            "combined PBSIM3 template outputs are inconsistent: templates={}, fastq records={}, maf blocks={}",
            templates.len(),
            fastq_records.len(),
            maf_blocks.len()
        );
    }
    let mut truths = Vec::with_capacity(templates.len());
    for ((template, maf), (read_name, emitted_read)) in templates
        .iter()
        .zip(maf_blocks.iter())
        .zip(fastq_records.into_iter())
    {
        if maf.template_row.src != template.id {
            bail!(
                "MAF template name mismatch in {}: expected '{}', got '{}'",
                output.maf_gz_path.display(),
                template.id,
                maf.template_row.src
            );
        }
        if maf.read_row.src != read_name {
            bail!(
                "MAF/FASTQ read order mismatch in {}: FASTQ '{}', MAF '{}'",
                output.maf_gz_path.display(),
                read_name,
                maf.read_row.src
            );
        }

        let canonical =
            canonicalize_rows(&maf.template_row.aligned, &maf.read_row.aligned, maf.read_row.strand)?;
        let template_sequence = ungap_bytes(&canonical.0);
        let read_sequence = ungap_bytes(&canonical.1);
        let ordered_path = build_ordered_path(&canonical.0, &canonical.1)?;
        let hom_path = ordered_path.iter().copied().collect::<HashSet<_>>();

        let expected_template = match maf.read_row.strand {
            Strand::Forward => template.sequence.clone(),
            Strand::Reverse => reverse_complement_bytes(&template.sequence)?,
        };
        if template_sequence != expected_template {
            bail!(
                "canonical template sequence mismatch for {} from {}",
                template.id,
                output.maf_gz_path.display()
            );
        }
        if read_sequence != emitted_read {
            bail!(
                "canonical read sequence mismatch for {} from {}",
                read_name,
                output.fq_gz_path.display()
            );
        }

        let truth = Pbsim3TruthPath {
            template_name: template.id.clone(),
            chrom: template.chrom.clone(),
            template_start: template.start,
            template_end: template.end,
            read_name,
            read_strand: maf.read_row.strand,
            maf_template_start: maf.template_row.start,
            maf_template_size: maf.template_row.size,
            maf_template_src_size: maf.template_row.src_size,
            maf_read_start: maf.read_row.start,
            maf_read_size: maf.read_row.size,
            maf_read_src_size: maf.read_row.src_size,
            template_sequence,
            emitted_read,
            ordered_path,
            hom_path,
        };
        validate_truth_path(&truth, template)?;
        truths.push(truth);
    }
    Ok(truths)
}

pub fn canonicalize_rows(template_aligned: &str, read_aligned: &str, read_strand: Strand) -> Result<(String, String)> {
    if template_aligned.len() != read_aligned.len() {
        bail!(
            "aligned row length mismatch: template {} vs read {}",
            template_aligned.len(),
            read_aligned.len()
        );
    }
    match read_strand {
        Strand::Forward => Ok((template_aligned.to_string(), read_aligned.to_string())),
        Strand::Reverse => Ok((
            reverse_complement_aligned(template_aligned)?,
            reverse_complement_aligned(read_aligned)?,
        )),
    }
}

pub fn reverse_complement_aligned(seq: &str) -> Result<String> {
    let mut out = String::with_capacity(seq.len());
    for c in seq.chars().rev() {
        if c == '-' {
            out.push('-');
        } else {
            out.push(complement_char(c)?);
        }
    }
    Ok(out)
}

pub fn reverse_complement_bytes(seq: &[u8]) -> Result<Vec<u8>> {
    let mut out = Vec::with_capacity(seq.len());
    for &b in seq.iter().rev() {
        out.push(complement_byte(b)?);
    }
    Ok(out)
}

fn complement_char(c: char) -> Result<char> {
    Ok(match c {
        'A' | 'a' => 'T',
        'C' | 'c' => 'G',
        'G' | 'g' => 'C',
        'T' | 't' => 'A',
        'N' | 'n' => 'N',
        other => bail!("invalid nucleotide '{}' for reverse complement", other),
    })
}

fn complement_byte(b: u8) -> Result<u8> {
    Ok(match b {
        b'A' | b'a' => b'T',
        b'C' | b'c' => b'G',
        b'G' | b'g' => b'C',
        b'T' | b't' => b'A',
        b'N' | b'n' => b'N',
        other => bail!("invalid nucleotide '{}' for reverse complement", other as char),
    })
}

pub fn ungap_bytes(seq: &str) -> Vec<u8> {
    seq.bytes().filter(|&b| b != b'-').collect()
}

pub fn build_ordered_path(template_aligned: &str, read_aligned: &str) -> Result<Vec<(usize, usize)>> {
    if template_aligned.len() != read_aligned.len() {
        bail!(
            "aligned row length mismatch: template {} vs read {}",
            template_aligned.len(),
            read_aligned.len()
        );
    }
    let mut x = 0usize;
    let mut y = 0usize;
    let mut path = vec![(x, y)];
    for (t, r) in template_aligned.bytes().zip(read_aligned.bytes()) {
        match (t, r) {
            (b'-', b'-') => {}
            (tt, rr) if tt != b'-' && rr != b'-' => {
                x += 1;
                y += 1;
                path.push((x, y));
            }
            (tt, b'-') if tt != b'-' => {
                x += 1;
                path.push((x, y));
            }
            (b'-', rr) if rr != b'-' => {
                y += 1;
                path.push((x, y));
            }
            _ => unreachable!(),
        }
    }
    Ok(path)
}

pub fn validate_truth_path(truth: &Pbsim3TruthPath, original_template: &TemplateWindow) -> Result<()> {
    if truth.ordered_path.is_empty() {
        bail!("truth path for {} is empty", truth.template_name);
    }
    if truth.ordered_path[0] != (0, 0) {
        bail!(
            "truth path for {} does not start at (0,0): {:?}",
            truth.template_name,
            truth.ordered_path[0]
        );
    }
    let expected_template = match truth.read_strand {
        Strand::Forward => original_template.sequence.clone(),
        Strand::Reverse => reverse_complement_bytes(&original_template.sequence)?,
    };
    if truth.template_sequence != expected_template {
        bail!(
            "template sequence mismatch for {} after canonicalization",
            truth.template_name
        );
    }
    let end = *truth
        .ordered_path
        .last()
        .ok_or_else(|| anyhow!("missing truth path endpoint for {}", truth.template_name))?;
    if end != (truth.template_sequence.len(), truth.emitted_read.len()) {
        bail!(
            "truth path endpoint mismatch for {}: expected ({}, {}), got {:?}",
            truth.template_name,
            truth.template_sequence.len(),
            truth.emitted_read.len(),
            end
        );
    }
    for pair in truth.ordered_path.windows(2) {
        let dx = pair[1].0 as isize - pair[0].0 as isize;
        let dy = pair[1].1 as isize - pair[0].1 as isize;
        let valid = matches!((dx, dy), (1, 1) | (1, 0) | (0, 1));
        if !valid {
            bail!(
                "invalid path move for {}: {:?} -> {:?}",
                truth.template_name,
                pair[0],
                pair[1]
            );
        }
    }
    if truth.maf_template_size != original_template.sequence.len() {
        bail!(
            "MAF template size mismatch for {}: expected {}, got {}",
            truth.template_name,
            original_template.sequence.len(),
            truth.maf_template_size
        );
    }
    if truth.maf_template_src_size != original_template.sequence.len() {
        bail!(
            "MAF template source size mismatch for {}: expected {}, got {}",
            truth.template_name,
            original_template.sequence.len(),
            truth.maf_template_src_size
        );
    }
    if truth.maf_read_size != truth.emitted_read.len() {
        bail!(
            "MAF read size mismatch for {}: expected {}, got {}",
            truth.read_name,
            truth.emitted_read.len(),
            truth.maf_read_size
        );
    }
    if truth.maf_read_src_size != truth.emitted_read.len() {
        bail!(
            "MAF read source size mismatch for {}: expected {}, got {}",
            truth.read_name,
            truth.emitted_read.len(),
            truth.maf_read_src_size
        );
    }
    Ok(())
}

pub fn write_smoke_test_report(path: &Path, truths: &[Pbsim3TruthPath]) -> Result<()> {
    let mut file = fs::File::create(path)
        .with_context(|| format!("failed to create smoke test report {}", path.display()))?;
    writeln!(file, "truth_count={}", truths.len())?;
    for truth in truths {
        writeln!(
            file,
            "{}\t{}\t{}\t{}\t{}\t{}",
            truth.template_name,
            truth.template_sequence.len(),
            truth.read_name,
            truth.emitted_read.len(),
            match truth.read_strand {
                Strand::Forward => "+",
                Strand::Reverse => "-",
            },
            truth.ordered_path.last().unwrap().0
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reverse_complement_aligned_preserves_gaps() {
        let rc = reverse_complement_aligned("AC-GT-").unwrap();
        assert_eq!(rc, "-AC-GT");
    }

    #[test]
    fn canonicalize_reverse_rows() {
        let template = "AC-GT";
        let read = "ATCG-";
        let (t, r) = canonicalize_rows(template, read, Strand::Reverse).unwrap();
        assert_eq!(t, "AC-GT");
        assert_eq!(r, "-CGAT");
    }

    #[test]
    fn build_path_skips_double_gap_and_reaches_endpoint() {
        let path = build_ordered_path("A-C-", "ATCG").unwrap();
        assert_eq!(path[0], (0, 0));
        assert_eq!(*path.last().unwrap(), (2, 4));
        assert!(path.contains(&(1, 2)));
    }

    #[test]
    fn sample_valid_windows_on_toy_sequence() {
        let windows = sample_valid_windows("chrToy", b"NNNACGTACGTNNACGT", 2, 4, 7).unwrap();
        assert_eq!(windows.len(), 2);
        for window in windows {
            assert_eq!(window.sequence.len(), 4);
            assert!(window.sequence.iter().all(|b| matches!(*b, b'A' | b'C' | b'G' | b'T')));
        }
    }
}
