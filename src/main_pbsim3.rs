use basic_seed_chainer::pbsim3_utils;
use basic_seed_chainer::seeding_methods;
use basic_seed_chainer::simulation_utils;
use basic_seed_chainer::avl_tree::SearchTree;
use bio::alignment::pairwise::*;
use clap::{App, Arg};
use rayon::prelude::*;
use std::collections::HashSet;
use std::fs::{metadata, OpenOptions};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::time::Instant;

fn append_result_csv<P: AsRef<Path>>(
    path: P,
    n_templates: usize,
    m: usize,
    k: usize,
    recoverability: f64,
    expected_runtime: f64,
) -> std::io::Result<()> {
    let new_file = !path.as_ref().exists() || metadata(&path)?.len() == 0;
    let file = OpenOptions::new()
        .create(true)
        .append(true)
        .open(&path)?;
    let mut w = BufWriter::new(file);
    if new_file {
        writeln!(w, "n_templates,m,k,recoverability,expected_runtime")?;
    }
    writeln!(
        w,
        "{},{},{},{:.17},{:.17}",
        n_templates, m, k, recoverability, expected_runtime
    )?;
    w.flush()?;
    Ok(())
}

fn scheduled_n_m(theta: f64, k: usize) -> (usize, usize) {
    let alpha = -((1.0 - theta) as f64).log(4.0);
    let c = 3.0 / (1.0 - 2.0 * alpha);
    let n = 4.0_f64.powf(k as f64 * (1.0 - 2.0 * alpha) / 3.0) + 10.0;
    let n = n as usize;
    let avg = ((2.0 * c * alpha) + 1.0) / 2.0;
    let m = (n as f64).powf(avg) as usize;
    (n, m)
}

fn evaluate_truth_example(
    source_sequence: &[u8],
    read_sequence: &[u8],
    hom_path: &HashSet<(usize, usize)>,
    k: usize,
    v: usize,
    t: usize,
    window: usize,
    use_minimizers: bool,
    use_wfa: bool,
    print_all_debug: bool,
) -> (f64, f32, f32) {
    let now = Instant::now();
    let source_seeds;
    let read_seeds;
    if !use_minimizers {
        source_seeds = seeding_methods::open_sync_seeds(source_sequence, k, v, t).0;
        read_seeds = seeding_methods::open_sync_seeds(read_sequence, k, v, t).0;
    } else {
        source_seeds = seeding_methods::minimizer_seeds(source_sequence, window, k).0;
        read_seeds = seeding_methods::minimizer_seeds(read_sequence, window, k).0;
    }
    if print_all_debug {
        println!("Seeding time {}", now.elapsed().as_secs_f32());
    }

    let mut anchors = vec![];
    anchors.reserve(source_sequence.len());
    let now = Instant::now();
    for (kmer, read_positions) in read_seeds.iter() {
        if source_seeds.contains_key(kmer) {
            let source_positions = &source_seeds[kmer];
            for pos1 in source_positions {
                for pos2 in read_positions {
                    anchors.push((*pos1, *pos2));
                }
            }
        }
    }
    anchors.sort();
    if print_all_debug {
        println!("Number of anchors is {}", anchors.len());
        println!("Anchor finding time {}", now.elapsed().as_secs_f32());
    }

    let w = 10.0;
    let offset = 100usize;
    let zeta = w / source_sequence.len().max(1) as f64;
    let mut f = vec![w];
    let mut pointer_array = vec![0; anchors.len()];
    let mut avl_tree: SearchTree<[usize; 2]> = SearchTree::new();

    let now = Instant::now();
    for (i, anchor) in anchors.iter().enumerate() {
        avl_tree.insert([anchor.1, i]);
    }
    if !anchors.is_empty() {
        avl_tree.update_query_info(
            [anchors[0].1, 0],
            w + zeta * (anchors[0].1 + anchors[0].0) as f64,
            0,
            100 * anchors[0].0 + offset,
            100 * anchors[0].1 + offset,
        );
    }

    for i in 1..anchors.len() {
        let (best_score, best_id) = avl_tree.mrq(
            [0, 0],
            [anchors[i].1, i],
            100 * anchors[i].0 + offset,
            100 * anchors[i].1 + offset,
        );
        let (best_f_i, best_j) = if best_score == i64::MIN {
            (w, i)
        } else {
            (
                best_score as f64 - zeta * (anchors[i].0 + anchors[i].1) as f64 + w,
                best_id,
            )
        };

        f.push(best_f_i);
        avl_tree.update_query_info(
            [anchors[i].1, i],
            best_f_i + zeta * (anchors[i].0 + anchors[i].1) as f64,
            i,
            100 * anchors[i].0 + offset,
            100 * anchors[i].1 + offset,
        );
        if best_j != usize::MAX {
            pointer_array[i] = best_j;
        }
    }
    let chain_time = now.elapsed().as_secs_f32();

    let mut vec: Vec<_> = f.iter().enumerate().collect();
    vec.sort_by(|(_, v0), (_, v1)| v1.partial_cmp(v0).unwrap());

    let mut best_chain = Vec::new();
    if let Some(&(mut curr_i, _)) = vec.get(0) {
        while let Some(&prev_i) = pointer_array.get(curr_i) {
            if prev_i == curr_i {
                break;
            }
            if let Some(anchor) = anchors.get(curr_i) {
                best_chain.push(*anchor);
            } else {
                break;
            }
            curr_i = prev_i;
        }
        if let Some(anchor) = anchors.get(curr_i) {
            best_chain.push(*anchor);
        }
    }

    let recoverability = simulation_utils::get_exact_recoverability(&best_chain, hom_path, k);

    let mut gap_intervals = vec![];
    let mut curr_r_end = 0usize;
    let mut curr_q_end = 0usize;
    for (iter_idx, anchor) in best_chain.iter().rev().enumerate() {
        if iter_idx > 0 && anchor.0 > curr_r_end + 1 && anchor.1 > curr_q_end + 1 {
            let rgap = (curr_r_end, anchor.0 - 1);
            let qgap = (curr_q_end, anchor.1 - 1);
            gap_intervals.push((rgap, qgap));
        }
        curr_r_end = anchor.0 + k - 1;
        curr_q_end = anchor.1 + k - 1;
    }

    let score = |a: u8, b: u8| if a == b { 1i32 } else { -1i32 };
    let now = Instant::now();
    let mut aligner = Aligner::new(-5, -1, &score);
    for gap in gap_intervals {
        if !use_wfa {
            let _alignment = aligner.global(
                &source_sequence[gap.0 .0..gap.0 .1],
                &read_sequence[gap.1 .0..gap.1 .1],
            );
        }
    }
    let align_time = now.elapsed().as_secs_f32();

    (recoverability, align_time, chain_time)
}

fn main() {
    let matches = App::new("main_pbsim3")
        .version("0.1")
        .about("Seed-chain-extend evaluation on PBSIM3 template-mode reads from chr1")
        .arg(
            Arg::with_name("sketch")
                .short("s")
                .help("Use sketching. Default is no sketching"),
        )
        .arg(
            Arg::with_name("minimizer")
                .short("m")
                .help("Use minimizers instead of open syncmers"),
        )
        .arg(
            Arg::with_name("wfa")
                .long("wfa")
                .help("Use wavefront aligner instead of standard DP for extension"),
        )
        .arg(
            Arg::with_name("n")
                .help("Number of chr1-derived templates / trials")
                .takes_value(true)
                .index(1),
        )
        .arg(
            Arg::with_name("template_len")
                .help("Template length m")
                .takes_value(true)
                .index(2),
        )
        .arg(
            Arg::with_name("theta")
                .long("theta")
                .takes_value(true)
                .help("If set, derive per-k substring schedule (n_source, m_template) from theta like the existing substring experiments"),
        )
        .arg(
            Arg::with_name("k")
                .short("k")
                .takes_value(true)
                .help("Maximum value of k (half-open range 20..k, default 21)"),
        )
        .arg(
            Arg::with_name("threads")
                .short("t")
                .takes_value(true)
                .help("Number of threads (default 20)"),
        )
        .arg(
            Arg::with_name("chr1_fasta")
                .long("chr1-fasta")
                .takes_value(true)
                .default_value("data/chr1.fa")
                .help("Path to chr1 FASTA"),
        )
        .arg(
            Arg::with_name("pbsim3_bin")
                .long("pbsim3-bin")
                .takes_value(true)
                .default_value("tmp/pbsim3_probe/pbsim3_src/src/pbsim")
                .help("Path to PBSIM3 binary"),
        )
        .arg(
            Arg::with_name("pbsim3_model")
                .long("pbsim3-model")
                .takes_value(true)
                .default_value("tmp/pbsim3_probe/pbsim3_src/data/QSHMM-RSII.model")
                .help("Path to PBSIM3 qshmm model"),
        )
        .arg(
            Arg::with_name("pbsim3_work_dir")
                .long("pbsim3-work-dir")
                .takes_value(true)
                .default_value("tmp/pbsim3_runtime")
                .help("Base directory for PBSIM3 scratch runs"),
        )
        .arg(
            Arg::with_name("output_csv")
                .long("output-csv")
                .takes_value(true)
                .default_value("pbsim3_recoverability.csv")
                .help("CSV path for PBSIM3 experiment output"),
        )
        .arg(
            Arg::with_name("seed")
                .long("seed")
                .takes_value(true)
                .default_value("424242")
                .help("Seed for chr1 window sampling and PBSIM3"),
        )
        .get_matches();

    let print_all_debug = false;
    let sketch = matches.is_present("sketch");
    let use_minimizers = matches.is_present("minimizer");
    let use_wfa = matches.is_present("wfa");
    let theta = matches
        .value_of("theta")
        .map(|s| s.parse::<f64>().unwrap());
    let n_templates = matches
        .value_of("n")
        .map(|s| s.parse::<usize>().unwrap())
        .unwrap_or(1);
    let fixed_m = matches
        .value_of("template_len")
        .map(|s| s.parse::<usize>().unwrap());
    let max_k = matches.value_of("k").unwrap_or("21").parse::<usize>().unwrap();
    let threads = matches
        .value_of("threads")
        .unwrap_or("20")
        .parse::<usize>()
        .unwrap();
    let chr1_fasta = PathBuf::from(matches.value_of("chr1_fasta").unwrap());
    let pbsim3_bin = PathBuf::from(matches.value_of("pbsim3_bin").unwrap());
    let pbsim3_model = PathBuf::from(matches.value_of("pbsim3_model").unwrap());
    let pbsim3_work_dir = PathBuf::from(matches.value_of("pbsim3_work_dir").unwrap());
    let output_csv = PathBuf::from(matches.value_of("output_csv").unwrap());
    let seed = matches.value_of("seed").unwrap().parse::<u64>().unwrap();

    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build_global()
        .unwrap();

    for k in 20..max_k {
        let (source_n, m) = if let Some(theta) = theta {
            let (source_n, scheduled_m) = scheduled_n_m(theta, k);
            let m = fixed_m.unwrap_or(scheduled_m);
            (source_n, m)
        } else {
            let m = fixed_m.unwrap_or_else(|| {
                panic!("template_len m is required when --theta is not supplied")
            });
            (m, m)
        };
        let run_seed = seed + k as u64;
        let run_dir = pbsim3_utils::create_pbsim3_run_dir(&pbsim3_work_dir)
            .unwrap_or_else(|err| panic!("failed to create PBSIM3 run dir: {:#}", err));
        let template_fasta = run_dir.join("templates.fa");
        let templates =
            pbsim3_utils::extract_chr1_template_windows(&chr1_fasta, n_templates, m, run_seed)
                .unwrap_or_else(|err| panic!("failed to extract chr1 templates: {:#}", err));
        pbsim3_utils::write_template_windows_fasta(&template_fasta, &templates)
            .unwrap_or_else(|err| panic!("failed to write template FASTA: {:#}", err));

        let config = pbsim3_utils::default_config(&pbsim3_model);
        let config = pbsim3_utils::Pbsim3Config {
            seed: run_seed,
            ..config
        };
        pbsim3_utils::run_pbsim3_template_mode(&pbsim3_bin, &run_dir, &template_fasta, &config)
            .unwrap_or_else(|err| panic!("PBSIM3 template-mode run failed: {:#}", err));
        let truths =
            pbsim3_utils::reconstruct_truth_paths(&run_dir, &config.output_prefix, &templates)
                .unwrap_or_else(|err| panic!("failed to reconstruct PBSIM3 truth paths: {:#}", err));

        let smoke_report = run_dir.join("smoke_validation.txt");
        pbsim3_utils::write_smoke_test_report(&smoke_report, &truths)
            .unwrap_or_else(|err| panic!("failed to write smoke validation report: {:#}", err));
        let d = if sketch { k.saturating_sub(6) } else { 1 };
        let window = 2 * d - 1;
        let v = k - d + 1;
        let t = (k - v + 1) / 2 + 1;
        println!(
            "PBSIM3 template experiment: trials = {}, source_n = {}, m = {}, k = {}",
            n_templates, source_n, m, k
        );

        let recov = Mutex::new(0.0f64);
        let align_times = Mutex::new(Vec::new());
        let chain_times = Mutex::new(Vec::new());

        truths.par_iter().for_each(|truth| {
            let (recoverability, align_time, chain_time) = evaluate_truth_example(
                &truth.template_sequence,
                &truth.emitted_read,
                &truth.hom_path,
                k,
                v,
                t,
                window,
                use_minimizers,
                use_wfa,
                print_all_debug,
            );
            *recov.lock().unwrap() += recoverability;
            align_times.lock().unwrap().push(align_time);
            chain_times.lock().unwrap().push(chain_time);
        });

        let align_times = align_times.into_inner().unwrap();
        let chain_times = chain_times.into_inner().unwrap();
        let align_mean = align_times.iter().sum::<f32>() as f64 / truths.len() as f64;
        let chain_mean = chain_times.iter().sum::<f32>() as f64 / truths.len() as f64;
        let expected_runtime = align_mean + chain_mean;
        let recov_val = *recov.lock().unwrap() / truths.len() as f64;

        append_result_csv(&output_csv, truths.len(), m, k, recov_val, expected_runtime)
            .unwrap_or_else(|err| panic!("failed to append PBSIM3 results CSV: {:#}", err));
        println!(
            "Mean exact recoverability for k {} is {}",
            k, recov_val
        );
        println!("Mean extend time {}", align_mean);
        println!("Mean chain time {}", chain_mean);
    }
}
