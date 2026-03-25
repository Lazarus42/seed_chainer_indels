use basic_seed_chainer::pbsim3_utils;
use clap::{App, Arg};
use std::path::PathBuf;

fn main() {
    let matches = App::new("extract_chr1_templates")
        .version("0.1")
        .about("Extract contiguous chr1 windows into a PBSIM3 template FASTA")
        .arg(
            Arg::with_name("n")
                .help("Number of template windows to extract")
                .required(true)
                .takes_value(true)
                .index(1),
        )
        .arg(
            Arg::with_name("m")
                .help("Template length")
                .required(true)
                .takes_value(true)
                .index(2),
        )
        .arg(
            Arg::with_name("chr1_fasta")
                .long("chr1-fasta")
                .takes_value(true)
                .default_value("data/chr1.fa")
                .help("Path to chr1 FASTA"),
        )
        .arg(
            Arg::with_name("output")
                .long("output")
                .takes_value(true)
                .required(true)
                .help("Output FASTA path for the extracted templates"),
        )
        .arg(
            Arg::with_name("seed")
                .long("seed")
                .takes_value(true)
                .default_value("424242")
                .help("Random seed for reservoir sampling of valid windows"),
        )
        .get_matches();

    let n = matches.value_of("n").unwrap().parse::<usize>().unwrap();
    let m = matches.value_of("m").unwrap().parse::<usize>().unwrap();
    let chr1_fasta = PathBuf::from(matches.value_of("chr1_fasta").unwrap());
    let output = PathBuf::from(matches.value_of("output").unwrap());
    let seed = matches.value_of("seed").unwrap().parse::<u64>().unwrap();

    let templates = pbsim3_utils::extract_chr1_template_windows(&chr1_fasta, n, m, seed)
        .unwrap_or_else(|err| panic!("failed to extract chr1 templates: {:#}", err));
    pbsim3_utils::write_template_windows_fasta(&output, &templates)
        .unwrap_or_else(|err| panic!("failed to write template FASTA {}: {:#}", output.display(), err));

    println!(
        "wrote {} templates of length {} from {} to {}",
        templates.len(),
        m,
        chr1_fasta.display(),
        output.display()
    );
}
