# PBSIM3 Repo

Repository for the PBSIM3 experiments.

Included:
- `Cargo.toml`, `Cargo.lock`
- `src/` files needed to build `main_pbsim3` and `extract_chr1_templates`
- `data/` directory
- `analysis_code/sce_simulation_analysis.ipynb`

External requirement:
- PBSIM3 binary
- PBSIM3 model file

Install:
- Build or install PBSIM3 separately so you have a working `pbsim` executable.
- Keep a PBSIM3 model file available, for example `QSHMM-RSII.model`.
- Add the chromosome 1 FASTA file as `data/chr1.fa`.
- The experiments here used human chromosome 1 from hg38.

Verify:
```sh
<path-to-pbsim> --help
ls <path-to-model>
```

Notes:
- This repo does not install PBSIM3 for you.
- Pass the binary and model paths explicitly with `--pbsim3-bin` and `--pbsim3-model`.
- The code expects the chr1 FASTA file under `data/chr1.fa`.

Typical run:
```sh
cargo run --release --bin main_pbsim3 -- --theta 0.1 -k 46 -t 1 \
  --chr1-fasta data/chr1.fa \
  --pbsim3-bin <path-to-pbsim> \
  --pbsim3-model <path-to-model> \
  --pbsim3-work-dir tmp/pbsim3_runtime \
  --output-csv tmp/pbsim3_runtime/results.csv \
  --seed 424242 100
```
