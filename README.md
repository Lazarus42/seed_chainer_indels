# INDELible Repo

Repository for the INDELible experiments.

Included:
- `Cargo.toml`, `Cargo.lock`
- `src/` files needed to build `main_with_indelible`
- `data/` directory
- `analysis_code/sce_simulation_analysis.ipynb`

External requirement:
- INDELible binary

Install:
- Build or install INDELible separately so you have a working `indelible` executable.
- Add the chromosome 1 text sequence file as `data/chr1.txt`.
- The experiments here used human chromosome 1 from hg38.

Verify:
```sh
<path-to-indelible>
```

Notes:
- This repo does not install INDELible for you.
- Pass the executable path explicitly with `--indelible-bin`.
- The code expects the chr1 text sequence file under `data/chr1.txt`.

Typical run:
```sh
cargo run --release --bin main_with_indelible -- --substring --use-indelible \
  --indelible-bin <path-to-indelible> \
  --indelible-work-dir tmp/indelible_runtime \
  --sequence-file data/chr1.txt \
  10 0.1 -k 37 -t 1
```
