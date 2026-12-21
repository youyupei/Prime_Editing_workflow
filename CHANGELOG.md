# Changelog

## Unreleased
- `example/`: small MOCK (simulated) data set (reference table, two R1 FASTQs, sample sheet, expected
  output tables) with `example/README.md` documenting the expected output and run time.
- `run_pipeline.sh --example`: runs the example and checks it (`tests/check_example_results.py`).
- Quickstart: the first run is now the example; clearer pipeline-folder name; job script activates conda.

## 0.2.0
- Easier to run: `run_pipeline.sh` wrapper (writes the config, `--check-only`, `--test`, `--slurm`,
  `--conda-prefix`, `--no-conda`, `--set key=value`), `environment.yaml` for Snakemake,
  `script/check_install.sh`.
- Input check before any heavy step (`script/validate_inputs.py`): sample sheet, reference tables,
  FASTQ files, and a wrong-pairing test on the first reads. Friendly messages for config and
  sample-sheet mistakes.
- New outputs: `results_summary.tsv`, `qc_flags.tsv`, `run_info.txt`, `README_results.txt`; the report
  starts with an overview, automatic checks and a glossary, and works without a plasmid sample.
- New settings exposed: `min_alt_reads`, `min_alt_af`, `max_alleles`, `make_report`, `keep_tagged_bam`,
  `keep_mapping_bam`, `preflight_reads`.
- Base quality: the stringent cut (`min_baseq_unintended`, default 40) now applies only to calling
  unintended sites; all read-level assignment, including the read category, uses `min_baseq` (default 20).
- Report fix: a sample with no called unintended site (for example a clean plasmid) no longer stops
  the report ("can't combine <character> and <double>"); the report also prefers the environment's own
  R and pandoc over any other on the PATH.
- Built-in test data (`tests/`), input-check tests and the base-quality test.
- Docs: quickstart with diagram, FAQ, results README.

## 0.1.0
- BAM-based edit calling replacing the FASTQ-based demultiplexing.
