# AnalysisPipeline

Edit calling for pooled prime-editing sensor screens. R1 reads are mapped to the library's
oligos, then per oligo the workflow reports the intended-edit frequency, unintended edits in the
reporter and the allele spectrum. Designed to be run by people who are not bioinformaticians.

```
reference table → make_oligo_reference.py → masked oligo reference (intended + PAM sites as N)
R1 FASTQ        → bowtie2 --local --np 0  → demux_bam.py → count tables + tagged BAM → summary + HTML report
```

**New here? Follow [docs/quickstart.md](docs/quickstart.md)**: install, a mock example (see [example/README.md](example/README.md)), your own data,
troubleshooting. Questions: [docs/faq.md](docs/faq.md). Version: see `VERSION`; changes: `CHANGELOG.md`.

## In three commands

```bash
conda env create -f environment.yaml && conda activate edit-pipeline   # once: installs Snakemake
bash run_pipeline.sh --example --cores 4                                # first run: mock example data in example/ (under 1 minute)
bash run_pipeline.sh --sample-sheet my_samples.tsv --out results --cores 8
```

`run_pipeline.sh` checks your inputs first (and says in plain words what is wrong), writes the
settings to `results/config_used.yaml` and runs Snakemake. `bash run_pipeline.sh --help` lists the
options (`--check-only`, `--no-report`, `--slurm`, `--conda-prefix`, `--no-conda`, `--set key=value`).
An interrupted run continues when the same command is repeated.

To use Snakemake directly instead:

```bash
cp config/example.yaml my_config.yaml        # edit sample_sheet and output_dir
snakemake -s Snakefile --configfile my_config.yaml --use-conda --cores 8 -n   # dry-run
snakemake -s Snakefile --configfile my_config.yaml --use-conda --cores 8
```

Software comes from the conda environments in `envs/` (bowtie2, samtools, Python with pandas + pysam,
R with rmarkdown), built on first use, which needs internet (see the quickstart, "Clusters", for
machines without it). Requires Snakemake ≥ 8; for SLURM also `snakemake-executor-plugin-slurm`.
`bash script/check_install.sh` checks the setup.

## Inputs

- **Sample sheet** (TSV, tab-separated, no comment lines): **required** columns `sample`, `fastq`
  (R1) and `reference`; **optional** columns, used only by the report, `sample_type` (`plasmid`
  for a sample never exposed to the editor) and `group`. See `config/example_sample_sheet.tsv`
  (all five columns) and `config/example_sample_sheet_minimal.tsv` (required only).
- **Reference table** (TSV with a header, one row per oligo): all six columns required,
  `sequence_name`, `wt_reporter`, `mut_reporter`, `extension_loc_in_rep`, `BARCODE_USED` (must be
  unique) and `FINAL_OLIGO`; extra columns are ignored. Column details in
  [docs/quickstart.md](docs/quickstart.md#the-reference-table).
- **Config** (YAML, optional when you use `run_pipeline.sh`; see `config/example.yaml`):
  `sample_sheet` and `output_dir`, plus optional settings. All options are documented at the top of the `Snakefile`.

## Outputs

`README_results.txt` in the results folder explains every file. Main ones:

| path | content |
|------|---------|
| `results_summary.tsv` | one row per sample: reads, share used, covered oligos, median edit efficiency, unintended edits |
| `qc_flags.tsv` | plain-language warnings with a suggested action (also shown at the top of the report) |
| `reports/<report_name>.html` | QC across samples (`report_name` in the config; default `demux_bam<demux_suffix>_report`) |
| `demux_bam/<sample>.intended.tsv` | per oligo: MUT / WT / Other reads, `mut_freq`, read categories |
| `demux_bam/<sample>.unintended_edits.tsv` | unintended edit calls (`reporter_pileup.tsv` has every position) |
| `demux_bam/<sample>.alleles.tsv` | most common reporter sequences per oligo |
| `demux_bam/<sample>.read_stats.tsv` | where each read went (used, barcode_fail, …) |
| `demux_bam/<sample>.tagged.bam` | every read tagged `fs` (filter status), `ic` (intended call), `rc` (read category) |
| `reference/<library>.*` | masked FASTA, bowtie2 index, oligo / site annotation, BED for IGV |
| `mapping/<sample>.bam` | alignments and mapping stats |
| `run_info.txt`, `preflight.txt` | versions and settings of the run; what the input check found |

Positions are 1-based oligo coordinates. Each sample's mapping and tagged BAMs are a few hundred
MB; plan about 1 GB per sample (`keep_tagged_bam=false` / `keep_mapping_bam=false` delete them).

Base-quality cuts: only unintended-site calling (the `reporter_pileup.tsv` counts and the
called unintended sites) uses the stringent `min_baseq_unintended` (default 40). All
read-level assignment uses the lenient `min_baseq` (default 20): the MUT / WT / Other /
LowQual call and the test of whether a read is non-reference at a called unintended site
(read category, tag `rc`). The two are independent: a config that sets only `min_baseq`
leaves the unintended cut at 40.

To match a count to the reads in IGV, group the tagged BAM's alignments by tag `ic`, `fs` or
`rc`. The tags are defined in the BAM header.

## Tests

```bash
bash run_pipeline.sh --test                         # whole workflow on simulated data, with checks
python3 tests/test_validate_inputs.py               # the input check on good and deliberately broken inputs
python3 tests/test_demux_bam_quality.py <folder>    # base-quality rules of demux_bam.py (needs pandas, pysam)
```

## Layout

`run_pipeline.sh` (start here) · `Snakefile` · `script/` (the steps) · `envs/` (tool environments, one
per step type) · `config/` (examples) · `profile/slurm/` (cluster settings) · `docs/` · `tests/`

See [docs/oligo_structure.md](docs/oligo_structure.md) for the oligo and read layout.
