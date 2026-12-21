# Quickstart

This walks you from nothing installed to results. You do not need to know bioinformatics, but you
should be comfortable typing a few commands in a terminal.

![How the pipeline works](workflow.svg)

**What you will do:** install one tool (Snakemake), try the pipeline on the mock example data, then
describe your own samples in a small table and run one command. The pipeline checks your inputs
first and tells you in plain words if something is wrong.

Time: about 15 minutes of your attention. A run takes roughly 5–15 minutes for a plasmid plus one
treated sample of about 3 million reads each, on 8 cores; more samples take longer.

---

## 0. What you need

| need | how to check | if missing |
|---|---|---|
| A terminal on a Linux machine (laptop, server or cluster) | | |
| **conda** (a program that installs software) | `conda --version` | install Miniforge: <https://github.com/conda-forge/miniforge> |
| **Snakemake 8** (runs the pipeline) | `snakemake --version` prints 8.x | `conda env create -f environment.yaml` then `conda activate edit-pipeline`. Only needed if the check says Snakemake is missing; in every new terminal you then have to run the `conda activate` line again |
| Internet **the first time** (to download the tools) | | on a cluster without internet on compute nodes, see "Clusters" below |
| Your data: one R1 FASTQ file per sample, and one reference table per library | | see step 3 |

## 1. Get the pipeline and check the setup

Go into the pipeline folder (the one containing `Snakefile` and `run_pipeline.sh`; its name is
whatever you cloned or were given, for example `Prime_Editing_workflow` or `AnalysisPipeline`):

```bash
cd /path/to/the/pipeline/folder
ls          # you should see Snakefile, run_pipeline.sh, README.md, config, docs, example, script
```

If you cannot write in that folder (for example it is a shared copy), copy it first and work in the
copy: `cp -r /path/to/AnalysisPipeline ~/my_analysis && cd ~/my_analysis`. Your results go to a
different folder (step 5), so the pipeline folder itself stays clean. Run the next command from
whichever folder you are working in:

```bash
bash script/check_install.sh
```

It prints `PASS`, `WARN` or `FAIL` for each need in the table above. Fix any `FAIL` first.

## 2. Your first run: the mock example

```bash
bash run_pipeline.sh --example --cores 4
```

This runs the whole pipeline on the small **mock (simulated, not real)** data set in `example/`
(two samples, 10 oligos), then checks the answers. It takes **under a minute** (the first time the
tools are downloaded, which can take 5–10 more) and ends with `11/11 checks passed`. If it does,
your installation works. Results are in `example_output/` (delete it afterwards if you like).

`example/README.md` explains every input file (including the six-column reference table and the
sample sheet), lists the files you should find in `example_output/` and shows the expected
numbers, so you can compare with `example_output/results_summary.tsv`. If a check fails, see
"If something goes wrong" below.

Optional: `bash run_pipeline.sh --test` does the same on a larger simulated data set (about 5
minutes; results in `pipeline_test_output/`).

## 3. Describe your samples

Look at `example/example_sample_sheet.tsv` and `example/example_reference.txt` first: they are a
working sample sheet and reference table. Then copy the example sample sheet and edit it in a text editor:

```bash
cp config/example_sample_sheet.tsv my_samples.tsv
```

It has one row per sample (samples made from the same library all name the same reference table).
Columns are separated by **tabs** (not spaces). The file can be saved anywhere; you give its path
in step 4. A sheet cannot contain comment lines, so required and optional columns are listed here:

| column | required? | what to put |
|---|---|---|
| `sample` | **required** | a short name of your choice, no spaces |
| `fastq` | **required** | the full path to that sample's R1 FASTQ file (`.fastq.gz` is fine) |
| `reference` | **required** | the full path to the reference table of its library |
| `sample_type` | optional | `plasmid` for the library sample that was never edited; otherwise empty. Only the report uses it |
| `group` | optional | any label to group samples in the report, e.g. the cell line. Leave empty and samples are grouped by their reference table. Only the report uses it |

If you do not need the optional columns, start from `config/example_sample_sheet_minimal.tsv`.
If you keep an optional column, keep its tab in every row even when the cell is empty.

A **plasmid sample** (the library sequenced before any editing) is optional but useful: the report
then compares the unintended edits of every sample of that library with it, to separate editing
byproducts from errors already present in the library. Without one, those comparisons are left out.

### The reference table

Each `reference` path points to a tab-separated text file with a header and one row per oligo
(barcode). **All six columns are required**; extra columns are ignored.

| column | what it holds |
|---|---|
| `sequence_name` | name of the oligo design. Several barcodes may share one name (replicate barcodes); it need not be unique |
| `BARCODE_USED` | the 12-base barcode, as it appears in `FINAL_OLIGO`. **Must be unique** in the table, and occur exactly once in its `FINAL_OLIGO` |
| `FINAL_OLIGO` | the full synthesised oligo sequence (layout in [oligo_structure.md](oligo_structure.md)) |
| `wt_reporter` | the unedited 70-base reporter. It must sit directly after the barcode in `FINAL_OLIGO` |
| `mut_reporter` | the reporter with the intended edit; same length as `wt_reporter`. Positions where the two differ are the intended sites |
| `extension_loc_in_rep` | where the pegRNA extension writes in the reporter, as `start-end` counted from 0 with `end` not included (`12-49` covers 37 bases). Its length (`end` − `start`) also locates the extension in `FINAL_OLIGO` |

An oligo whose barcode or reporter cannot be found in `FINAL_OLIGO`, or whose `extension_loc_in_rep`
cannot be read, is skipped with a warning and its reads are not counted. The input check tells you
how many.

## 4. Check your inputs (nothing heavy runs)

```bash
bash run_pipeline.sh --sample-sheet my_samples.tsv --out results --check-only
```

This reads your sheet and reference tables, looks at the first reads of every FASTQ to confirm they
belong to the reference table you named, and shows what would run. Every problem is listed with
**HOW TO FIX**. Repeat until it says `0 error(s)`. It only creates the output folder with
`config_used.yaml` (and a hidden `.snakemake` folder) there; nothing heavy runs. Go on to step 5 when there are no errors. (Step 5
repeats this check and stops before running anything if an error is left.)

## 5. Run

```bash
bash run_pipeline.sh --sample-sheet my_samples.tsv --out results --cores 8
```

`results` is the output folder (created for you; use a new or empty one). `--cores` is the number of
CPU cores to use: `nproc` shows how many your machine has (use at most that many). If the run is
interrupted, run the same command again: finished steps are not repeated. All options
(`bash run_pipeline.sh --help`):

| option | meaning |
|---|---|
| `--sample-sheet FILE`, `--out FOLDER` | required (except with `--test`) |
| `--cores N` | CPU cores, default 4 |
| `--samples a,b` | run only these samples of the sheet |
| `--check-only` | check the inputs and show what would run; nothing runs |
| `--no-report` | skip the HTML report |
| `--slurm` | submit one job per step to a SLURM cluster |
| `--conda-prefix DIR`, `--no-conda` | where the tool environments are, or use tools already installed (see "Clusters") |
| `--set key=value` | change a setting (see "Settings" below), can be repeated |
| `--example` | run on the mock example data in `example/` (your first run) |
| `--test` | run on larger simulated test data |

## 6. Look at the results

Everything is in the results folder; `README_results.txt` there explains every file. From the
terminal: `ls results`, then `cat results/results_summary.tsv` and `cat results/qc_flags.tsv`.

| open this | to see |
|---|---|
| `results_summary.tsv` | one row per sample: reads, share used, covered oligos, typical edit efficiency, unintended edits found (columns explained below) |
| `qc_flags.tsv` | warnings in plain language, each with something to try. No warning lines = no problem found |
| `reports/demux_bam_report.html` | the full report. It is one file: copy it to your own computer and open it in a web browser |
| `demux_bam/<sample>.intended.tsv` | for each oligo: reads with the intended edit (`MUT`), without (`WT`), and `mut_freq` |
| `demux_bam/<sample>.unintended_edits.tsv` | unintended edits that were called |

Columns of `results_summary.tsv`:

| column | meaning |
|---|---|
| `input_reads`, `aligned_pct` | reads in the FASTQ file, and the % that aligned to any oligo |
| `used_reads`, `used_pct` | reads that passed every filter and were counted, and their % of all reads |
| `barcode_fail_pct` | % of reads dropped because their barcode did not match cleanly (high = wrong reference table) |
| `oligos`, `covered_oligos`, `covered_pct` | oligos in the reference table; those with enough reads (MUT + WT at least `report_min_assigned_reads`); and the % |
| `median_edit_efficiency` | over the covered oligos, the middle value of MUT / (MUT + WT): 0 = no edit, 1 = all reads edited |
| `oligos_with_unintended_call`, `unintended_sites` | how many oligos, and how many positions, have an unintended edit |

**Quick check that it worked:** `qc_flags.tsv` has no `warning` lines, `used_pct` is high (close to
100 for clean data), and the plasmid sample (if any) has an edit efficiency near 0. A `LOW_READS`
warning only means a small FASTQ file, as in the built-in test.

---

## Settings you can change

Pass any of these with `--set key=value` (or put them in a config file, see `config/example.yaml`).
The defaults are fine for a first run.

| setting | default | meaning |
|---|---|---|
| `min_baseq` | 20 | reads whose bases at the intended sites are below this quality are not called (kept lenient on purpose) |
| `min_baseq_unintended` | 40 | stricter quality used only to call unintended edits |
| `min_alt_reads`, `min_alt_af` | 10, 0.05 | a position is an unintended edit if at least this many reads and this fraction of reads differ from the reference |
| `report_min_assigned_reads` | 20 | an oligo is "covered" in the report when MUT + WT reads reach this |
| `keep_tagged_bam`, `keep_mapping_bam` | true | set false to delete the BAM files after use and save disk space |
| `preflight_reads` | 20000 | reads per sample used by the barcode check of the inputs (0 skips it) |
| `demux_suffix` | empty | e.g. `_strict`: keeps a second set of calls beside the first (mapping is shared) |

## If something goes wrong

The pipeline stops with a message. Read the **first** `ERROR` line. Common ones:

| message | what it means | what to do |
|---|---|---|
| `header line is separated by spaces / commas, not by tabs` | the sample sheet is not tab-separated | save as tab-separated text (Excel: Save As > Text (Tab delimited)) |
| `missing required column(s): ...` | the sheet's first line lacks `sample`, `fastq` or `reference` | fix the header |
| `duplicate sample name` | two rows have the same `sample` | give each sample a unique name |
| `FASTQ file not found` | a path is wrong | check it with `ls -l <path>` |
| `only N% of the first reads contain a barcode of <table>` | the sample is paired with the wrong reference table, or the FASTQ is not R1 of this library | fix the `reference` or `fastq` column |
| `barcodes occur in more than one row` | two oligos share a barcode | make `BARCODE_USED` unique |
| `none of the N oligos ... can be used` | the reference columns do not hold what their names say | compare with the table above |
| `N oligos ... will be skipped` (warning) | some rows cannot be used | fix them if their reads should be counted |
| `snakemake: command not found` | Snakemake is not installed or not active | step 0 |
| a long pause, then a conda error | no internet to download the tools | see "Clusters" |
| `Error in rule report` | the report failed, the tables are still there | open `results_summary.tsv`; send `logs/` and the message to whoever maintains the pipeline |

Full logs: `<results>/logs/` and `<results>/.snakemake/log/`. More questions: [faq.md](faq.md).

## Clusters

**SLURM:** `bash run_pipeline.sh ... --slurm` submits one job per step (settings in `profile/slurm/config.yaml`).
Do not run a big job on the login node; put it in a job script, for example `run_my_data.sh`:

```bash
#!/bin/bash
#SBATCH --job-name=edit-pipeline
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
source "$(conda info --base)/etc/profile.d/conda.sh" && conda activate edit-pipeline   # gives the job Snakemake
cd /path/to/the/pipeline/folder
bash run_pipeline.sh --sample-sheet my_samples.tsv --out results --cores 8
```

and submit it with `sbatch run_my_data.sh` (check with `squeue -u $USER`; output goes to `slurm-<jobid>.out`).
Adjust partition, memory and time to your cluster; more samples need more time.

**No internet on the compute nodes:** the tools are downloaded into private environments the first
time. Do this once on a machine that has internet, into a shared folder:

```bash
bash run_pipeline.sh --test --conda-prefix /path/to/shared/conda/envs
```

then use `--conda-prefix /path/to/shared/conda/envs` (or `export PIPELINE_CONDA_PREFIX=...`) in every
run on the compute nodes.

**Tools already installed (no conda):** `bash run_pipeline.sh ... --no-conda` uses `bowtie2`,
`samtools`, Python (`pandas`, `pysam`) and R (`rmarkdown` and the packages in `envs/report.yaml`)
from your PATH.
