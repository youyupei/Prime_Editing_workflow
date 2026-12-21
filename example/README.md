# Mock example data set

**These data are MOCK (simulated), not real sequencing data.** They were made by
`example/make_example.py` (the simulator in `tests/make_test_data.py`). Use them to learn the
workflow and to check that your installation works. The numbers are not biological results.

It is small (43 KB) so it lives in the repository, and a run takes **under 1 minute** once the
tools are installed (37 s measured with 4 cores, including the HTML report; the first run may add
5–10 minutes to download the tools).

## Run it

From the pipeline folder (the one containing `run_pipeline.sh`):

```bash
bash run_pipeline.sh --example --cores 4
```

Results go to `example_output/` (use `--out FOLDER` to choose another). The run ends with
`11/11 checks passed`. `--example` simply runs the pipeline on the files below and then compares
the results with what was planted in the mock data (`tests/check_example_results.py`). Running the
same sample sheet yourself works too (it teaches the sheet format):

```bash
bash run_pipeline.sh --sample-sheet example/example_sample_sheet.tsv --out example_output --cores 4
```

(from the pipeline folder: the sheet uses short paths such as `example/...`, counted from where you
run the command. `run_pipeline.sh` turns them into full paths in `example_output/sample_sheet_used.tsv`.
For your own data full paths starting with `/` are the safest.)

## What is in this folder

| file | what it is |
|---|---|
| `example_reference.txt` | the **reference table**: 10 oligos (5 designs, 2 barcodes each), the six required columns |
| `example_plasmid_R1.fastq.gz` | mock R1 reads of the unedited library: 1,412 reads, 100–200 per barcode |
| `example_treated_R1.fastq.gz` | mock R1 reads of an edited sample: 1,492 reads, 100–200 per barcode |
| `example_sample_sheet.tsv` | the **sample sheet**: one row per sample, pointing to the files above |
| `truth.tsv` | what was planted in the mock reads (4 unintended edits), used by the check |
| `expected_output/` | copies of the key result tables from a real run, to compare with yours |
| `make_example.py` | rebuilds all of the above (not needed to run the example) |

### The reference table (`example_reference.txt`)

Tab-separated, one header line, **exactly these six columns** (extra columns are ignored):

| column | in the example |
|---|---|
| `sequence_name` | `design1` … `design5` (two barcodes share a name) |
| `BARCODE_USED` | 12 bases, unique in the table (e.g. `ACGTCAGCACGA`) |
| `FINAL_OLIGO` | the full oligo; contains the barcode once, directly followed by `wt_reporter` |
| `wt_reporter` | the unedited 70-base reporter |
| `mut_reporter` | the same reporter with the intended edit (one base differs from `wt_reporter`) |
| `extension_loc_in_rep` | `20-55`: **0-based** start and end (end not included), counted from the first base of the reporter, so it covers bases 21–55 in everyday counting |

See [../docs/quickstart.md](../docs/quickstart.md#the-reference-table) for the full rules.

### The sample sheet (`example_sample_sheet.tsv`)

| sample | fastq | reference | sample_type | group |
|---|---|---|---|---|
| `example_plasmid` | `example/example_plasmid_R1.fastq.gz` | `example/example_reference.txt` | `plasmid` | `mock` |
| `example_treated` | `example/example_treated_R1.fastq.gz` | `example/example_reference.txt` | (empty) | `mock` |

## Expected output

The output folder (`example_output/`) should contain:

| file | what it is |
|---|---|
| `results_summary.tsv` | **start here**: one row per sample |
| `qc_flags.tsv` | warnings in plain language |
| `reports/demux_bam_report.html` | the full report (about 1.9 MB; open in a web browser) |
| `demux_bam/<sample>.intended.tsv` | per oligo: reads with the intended edit (MUT), without (WT), `mut_freq` |
| `demux_bam/<sample>.unintended_edits.tsv` | unintended edits that were called |
| `demux_bam/<sample>.{alleles,reporter_pileup,read_stats}.tsv`, `.tagged.bam` | detailed tables and the tagged alignment |
| `reference/`, `mapping/`, `logs/` | the reference built from your table, alignments, log files |
| `README_results.txt`, `run_info.txt`, `preflight.txt`, `config_used.yaml` | explanation of every file, versions and settings, the input check |

### `results_summary.tsv` (should look like this; read counts are exact, they come from fixed files)

| sample | input_reads | aligned_pct | used_reads | used_pct | barcode_fail_pct | oligos | covered_oligos | median_edit_efficiency | oligos_with_unintended_call | unintended_sites |
|---|---|---|---|---|---|---|---|---|---|---|
| example_plasmid | 1412 | 100.0 | 1411 | 99.9 | 0.1 | 10 | 10 | 0.000 | 0 | 0 |
| example_treated | 1492 | 100.0 | 1488 | 99.7 | 0.3 | 10 | 10 | 0.372 | 4 | 4 |

- Both samples use almost every read and cover all 10 oligos.
- The plasmid sample has **no edits** (edit efficiency 0, no unintended edits), as expected for a library that was never edited.
- The treated sample has a typical edit efficiency of about 0.37 (37% of reads carry the intended edit; 0 = none, 1 = all) and **4 unintended edits**, which are exactly the 4 planted in `truth.tsv`.

### `qc_flags.tsv`

Two `LOW_READS` warnings (one per sample: "only 1,412 reads in the FASTQ file" / "only 1,492 …").
**This is expected**: the example is tiny. Any other warning means something is wrong.

### `demux_bam/example_treated.intended.tsv` (a few of the 10 rows; columns shortened)

| barcode | sequence_name | intended_sites | reads_used | MUT | WT | mut_freq |
|---|---|---|---|---|---|---|
| ACGTCAGCACGA | design1 | 160:T>A | 151 | 55 | 95 | 0.367 |
| AACTTGTTGGCC | design2 | 162:A>C | 103 | 35 | 68 | 0.340 |
| ACCCCATCGGAC | design5 | 165:G>T | 174 | 109 | 65 | 0.626 |

(`intended_sites`: position in `FINAL_OLIGO` and the intended change; MUT / WT: reads with / without the edit.)

### `demux_bam/example_treated.unintended_edits.tsv`

4 rows, one per planted unintended edit: barcodes `ACGTCAGCACGA` and `GCTAAAGACAAT` at position 133
(T→C, about 12% and 11% of reads), `CTTAAGGGTTAA` and `GTAAGTGTGATG` at position 188 (T→G, about 13%
and 8%). The file for the plasmid sample has only the header line.

The complete tables are in `expected_output/`. Your numbers must match for the read counts; the
others may differ in the last digits if a tool version differs.

## What the check does (the `11/11 checks passed` line)

For both samples: 10 oligos, all covered; at least 95% of reads used. Plasmid: median edit
efficiency ≤ 0.02 and no unintended edits. Treated: median edit efficiency between 0.25 and 0.5 and
the unintended edits found equal the 4 planted ones. No warnings other than `LOW_READS`. The HTML report exists.

If a check shows `FAIL`, see "If something goes wrong" in [../docs/quickstart.md](../docs/quickstart.md).
