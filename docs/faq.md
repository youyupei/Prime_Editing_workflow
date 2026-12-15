# FAQ

**Which file do I open first?**
`results_summary.tsv` (one row per sample) and `qc_flags.tsv` (warnings). Then the HTML report.

**What does "edit efficiency" or `mut_freq` mean?**
For one oligo, reads are called `MUT` (all of the intended edit present), `WT` (none of it) or `Other`
(something else at the intended sites). *Edit efficiency* in the summary and report is
`MUT / (MUT + WT)`; `mut_freq` in `intended.tsv` is `MUT / (MUT + WT + Other)`. Both run from 0 (no
edit) to 1 (all reads edited).

**What is an unintended edit?**
A position in the reporter, other than the intended edit, where enough reads differ from the
reference: at least `min_alt_reads` reads and `min_alt_af` of the reads (defaults 10 and 5%), using only
bases of high quality (`min_baseq_unintended`, default 40). Intended edits and the PAM edit written by
the pegRNA are never counted. A site seen in the plasmid too is more likely a synthesis or sequencing
artefact than an editing byproduct.

**Do I need a plasmid sample?**
No. With one (`sample_type` = `plasmid`), the report adds comparisons against it. Without one, they are left out.

**Why does the pipeline use only R1?**
R1 covers the barcode, the reporter and the extension, which is all that is needed. R2 does not
align to the oligo as synthesised.

**How long does it take, and how much disk?**
On 8 cores, about 5–15 minutes for a plasmid plus one treated sample of about 3 million reads each;
roughly proportional to the number of reads. Plan about 1 GB of disk per sample (the BAM files are
the largest; `--set keep_tagged_bam=false` and `--set keep_mapping_bam=false` delete them after use).

**Can I run only some samples, or add samples later?**
Yes: `--samples a,b`. Adding samples to the sheet and running the same command again processes only the new ones.

**I changed my sample sheet but nothing re-ran.**
The pipeline re-runs steps whose inputs changed. A new `--out` folder starts from scratch.

**The report failed but I need the numbers.**
The tables (`results_summary.tsv`, `demux_bam/*.tsv`) are written before the report. Use `--no-report`
to skip it.

**Can I try other thresholds without redoing the mapping?**
Yes: `--set demux_suffix=_strict --set min_alt_reads=20` into the same `--out` folder. Mapping is
shared; the new calls go to `demux_bam_strict/` with their own report.

**Where do I report a problem?**
Send the first `ERROR` message, `<results>/preflight.txt`, `<results>/run_info.txt` and the log from
`<results>/logs/` to whoever maintains the pipeline.
