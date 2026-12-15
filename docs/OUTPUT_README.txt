What is in this results folder
==============================

START HERE
  results_summary.tsv          One row per sample: reads, share of reads used, how many oligos
                               have enough reads, the typical edit efficiency (median over those
                               oligos of MUT / (MUT + WT)) and how many unintended edits were found.
                               Columns: input_reads and aligned_pct (reads in the FASTQ, % aligned to an
                               oligo); used_reads and used_pct (reads that passed every filter);
                               barcode_fail_pct (high = wrong reference table); oligos, covered_oligos,
                               covered_pct (oligos with enough MUT + WT reads); median_edit_efficiency
                               (0 = no edit, 1 = all edited); oligos_with_unintended_call, unintended_sites.
  qc_flags.tsv                 Plain-language warnings (empty of warnings = no problem found).
                               Each line says what looks wrong and what to try.
  reports/demux_bam_report.html
                               The full report with figures. Copy it to your own computer and
                               open it in a web browser. It begins with the warnings and a glossary.

THE DETAILED TABLES (one set per sample, in demux_bam/)
  <sample>.intended.tsv        One row per oligo: reads with the intended edit (MUT), without it
                               (WT), something else (Other), too low quality to call (LowQual),
                               and mut_freq = MUT / (MUT + WT + Other).
  <sample>.unintended_edits.tsv  Positions in the reporter, other than the intended edit, where
                               enough reads differ from the reference to count as an unintended edit.
  <sample>.reporter_pileup.tsv Every reporter position of every oligo with its base counts.
  <sample>.alleles.tsv         The most common reporter sequences of each oligo.
  <sample>.read_stats.tsv      Where every read went: used, or the reason it was not used.
  <sample>.tagged.bam          Every read with tags, to look at in a genome viewer (IGV):
                               fs = why the read was or was not used, ic = call at the intended
                               site, rc = read category. Needs <sample>.tagged.bam.bai beside it.

BEHIND THE SCENES
  reference/                   The oligo reference built from your reference table, with the
                               intended and PAM sites hidden (N) so that neither allele is favoured.
  mapping/                     Alignments of the reads to the oligos, and mapping statistics.
  preflight.txt                What the check of your inputs found before the run.
  run_info.txt                 Versions, date and every setting used for this run.
  config_used.yaml             The settings as written by run_pipeline.sh.
  logs/                        Log files.

Words used
  oligo        one library member: a barcode, a reporter (the sensor sequence) and a pegRNA extension.
  barcode      the 12-base tag that identifies an oligo in the reads.
  MUT / WT     a read carrying all of the intended edit / none of it.
  plasmid      a sample of the library made before any editing; used as a background control.
