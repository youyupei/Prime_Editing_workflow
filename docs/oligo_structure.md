# Oligo and read structure

## Synthesised oligo (`FINAL_OLIGO`)

```
FWDprimer + spacer + Splitter + extension + polyT + barcode(12) + reporter(70) + BsmBI + revprimer(20)
```

| element    | sequence / length                       | notes |
|------------|-----------------------------------------|-------|
| FWDprimer  | `AGCGTACACGTCTCACACC` (19)              | |
| spacer     | 20 nt                                   | pegRNA spacer |
| Splitter   | `GTTTGGCAGCAGGTGGCATGCCACCTGCCCACGTGC` (36) | AarI-flanked cloning stuffer; replaced by the sgRNA scaffold during cloning |
| extension  | variable (16–54 nt)                     | PBS + RTT, written in the **reporter's sense**: it is the sequence the pegRNA writes over `reporter[extension_loc_in_rep]`. Lowercase bases mark the edit. |
| polyT      | usually `TTTTTTT` (7)                   | 6 when the barcode starts with T (the barcode absorbs one) |
| barcode    | 12 nt (`BARCODE_USED`)                  | unique within a library (the closest pair in Kinase library g differ at 2 positions) |
| reporter   | 70 nt (`wt_reporter`)                   | the target site |
| BsmBI      | `GAATCGAGACG` (11)                      | replaced by vector in the integrated construct |
| revprimer  | 20 nt                                   | |

`make_oligo_reference.py` locates each element per oligo and writes the coordinates to
`<library>.oligos.tsv` and `<library>.features.bed`. The extension's length is taken from
`extension_loc_in_rep`, not by stripping T's off the polyT, because an extension can itself end in T.

## Sites in the reporter

Positions where the alleles differ are classified from `wt_reporter`, `mut_reporter` and the extension:

- **intended**: `wt_reporter != mut_reporter`. The expected edited base is `mut_reporter`'s,
  unless the extension writes a third base there. `FINAL_OLIGO` is what was synthesised, so in
  that case the extension's base is used and the site is flagged `rtt_corrected`.
- **masked**: `wt == mut`, but the extension writes a different base. These are typically
  silent PAM-disrupting edits. They are not part of the readout and are never called as
  unintended edits.

Both kinds of site are written as `N` in the mapping reference.

## Sequencing read (R1)

R1 (150 nt) reads the integrated construct on the reverse strand. In oligo (forward) orientation it covers:

```
[real scaffold 3' end, 0–10] extension  polyT  barcode  reporter  [vector GAATTCCTAACTCGAACGCTAGA] [stagger 0–8]
                             └──────── present and contiguous in FINAL_OLIGO ────────┘
```

- Every read starts with a 0–8 nt stagger whose sequence varies from read to read. No
  reference can contain it, so it is always soft-clipped.
- The vector after the reporter differs from the oligo's BsmBI and reverse-primer tail. The
  aligner clips it at, or a few bases after, the reporter's end. `demux_bam.py` fills up to
  `--max_rep_clip_rescue` reporter bases from the clipped sequence when a mismatch near the end
  pulls the clip into the reporter.
- About 40% of reads run up to 10 nt into the real sgRNA scaffold. This is absent from
  `FINAL_OLIGO`, which carries the stuffer instead, so it is also clipped.

Mapping therefore has to be local (soft-clipping). End-to-end alignment would need the reads
trimmed at both ends first.

R2 is not used: it spans the stuffer/scaffold junction, which does not exist in `FINAL_OLIGO`.
