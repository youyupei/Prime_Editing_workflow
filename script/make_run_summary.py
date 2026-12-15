#!/usr/bin/env python3
"""One row per sample (results_summary.tsv) and plain-language warnings (qc_flags.tsv) from the
outputs of a run. Standard library only.

usage: make_run_summary.py --sample-sheet S --samples a,b --demux-dir D --mapping-dir M
                           --min-assigned-reads 20 --summary out.tsv --flags flags.tsv
"""
import argparse
import csv
import os
import re
from statistics import median

# QC flag thresholds (reads are counted in the units of the tables they come from)
MIN_INPUT_READS = 100_000
MIN_ALIGNED_FRACTION = 0.5
MAX_BARCODE_FAIL_FRACTION = 0.25
MIN_USED_FRACTION = 0.5
MIN_COVERED_FRACTION = 0.5

SUMMARY_COLUMNS = ["sample", "input_reads", "aligned_pct", "used_reads", "used_pct", "barcode_fail_pct",
                   "oligos", "covered_oligos", "covered_pct", "median_edit_efficiency", "oligos_with_unintended_call",
                   "unintended_sites"]


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_stats(path):
    stats = {}
    with open(path) as fh:
        for line in fh:
            key, _, value = line.rstrip("\n").partition("\t")
            if key:
                stats[key] = int(value)
    return stats


def bowtie2_log(path):
    text = open(path).read()
    total = re.search(r"(\d+) reads; of these", text)
    zero = re.search(r"(\d+) \([\d.]+%\) aligned 0 times", text)
    total = int(total.group(1)) if total else 0
    zero = int(zero.group(1)) if zero else 0
    return total, (1 - zero / total) if total else 0.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample-sheet", required=True)
    ap.add_argument("--samples", required=True, help="comma-separated")
    ap.add_argument("--demux-dir", required=True)
    ap.add_argument("--mapping-dir", required=True)
    ap.add_argument("--min-assigned-reads", type=int, default=20)
    ap.add_argument("--summary", required=True)
    ap.add_argument("--flags", required=True)
    args = ap.parse_args()

    samples = [s for s in args.samples.split(",") if s]
    sheet = {r["sample"].strip(): r for r in read_tsv(args.sample_sheet)}
    summary, flags = [], []
    for s in samples:
        stats = read_stats(os.path.join(args.demux_dir, f"{s}.read_stats.tsv"))
        intended = read_tsv(os.path.join(args.demux_dir, f"{s}.intended.tsv"))
        sites = read_tsv(os.path.join(args.demux_dir, f"{s}.unintended_edits.tsv"))
        input_reads, aligned = bowtie2_log(os.path.join(args.mapping_dir, f"{s}.bowtie2.log"))
        records = sum(stats.get(k, 0) for k in ["unmapped", "oligo_skipped", "secondary_or_supplementary", "low_mapq",
                                                "barcode_fail", "reporter_incomplete", "used"])
        used = stats.get("used", 0)
        covered_rows = [r for r in intended if int(r["MUT"]) + int(r["WT"]) >= args.min_assigned_reads]
        freqs = [int(r["MUT"]) / (int(r["MUT"]) + int(r["WT"])) for r in covered_rows]
        barcode_fail = stats.get("barcode_fail", 0) / records if records else 0.0
        used_fraction = used / records if records else 0.0
        covered_fraction = len(covered_rows) / len(intended) if intended else 0.0
        summary.append({
            "sample": s, "input_reads": input_reads, "aligned_pct": f"{100 * aligned:.1f}", "used_reads": used,
            "used_pct": f"{100 * used_fraction:.1f}", "barcode_fail_pct": f"{100 * barcode_fail:.1f}",
            "oligos": len(intended), "covered_oligos": len(covered_rows), "covered_pct": f"{100 * covered_fraction:.1f}",
            "median_edit_efficiency": f"{median(freqs):.3f}" if freqs else "NA",
            "oligos_with_unintended_call": len({r["barcode"] for r in sites}), "unintended_sites": len(sites),
        })

        def flag(code, message, action):
            flags.append({"sample": s, "severity": "warning", "flag": code, "message": message, "suggested_action": action})

        if input_reads < MIN_INPUT_READS:
            flag("LOW_READS", f"only {input_reads:,} reads in the FASTQ file",
                 "results will be noisy; check the sequencing run or the file")
        if input_reads and aligned < MIN_ALIGNED_FRACTION:
            flag("LOW_ALIGNMENT", f"only {100 * aligned:.0f}% of the reads align to any oligo",
                 "wrong reference table or wrong FASTQ for this sample?")
        if barcode_fail > MAX_BARCODE_FAIL_FRACTION:
            flag("BARCODE_FAIL", f"{100 * barcode_fail:.0f}% of the reads fail the barcode check",
                 "the sample is probably paired with the wrong reference table, or the barcodes are trimmed or mutated")
        if records and used_fraction < MIN_USED_FRACTION:
            flag("LOW_USED_READS", f"only {100 * used_fraction:.0f}% of the reads could be used",
                 "see the 'Read outcomes' figure for where the reads were lost")
        if intended and covered_fraction < MIN_COVERED_FRACTION:
            flag("LOW_COVERAGE", f"only {100 * covered_fraction:.0f}% of the oligos have at least "
                 f"{args.min_assigned_reads} MUT + WT reads", "sequence deeper, or the library lost oligos (dropout)")
    if not any((sheet.get(s) or {}).get("sample_type", "").strip() == "plasmid" for s in samples):
        flags.append({"sample": "ALL", "severity": "info", "flag": "NO_PLASMID",
                      "message": "no plasmid sample in this run",
                      "suggested_action": "unintended-edit comparisons with a plasmid are left out; add a sample with "
                                          "sample_type = plasmid to get them"})

    with open(args.summary, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=SUMMARY_COLUMNS, delimiter="\t")
        w.writeheader()
        w.writerows(summary)
    with open(args.flags, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["sample", "severity", "flag", "message", "suggested_action"], delimiter="\t")
        w.writeheader()
        w.writerows(flags)
    print(f"{len(summary)} sample(s), {sum(f['severity'] == 'warning' for f in flags)} warning(s)")


if __name__ == "__main__":
    main()
