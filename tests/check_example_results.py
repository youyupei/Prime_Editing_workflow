#!/usr/bin/env python3
"""Check the results of a run on the mock example in example/.
usage: check_example_results.py <output folder> <example folder>
Prints PASS / FAIL per check; exit status 1 if any check fails. Standard library only."""
import csv
import os
import sys

out, data = sys.argv[1], sys.argv[2]
results = []


def check(name, ok, detail=""):
    results.append(ok)
    print(f"{'PASS' if ok else 'FAIL'}: {name}" + ("" if ok else f"   [{detail}]"))


def table(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def called(sample):
    return {(r["barcode"], int(r["pos"])) for r in table(os.path.join(out, "demux_bam", f"{sample}.unintended_edits.tsv"))}


truth = {(r["barcode"], int(r["pos"])) for r in table(os.path.join(data, "truth.tsv"))}
summary = {r["sample"]: r for r in table(os.path.join(out, "results_summary.tsv"))}
check("results_summary.tsv has the 2 example samples", set(summary) == {"example_plasmid", "example_treated"}, sorted(summary))
for s, row in summary.items():
    check(f"{s}: 10 oligos, all covered", row["oligos"] == "10" and row["covered_oligos"] == "10", (row["oligos"], row["covered_oligos"]))
    check(f"{s}: most reads used (>= 95%)", float(row["used_pct"]) >= 95, row["used_pct"])
check("plasmid: no edits (median edit efficiency <= 0.02)", float(summary["example_plasmid"]["median_edit_efficiency"]) <= 0.02,
      summary["example_plasmid"]["median_edit_efficiency"])
check("treated: median edit efficiency between 0.25 and 0.5", 0.25 <= float(summary["example_treated"]["median_edit_efficiency"]) <= 0.5,
      summary["example_treated"]["median_edit_efficiency"])
check(f"treated: all {len(truth)} planted unintended edits found, and no others", called("example_treated") == truth,
      sorted(called("example_treated") ^ truth))
check("plasmid: no unintended edits called", not called("example_plasmid"), sorted(called("example_plasmid")))
flags = table(os.path.join(out, "qc_flags.tsv"))
check("no warnings in qc_flags.tsv other than LOW_READS (expected: the example is tiny)",
      not [f for f in flags if f["severity"] == "warning" and f["flag"] != "LOW_READS"], flags)
report = os.path.join(out, "reports", "demux_bam_report.html")
if os.path.exists(report):
    check("HTML report written", os.path.getsize(report) > 100_000, os.path.getsize(report))
else:
    print("INFO: no report found (run with the report to check it)")
n_fail = results.count(False)
print(f"\n{len(results) - n_fail}/{len(results)} checks passed")
sys.exit(1 if n_fail else 0)
