#!/usr/bin/env python3
"""Check the results of a run on the simulated test data (see make_test_data.py).
usage: check_test_results.py <output folder> <test data folder>
Prints PASS / FAIL per check; exit status 1 if any check fails. Standard library only."""
import csv
import os
import sys
from statistics import median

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
check("results_summary.tsv has the 3 test samples", set(summary) == {"test_plasmid", "test_treated_1", "test_treated_2"}, sorted(summary))
for s, row in summary.items():
    check(f"{s}: most reads used", float(row["used_pct"]) >= 85, row["used_pct"])
    check(f"{s}: most oligos covered", float(row["covered_pct"]) >= 90, row["covered_pct"])
check("plasmid: no edits (median edit efficiency <= 0.02)", float(summary["test_plasmid"]["median_edit_efficiency"]) <= 0.02,
      summary["test_plasmid"]["median_edit_efficiency"])
for s in ("test_treated_1", "test_treated_2"):
    check(f"{s}: median edit efficiency between 0.2 and 0.5", 0.2 <= float(summary[s]["median_edit_efficiency"]) <= 0.5,
          summary[s]["median_edit_efficiency"])
    sites = called(s)
    found = len(truth & sites)
    check(f"{s}: planted unintended sites found (>= 90% of {len(truth)})", found >= 0.9 * len(truth), f"{found}/{len(truth)}")
    check(f"{s}: few other sites called (<= 2)", len(sites - truth) <= 2, sorted(sites - truth)[:5])
check("plasmid: no unintended sites called", len(called("test_plasmid")) == 0, sorted(called("test_plasmid"))[:5])
flags = table(os.path.join(out, "qc_flags.tsv"))
# the simulated samples are tiny (about 10,000 reads), so LOW_READS is expected
check("no warnings in qc_flags.tsv (other than LOW_READS)",
      not [f for f in flags if f["severity"] == "warning" and f["flag"] != "LOW_READS"], flags)
check("LOW_READS is raised for the tiny test samples", sum(f["flag"] == "LOW_READS" for f in flags) == 3, flags)
for name in ("run_info.txt", "README_results.txt", "preflight.txt"):
    check(f"{name} exists", os.path.getsize(os.path.join(out, name)) > 0)
report = os.path.join(out, "reports", "demux_bam_report.html")
if os.path.exists(report):
    check("HTML report written", os.path.getsize(report) > 100_000, os.path.getsize(report))
else:
    print("INFO: no report found (run with the report to check it)")
n_fail = results.count(False)
print(f"\n{len(results) - n_fail}/{len(results)} checks passed")
sys.exit(1 if n_fail else 0)
