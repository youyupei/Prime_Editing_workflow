#!/usr/bin/env python3
"""Tests of script/validate_inputs.py on good and deliberately broken inputs.
usage: python3 tests/test_validate_inputs.py [work folder]   (default: a temporary folder)
Standard library only. Prints PASS / FAIL per check; exit status 1 if any fails."""
import gzip
import os
import random
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import make_test_data as mtd  # noqa: E402

VALIDATE = os.path.join(os.path.dirname(HERE), "script", "validate_inputs.py")
results = []


def check(name, ok, detail=""):
    results.append(ok)
    print(f"{'PASS' if ok else 'FAIL'}: {name}" + ("" if ok else f"   [{detail}]"))


def run(sheet, *extra):
    r = subprocess.run([sys.executable, VALIDATE, "--sample-sheet", sheet, *extra], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def write(path, text):
    with open(path, "w", newline="") as fh:
        fh.write(text)


def main():
    work = sys.argv[1] if len(sys.argv) > 1 else tempfile.mkdtemp()
    work = os.path.join(os.path.abspath(work), "validate_test")
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work)
    rng = random.Random(3)
    rows, designs = mtd.build_library(rng, 10)
    cols = ["sequence_name", "wt_reporter", "mut_reporter", "extension_loc_in_rep", "BARCODE_USED", "FINAL_OLIGO"]

    def table(path, mutate=None, header=cols):
        lines = ["\t".join(header)]
        for r in rows:
            r = dict(r)
            if mutate:
                mutate(r)
            lines.append("\t".join(r[c] for c in header))
        write(path, "\n".join(lines) + "\n")

    ref = os.path.join(work, "ref.txt")
    table(ref)
    fq = os.path.join(work, "a_R1.fastq.gz")
    mtd.write_fastq(fq, rng, rows, designs, treated=False, depth=(20, 30))
    other_rows, other_designs = mtd.build_library(random.Random(99), 10)
    fq_wrong = os.path.join(work, "wrong_R1.fastq.gz")
    mtd.write_fastq(fq_wrong, rng, other_rows, other_designs, treated=False, depth=(20, 30))

    def sheet(name, lines, eol="\n"):
        path = os.path.join(work, name)
        write(path, eol.join(lines) + eol)
        return path

    head = "sample\tfastq\treference\tsample_type\tgroup"
    good_row = f"s1\t{fq}\t{ref}\tplasmid\tg"

    code, out = run(sheet("good.tsv", [head, good_row, f"s2\t{fq}\t{ref}\t\tg"]), "--out", work)
    check("good inputs: exit 0, no errors", code == 0 and "0 error(s)" in out, out[-300:])
    check("good inputs: the barcode check reports a hit rate", "contain a barcode" in out, out[-300:])

    code, out = run(sheet("crlf.tsv", [head, good_row], eol="\r\n"))
    check("Windows line endings are accepted", code == 0, out[-300:])

    code, out = run(sheet("spaces.tsv", [head.replace("\t", " "), good_row.replace("\t", " ")]))
    check("spaces instead of tabs: error that names tabs", code == 1 and "tab" in out.lower(), out[-300:])

    code, out = run(sheet("commas.tsv", [head.replace("\t", ","), good_row.replace("\t", ",")]))
    check("commas instead of tabs: error that names commas", code == 1 and "commas" in out, out[-300:])

    code, out = run(sheet("nofastq.tsv", ["sample\treference", f"s1\t{ref}"]))
    check("missing required column: error that names it", code == 1 and "fastq" in out, out[-300:])

    code, out = run(sheet("dup.tsv", [head, good_row, good_row]))
    check("duplicate sample name: error", code == 1 and "duplicate sample name" in out, out[-300:])

    code, out = run(sheet("space_name.tsv", [head, f"my sample\t{fq}\t{ref}\t\tg"]))
    check("sample name with a space: error", code == 1 and "space" in out, out[-300:])

    code, out = run(sheet("nofile.tsv", [head, f"s1\t{work}/missing.fastq.gz\t{ref}\t\tg"]))
    check("missing FASTQ: error that says not found", code == 1 and "not found" in out, out[-300:])

    code, out = run(sheet("noref.tsv", [head, f"s1\t{fq}\t{work}/missing_ref.txt\t\tg"]))
    check("missing reference table: error", code == 1 and "not found" in out, out[-300:])

    code, out = run(sheet("badtype.tsv", [head, f"s1\t{fq}\t{ref}\tPlasmid\tg"]))
    check("sample_type 'Plasmid' (capital): warning, not error", code == 0 and "WARNING" in out and "plasmid" in out, out[-300:])

    code, out = run(sheet("subset.tsv", [head, good_row]), "--samples", "s1,nope")
    check("unknown sample in the subset: error", code == 1 and "nope" in out, out[-300:])

    garbage = os.path.join(work, "garbage_R1.fastq")
    write(garbage, ">not fastq\nACGT\n")
    code, out = run(sheet("notfastq.tsv", [head, f"s1\t{garbage}\t{ref}\t\tg"]))
    check("a FASTA/other file given as FASTQ: error", code == 1 and "FASTQ" in out, out[-300:])

    trunc = os.path.join(work, "trunc_R1.fastq.gz")
    with open(fq, "rb") as fh:
        data = fh.read()
    with open(trunc, "wb") as fh:
        fh.write(data[:len(data) // 2])
    code, out = run(sheet("trunc.tsv", [head, f"s1\t{trunc}\t{ref}\t\tg"]))
    check("truncated gzip FASTQ: error, not a traceback", code == 1 and "Traceback" not in out and "ERROR" in out, out[-300:])

    code, out = run(sheet("wrongref.tsv", [head, f"s1\t{fq_wrong}\t{ref}\t\tg"]))
    check("FASTQ from another library: error about the barcode check", code == 1 and "barcode" in out and "wrong reference" in out, out[-300:])
    code, out = run(sheet("wrongref_skip.tsv", [head, f"s1\t{fq_wrong}\t{ref}\t\tg"]), "--reads", "0")
    check("--reads 0 skips the barcode check", code == 0, out[-300:])

    dup_ref = os.path.join(work, "dup_ref.txt")
    table(dup_ref, mutate=lambda r: r.update(BARCODE_USED=rows[0]["BARCODE_USED"]))
    code, out = run(sheet("dupbc.tsv", [head, f"s1\t{fq}\t{dup_ref}\t\tg"]))
    check("duplicate barcodes in the reference: error", code == 1 and "more than one row" in out, out[-300:])

    short_ref = os.path.join(work, "short_ref.txt")
    table(short_ref, header=cols[:5])
    code, out = run(sheet("shortref.tsv", [head, f"s1\t{fq}\t{short_ref}\t\tg"]))
    check("reference without FINAL_OLIGO: error that names the column", code == 1 and "FINAL_OLIGO" in out, out[-300:])

    one_bad = os.path.join(work, "one_bad_ref.txt")
    state = {"n": 0}

    def break_first(r):
        state["n"] += 1
        if state["n"] == 1:
            r["wt_reporter"] = r["wt_reporter"][::-1]
    table(one_bad, mutate=break_first)
    code, out = run(sheet("onebad.tsv", [head, f"s1\t{fq}\t{one_bad}\t\tg"]))
    check("one unusable oligo: warning that it is skipped, run allowed", code == 0 and "will be skipped" in out, out[-300:])

    all_bad = os.path.join(work, "all_bad_ref.txt")
    table(all_bad, mutate=lambda r: r.update(extension_loc_in_rep="x"))
    code, out = run(sheet("allbad.tsv", [head, f"s1\t{fq}\t{all_bad}\t\tg"]))
    check("no usable oligo: error", code == 1 and "none of the" in out, out[-300:])

    code, out = run(sheet("structure.tsv", [head, f"s1\t{work}/missing.fastq.gz\t{ref}\t\tg"]), "--structure-only")
    check("--structure-only does not look at files", code == 0, out[-300:])

    report = os.path.join(work, "report.txt")
    run(sheet("good2.tsv", [head, good_row]), "--report-file", report)
    check("--report-file writes the findings", os.path.exists(report) and "Result:" in open(report).read())

    n_fail = results.count(False)
    print(f"\n{len(results) - n_fail}/{len(results)} checks passed")
    sys.exit(1 if n_fail else 0)


if __name__ == "__main__":
    main()
