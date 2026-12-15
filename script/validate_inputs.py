#!/usr/bin/env python3
"""Check a sample sheet and its reference tables before a run, and say in plain language what
is wrong and how to fix it. Standard library only, so it also runs before any environment exists.

usage:
    validate_inputs.py --sample-sheet sheet.tsv [--samples a,b] [--out results/] [--reads 20000]
                       [--structure-only] [--report-file preflight.txt]

Checks: the sheet's separator, columns, names and optional columns; that FASTQ and reference
files exist and are readable; that every reference table has the six required columns, unique
barcodes and locatable barcodes / reporters; and, on the first reads of each FASTQ, that the
reads contain the barcodes of the sample's reference table (a wrong pairing shows up here, not
hours later as a huge `barcode_fail` share). Exit status 1 if there is any error.
"""
import argparse
import csv
import gzip
import os
import shutil
import sys

SHEET_REQUIRED = ["sample", "fastq", "reference"]
SHEET_OPTIONAL = ["sample_type", "group"]
REFERENCE_REQUIRED = ["sequence_name", "wt_reporter", "mut_reporter", "extension_loc_in_rep",
                      "BARCODE_USED", "FINAL_OLIGO"]
COMPLEMENT = str.maketrans("ACGT", "TGCA")
MIN_BARCODE_HIT_ERROR = 0.05   # below this share of reads with a library barcode: error
MIN_BARCODE_HIT_WARN = 0.50    # below this: warning
GB_PER_SAMPLE = 1.0            # rough output size per sample (mapping + tagged BAM + tables)


class Findings:
    """Collects errors and warnings; each has a location, a message and a way to fix it."""

    def __init__(self):
        self.errors, self.warnings, self.notes = [], [], []

    def error(self, where, msg, fix=""):
        self.errors.append((where, msg, fix))

    def warn(self, where, msg, fix=""):
        self.warnings.append((where, msg, fix))

    def note(self, msg):
        self.notes.append(msg)

    def text(self):
        out = []
        for label, items in (("ERROR", self.errors), ("WARNING", self.warnings)):
            for where, msg, fix in items:
                out.append(f"{label}  {where}: {msg}")
                if fix:
                    out.append(f"        HOW TO FIX: {fix}")
        out += [f"INFO     {n}" for n in self.notes]
        out.append(f"Result: {len(self.errors)} error(s), {len(self.warnings)} warning(s). "
                   + ("Fix the errors above, then run again." if self.errors else "Inputs look usable."))
        return "\n".join(out)


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def read_table(path, findings, where):
    """Read a tab-separated table with a header into (header, rows[dict, line_number]).
    Returns (None, []) after recording an error when the file cannot be used."""
    if not os.path.isfile(path):
        findings.error(where, f"file not found: {path}", "check the path (full paths are safest), e.g. `ls -l <path>`")
        return None, []
    try:
        with open(path, newline="", encoding="utf-8-sig") as fh:
            lines = [ln.rstrip("\r\n") for ln in fh]
    except (OSError, UnicodeDecodeError) as e:
        findings.error(where, f"cannot read {path}: {e}", "save the file as plain text (UTF-8)")
        return None, []
    lines = [(i + 1, ln) for i, ln in enumerate(lines) if ln.strip()]
    if not lines:
        findings.error(where, f"{path} is empty")
        return None, []
    header = [h.strip() for h in lines[0][1].split("\t")]
    if len(header) == 1:
        sep = "commas" if "," in header[0] else "spaces" if " " in header[0].strip() else None
        if sep:
            findings.error(where, f"the header line is separated by {sep}, not by tabs",
                           "save the file as tab-separated text (TSV). In Excel: Save As > 'Text (Tab delimited)'")
        else:
            findings.error(where, "the header line has only one column; the file must be tab-separated")
        return None, []
    rows = []
    for number, line in lines[1:]:
        fields = [f.strip() for f in line.split("\t")]
        if len(fields) > len(header) and any(fields[len(header):]):
            findings.warn(where, f"line {number} has more fields than the header; the extras are ignored")
        fields += [""] * (len(header) - len(fields))
        rows.append(dict(zip(header, fields), _line=number))
    return header, rows


def check_sheet(path, findings, selected=None):
    """Structure of the sample sheet. Returns the rows (dicts) that belong to the run."""
    where = "sample sheet"
    header, rows = read_table(path, findings, where)
    if header is None:
        return []
    missing = [c for c in SHEET_REQUIRED if c not in header]
    if missing:
        findings.error(where, f"missing required column(s): {', '.join(missing)} (found: {', '.join(header)})",
                       "the first line must contain the column names sample, fastq, reference separated by tabs; "
                       "see config/example_sample_sheet.tsv")
        return []
    unknown = [c for c in header if c and c not in SHEET_REQUIRED + SHEET_OPTIONAL]
    if unknown:
        findings.warn(where, f"column(s) not used by the pipeline: {', '.join(unknown)}")
    seen = {}
    for r in rows:
        line = r["_line"]
        for col in SHEET_REQUIRED:
            if not r[col]:
                findings.error(f"{where}, line {line}", f"empty `{col}`", "fill in every row for sample, fastq and reference")
        name = r["sample"]
        if name and any(ch.isspace() or ch in "/\\" for ch in name):
            findings.error(f"{where}, line {line}", f"sample name '{name}' contains a space or slash",
                           "use letters, digits, '_' or '-' only")
        if name in seen:
            findings.error(f"{where}, line {line}", f"duplicate sample name '{name}' (also on line {seen[name]})",
                           "every sample needs its own unique name")
        elif name:
            seen[name] = line
        st = r.get("sample_type", "")
        if st and st != "plasmid":
            findings.warn(f"{where}, line {line}", f"sample_type '{st}' is not 'plasmid', so this sample is treated as a normal sample",
                          "write exactly `plasmid` (lower case) for a library sample that was never edited, otherwise leave empty")
    if selected:
        absent = [s for s in selected if s not in seen]
        if absent:
            findings.error(where, f"samples chosen in the config are not in the sheet: {', '.join(absent)}",
                           "check the spelling of the `samples:` list in your config")
        rows = [r for r in rows if r["sample"] in selected]
    if not rows:
        findings.error(where, "no samples to run")
    return rows


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "rt")


def check_fastq(path, findings, where):
    """File exists, is readable and looks like FASTQ. Returns True if usable."""
    if not os.path.isfile(path):
        findings.error(where, f"FASTQ file not found: {path}",
                       "check the path in the `fastq` column, e.g. `ls -l <path>`")
        return False
    try:
        with open_text(path) as fh:
            first = fh.readline()
    except (OSError, EOFError, UnicodeDecodeError) as e:
        findings.error(where, f"cannot read {path}: {e}", "the file may be corrupt or not gzip; download or copy it again")
        return False
    if not first.startswith("@"):
        findings.error(where, f"{path} does not look like FASTQ (the first line should start with '@')",
                       "use the R1 FASTQ file (.fastq or .fastq.gz)")
        return False
    return True


def check_reference(path, findings, where):
    """Reference table. Returns (barcodes of usable oligos, number of rows)."""
    header, rows = read_table(path, findings, where)
    if header is None:
        return set(), 0
    missing = [c for c in REFERENCE_REQUIRED if c not in header]
    if missing:
        findings.error(where, f"{path} is missing required column(s): {', '.join(missing)} (found: {', '.join(header)})",
                       "the reference table needs: " + ", ".join(REFERENCE_REQUIRED))
        return set(), 0
    count, bad, usable = {}, [], set()
    for r in rows:
        count[r["BARCODE_USED"]] = count.get(r["BARCODE_USED"], 0) + 1
    dups = sorted(b for b, n in count.items() if n > 1)
    if dups:
        findings.error(where, f"{len(dups)} barcode(s) occur in more than one row of {os.path.basename(path)}, e.g. {dups[0]}",
                       "BARCODE_USED must be unique: it names each oligo")
    for r in rows:
        problem = None
        oligo, bc, wt, mut = (r["FINAL_OLIGO"].upper(), r["BARCODE_USED"].upper(),
                              r["wt_reporter"].upper(), r["mut_reporter"].upper())
        if not bc or not oligo:
            problem = "empty BARCODE_USED or FINAL_OLIGO"
        elif set(oligo) - set("ACGT"):
            problem = "FINAL_OLIGO contains characters other than A, C, G, T"
        elif oligo.count(bc) != 1:
            problem = f"barcode occurs {oligo.count(bc)} times in FINAL_OLIGO (must be exactly once)"
        elif oligo[oligo.find(bc) + len(bc):][:len(wt)] != wt:
            problem = "wt_reporter does not follow the barcode in FINAL_OLIGO"
        elif len(wt) != len(mut):
            problem = "wt_reporter and mut_reporter have different lengths"
        else:
            try:
                lo, hi = (int(x) for x in r["extension_loc_in_rep"].split("-"))
                if not 0 <= lo < hi <= len(wt):
                    problem = "extension_loc_in_rep lies outside the reporter"
            except ValueError:
                problem = "extension_loc_in_rep must look like 12-49"
        if problem:
            bad.append((r["_line"], r["BARCODE_USED"], problem))
        else:
            usable.add(r["BARCODE_USED"])
    if rows and len(bad) == len(rows):
        findings.error(where, f"none of the {len(rows)} oligos in {os.path.basename(path)} can be used; first problem, line {bad[0][0]}: {bad[0][2]}",
                       "check that the columns hold what their names say (see the quickstart, 'The reference table')")
    elif bad:
        findings.warn(where, f"{len(bad)} of {len(rows)} oligos in {os.path.basename(path)} will be skipped; "
                      f"first: line {bad[0][0]} ({bad[0][1]}): {bad[0][2]}",
                      "their reads will not be counted; fix the rows if they should be")
    if not rows:
        findings.error(where, f"{path} has a header but no oligos")
    return usable, len(rows)


def barcode_hit_rate(fastq, barcodes, n_reads):
    """Share of the first n_reads reads that contain a library barcode (either strand, exact)."""
    lengths = {len(b) for b in barcodes}
    forward = {b.upper() for b in barcodes}
    both = forward | {revcomp(b) for b in forward}
    hits = total = 0
    with open_text(fastq) as fh:
        while total < n_reads:
            if not fh.readline():
                break
            seq = fh.readline().strip().upper()
            fh.readline()
            fh.readline()
            total += 1
            if any(seq[i:i + k] in both for k in lengths for i in range(len(seq) - k + 1)):
                hits += 1
    return hits, total


def free_gb(path):
    while path and not os.path.exists(path):
        path = os.path.dirname(path)
    return shutil.disk_usage(path or ".").free / 1e9


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sample-sheet", required=True)
    ap.add_argument("--samples", help="comma-separated subset of the sheet to run (default: all)")
    ap.add_argument("--out", help="output folder (checked for free disk space)")
    ap.add_argument("--reads", type=int, default=20000, help="reads per sample for the barcode check; 0 skips it")
    ap.add_argument("--structure-only", action="store_true", help="only check the sheet's structure (no files)")
    ap.add_argument("--report-file", help="also write the findings to this file")
    args = ap.parse_args()

    f = Findings()
    selected = [s for s in (args.samples or "").split(",") if s]
    rows = check_sheet(args.sample_sheet, f, selected or None)
    if rows and not args.structure_only:
        references = {}
        for r in rows:
            ok = check_fastq(r["fastq"], f, f"sample '{r['sample']}' (sheet line {r['_line']})")
            r["_fastq_ok"] = ok
            if r["reference"] not in references:
                references[r["reference"]] = check_reference(r["reference"], f, f"reference table {os.path.basename(r['reference'])}")
            if r["reference"] and not os.path.isabs(r["reference"]) or r["fastq"] and not os.path.isabs(r["fastq"]):
                f.warn(f"sample '{r['sample']}'", "relative path in the sheet; it is read relative to the folder you run from",
                       "use full paths (starting with /) to be safe")
        if args.reads > 0:
            for r in rows:
                barcodes, _ = references.get(r["reference"], (set(), 0))
                if not r.get("_fastq_ok") or not barcodes:
                    continue
                where = f"sample '{r['sample']}' (sheet line {r['_line']})"
                try:
                    hits, total = barcode_hit_rate(r["fastq"], barcodes, args.reads)
                except (OSError, EOFError) as e:
                    f.error(where, f"cannot read reads from {r['fastq']}: {e}", "the file may be truncated; copy it again")
                    continue
                share = hits / total if total else 0
                f.note(f"{where}: {hits} of the first {total} reads contain a barcode of {os.path.basename(r['reference'])} ({share:.0%})")
                if total == 0:
                    f.error(where, "the FASTQ file has no reads")
                elif share < MIN_BARCODE_HIT_ERROR:
                    f.error(where, f"only {share:.1%} of the first {total} reads contain a barcode of {os.path.basename(r['reference'])}",
                            "this sample is probably paired with the wrong reference table, or the FASTQ is not R1 "
                            "of this library; fix the `reference` or `fastq` column")
                elif share < MIN_BARCODE_HIT_WARN:
                    f.warn(where, f"only {share:.0%} of the first {total} reads contain a barcode of {os.path.basename(r['reference'])}",
                           "check the pairing of sample and reference table; some loss is normal, this much is not")
        if args.out:
            need = GB_PER_SAMPLE * len(rows)
            have = free_gb(os.path.abspath(args.out))
            f.note(f"output space: about {need:.0f} GB needed for {len(rows)} sample(s), {have:.0f} GB free where {args.out} will be written")
            if have < need:
                f.warn("output folder", f"only {have:.0f} GB free, about {need:.0f} GB are needed",
                       "choose another output folder or free some space")
    text = f.text()
    print(text)
    if args.report_file:
        os.makedirs(os.path.dirname(os.path.abspath(args.report_file)), exist_ok=True)
        with open(args.report_file, "w") as fh:
            fh.write(text + "\n")
    sys.exit(1 if f.errors else 0)


def sheet_rows_or_error(path, selected=None):
    """For the Snakefile: structural check only. Returns (rows, text of the errors or '')."""
    f = Findings()
    rows = check_sheet(path, f, selected)
    return rows, ("\n".join(f"{w}: {m}" + (f"\n    HOW TO FIX: {x}" if x else "") for w, m, x in f.errors) if f.errors else "")


if __name__ == "__main__":
    main()
