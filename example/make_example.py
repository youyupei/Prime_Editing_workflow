#!/usr/bin/env python3
"""Regenerate the MOCK (simulated) example data in this folder. You do not need to run this:
the files it writes are already committed. It is here so the data can be rebuilt or changed.

usage: python3 example/make_example.py [--seed 7] [--out example]

Writes: example_reference.txt (10 oligos = 5 designs x 2 barcodes), example_plasmid_R1.fastq.gz and
example_treated_R1.fastq.gz (100-200 reads per barcode), example_sample_sheet.tsv and truth.tsv
(the unintended edits that were planted). Uses the simulator in tests/make_test_data.py.
Standard library only.
"""
import argparse
import gzip
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tests"))
import make_test_data as sim  # noqa: E402

N_OLIGOS = 10
DEPTH = (100, 200)
# column order as in docs/quickstart.md
COLUMNS = ["sequence_name", "BARCODE_USED", "FINAL_OLIGO", "wt_reporter", "mut_reporter", "extension_loc_in_rep"]


def write_fastq(path, rng, rows, designs, treated):
    n = 0
    with open(path, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as gz:
        for row in rows:
            design = designs[row["_design"]]
            for _ in range(rng.randint(*DEPTH)):
                edited = treated and rng.random() < design["efficiency"]
                unintended = treated and rng.random() < sim.UNINTENDED_SHARE
                seq, qual = sim.make_read(rng, row, design, edited, unintended)
                n += 1
                gz.write(f"@read{n}\n{seq}\n+\n{qual}\n".encode())
    return n


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--out", default=HERE)
    args = ap.parse_args()
    out = os.path.abspath(args.out)
    os.makedirs(out, exist_ok=True)
    rng = random.Random(args.seed)
    rows, designs = sim.build_library(rng, N_OLIGOS)

    with open(os.path.join(out, "example_reference.txt"), "w") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for r in rows:
            fh.write("\t".join(r[c] for c in COLUMNS) + "\n")

    # paths are relative to the repository folder: run the pipeline from there
    samples = [("example_plasmid", False, "plasmid"), ("example_treated", True, "")]
    with open(os.path.join(out, "example_sample_sheet.tsv"), "w") as fh:
        fh.write("sample\tfastq\treference\tsample_type\tgroup\n")
        for name, treated, kind in samples:
            n = write_fastq(os.path.join(out, f"{name}_R1.fastq.gz"), rng, rows, designs, treated)
            fh.write(f"{name}\texample/{name}_R1.fastq.gz\texample/example_reference.txt\t{kind}\tmock\n")
            print(f"{name}: {n} reads")

    with open(os.path.join(out, "truth.tsv"), "w") as fh:
        fh.write("barcode\tpos\tbase\n")  # pos: 1-based position in FINAL_OLIGO of a planted unintended edit
        for r in rows:
            d = designs[r["_design"]]
            if d["k_unint"] is not None:
                pos = r["FINAL_OLIGO"].find(r["BARCODE_USED"]) + sim.BARCODE_LEN + d["k_unint"] + 1
                fh.write(f"{r['BARCODE_USED']}\t{pos}\t{d['unint_base']}\n")
    print(f"mock example data written to {out}")


if __name__ == "__main__":
    main()
