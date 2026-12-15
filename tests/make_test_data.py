#!/usr/bin/env python3
"""Write a small simulated data set (reference table, R1 FASTQs, sample sheet and the truth)
that exercises the whole workflow in a couple of minutes. Standard library only.

usage: make_test_data.py <folder> [--oligos 40] [--seed 1]

Design: one library of oligos (two barcodes per design), a plasmid sample (never edited) and
two treated samples. Treated samples carry the intended edit in a share of the reads (and a PAM
edit in half of the designs) and, for every fifth oligo, an unintended edit in 15% of the reads.
Sequencing errors are rare and low quality. truth.tsv lists the planted unintended sites.
"""
import argparse
import gzip
import os
import random

FWD_PRIMER = "AGCGTACACGTCTCACACC"
SPLITTER = "GTTTGGCAGCAGGTGGCATGCCACCTGCCCACGTGC"
BSMBI = "GAATCGAGACG"
VECTOR = "GAATTCCTAACTCGAACGCTAGA"
BARCODE_LEN, REPORTER_LEN, EXT_LO, EXT_HI, READ_LEN = 12, 70, 20, 55, 150
UNINTENDED_SHARE = 0.15
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def rc(seq):
    return seq.translate(COMPLEMENT)[::-1]


def rand_seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def other(rng, base):
    return rng.choice([b for b in "ACGT" if b != base])


def hamming(a, b):
    return sum(x != y for x, y in zip(a, b))


def build_library(rng, n_oligos):
    """Oligo table rows (dicts) and the design details needed to simulate reads."""
    barcodes = []
    while len(barcodes) < n_oligos:
        bc = rand_seq(rng, BARCODE_LEN)
        if bc[0] != "T" and all(hamming(bc, b) >= 3 for b in barcodes):
            barcodes.append(bc)
    designs, rows = [], []
    for d in range(n_oligos // 2):
        wt = rand_seq(rng, REPORTER_LEN)
        k_int = rng.randint(EXT_LO + 5, EXT_HI - 15)
        has_pam = d % 2 == 0
        k_pam = k_int + 8 if has_pam else None
        mut = wt[:k_int] + other(rng, wt[k_int]) + wt[k_int + 1:]
        ext = list(wt[EXT_LO:EXT_HI])
        ext[k_int - EXT_LO] = mut[k_int]
        pam_base = None
        if has_pam:
            pam_base = other(rng, wt[k_pam])
            ext[k_pam - EXT_LO] = pam_base
        k_unint = None
        if d % 5 == 0 or d % 5 == 2:  # every second or third design carries an unintended site
            while True:
                k_unint = rng.randrange(REPORTER_LEN)
                if k_unint not in (k_int, k_pam):
                    break
        spacer = rand_seq(rng, 20)
        design = dict(wt=wt, mut=mut, ext="".join(ext), k_int=k_int, k_pam=k_pam, pam_base=pam_base,
                      k_unint=k_unint, unint_base=other(rng, wt[k_unint]) if k_unint is not None else None,
                      efficiency=rng.uniform(0.15, 0.6), spacer=spacer)
        designs.append(design)
        for j in range(2):
            bc = barcodes[2 * d + j]
            oligo = (FWD_PRIMER + spacer + SPLITTER + design["ext"] + "T" * 7 + bc + wt + BSMBI + rand_seq(rng, 20))
            assert oligo.count(bc) == 1
            rows.append({"sequence_name": f"design{d + 1}", "wt_reporter": wt, "mut_reporter": mut,
                         "extension_loc_in_rep": f"{EXT_LO}-{EXT_HI}", "BARCODE_USED": bc, "FINAL_OLIGO": oligo,
                         "_design": d})
    return rows, designs


def make_read(rng, row, design, edited, unintended, error_rate=0.003):
    """R1 of one molecule: stagger + vector + reporter + barcode + polyT + extension (+ tail), reverse strand."""
    reporter = list(design["wt"])
    if edited:
        reporter[design["k_int"]] = design["mut"][design["k_int"]]
        if design["k_pam"] is not None:
            reporter[design["k_pam"]] = design["pam_base"]
    if unintended and design["k_unint"] is not None:
        reporter[design["k_unint"]] = design["unint_base"]
    tail = rand_seq(rng, rng.randint(1, 10)) if rng.random() < 0.4 else ""
    forward = tail + design["ext"] + "T" * 7 + row["BARCODE_USED"] + "".join(reporter) + VECTOR
    read = rand_seq(rng, rng.randint(0, 8)) + rc(forward)
    read = read[:READ_LEN]
    seq, qual = [], []
    for base in read:
        if rng.random() < error_rate:
            seq.append(other(rng, base))
            qual.append("0")        # Q15: low-quality error
        else:
            seq.append(base)
            qual.append("I")        # Q40
    return "".join(seq), "".join(qual)


def write_fastq(path, rng, rows, designs, treated, depth=(150, 350)):
    n = 0
    with gzip.open(path, "wt") as fh:
        for row in rows:
            design = designs[row["_design"]]
            for _ in range(rng.randint(*depth)):
                edited = treated and rng.random() < design["efficiency"]
                unintended = treated and rng.random() < UNINTENDED_SHARE
                seq, qual = make_read(rng, row, design, edited, unintended)
                n += 1
                fh.write(f"@read{n}\n{seq}\n+\n{qual}\n")
    return n


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder")
    ap.add_argument("--oligos", type=int, default=40)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    out = os.path.abspath(args.folder)
    os.makedirs(out, exist_ok=True)
    rng = random.Random(args.seed)
    rows, designs = build_library(rng, args.oligos)

    reference = os.path.join(out, "test_library.txt")
    cols = ["sequence_name", "wt_reporter", "mut_reporter", "extension_loc_in_rep", "BARCODE_USED", "FINAL_OLIGO"]
    with open(reference, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(r[c] for c in cols) + "\n")

    samples = [("test_plasmid", False, "plasmid"), ("test_treated_1", True, ""), ("test_treated_2", True, "")]
    with open(os.path.join(out, "sample_sheet.tsv"), "w") as fh:
        fh.write("sample\tfastq\treference\tsample_type\tgroup\n")
        for name, treated, kind in samples:
            fastq = os.path.join(out, f"{name}_R1.fastq.gz")
            n = write_fastq(fastq, rng, rows, designs, treated)
            fh.write(f"{name}\t{fastq}\t{reference}\t{kind}\ttest\n")
            print(f"{name}: {n} reads")
    with open(os.path.join(out, "truth.tsv"), "w") as fh:
        fh.write("barcode\tpos\tbase\n")   # pos: 1-based oligo coordinate of the planted unintended site
        for r in rows:
            d = designs[r["_design"]]
            if d["k_unint"] is not None:
                pos = r["FINAL_OLIGO"].find(r["BARCODE_USED"]) + BARCODE_LEN + d["k_unint"] + 1
                fh.write(f"{r['BARCODE_USED']}\t{pos}\t{d['unint_base']}\n")
    print(f"test data written to {out}")


if __name__ == "__main__":
    main()
