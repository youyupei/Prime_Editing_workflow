#!/usr/bin/env python3
"""Tests for the base-quality split in script/demux_bam.py.

Intended behaviour: only unintended-site calling (reporter pileup depth/nonref/alt_af/ins
and the called-site set) uses --min_baseq_unintended (default 40); all read-level
assignment (MUT/WT/Other/LowQual and the per-read non-reference test behind the read
category) uses --min_baseq (default 20).

Usage:  python3 tests/test_demux_bam_quality.py <work folder>
Builds a synthetic oligo + BAM in <work folder>/qtest, runs demux_bam.py several times,
prints PASS/FAIL per check, exits non-zero on any failure. Needs pandas and pysam.
"""
import random
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pysam

DEMUX = Path(__file__).resolve().parents[1] / "script" / "demux_bam.py"

BC = "BC1"
OLIGO_LEN = 120
BC_START, BC_END = 21, 32          # 1-based inclusive (12 bases)
REP_START, REP_END = 33, 102       # 1-based inclusive (70 bases)
INT_POS = 43                       # 1-based: intended site (reporter base 11)
MASK_POS = 53                      # 1-based: masked site
P_POS = 63                         # 1-based: scan position P (not intended, not masked)
I, M, P = INT_POS - 1, MASK_POS - 1, P_POS - 1   # 0-based

results = []


def check(name, cond, detail=""):
    results.append((name, bool(cond)))
    print(f"{'PASS' if cond else 'FAIL'}: {name}" + ("" if cond else f"  [{detail}]"), flush=True)


def other_base(b, k=0):
    return [x for x in "ACGT" if x != b][k]


def build(work):
    rng = random.Random(1)
    seq = "".join(rng.choice("ACGT") for _ in range(OLIGO_LEN))
    wt_i, mut_i = seq[I], other_base(seq[I], 0)
    third_i = other_base(seq[I], 1)
    alt_p, alt_m = other_base(seq[P], 0), other_base(seq[M], 0)

    prefix = work / "ref"
    pd.DataFrame([{
        "barcode": BC, "sequence_name": "oligo1", "length": OLIGO_LEN,
        "barcode_start": BC_START, "barcode_end": BC_END,
        "reporter_start": REP_START, "reporter_end": REP_END,
        "extension_loc_in_rep": "5-40", "n_intended": 1, "n_masked": 1,
        "n_rtt_corrected": 0, "notes": "", "oligo_seq": seq,
    }]).to_csv(f"{prefix}.oligos.tsv", sep="\t", index=False)
    pd.DataFrame([
        {"barcode": BC, "sequence_name": "oligo1", "pos": INT_POS, "reporter_pos": INT_POS - REP_START + 1,
         "role": "intended", "wt_base": wt_i, "expected_base": mut_i, "mut_reporter_base": mut_i,
         "rtt_corrected": False, "in_extension": True},
        {"barcode": BC, "sequence_name": "oligo1", "pos": MASK_POS, "reporter_pos": MASK_POS - REP_START + 1,
         "role": "masked", "wt_base": seq[M], "expected_base": alt_m, "mut_reporter_base": alt_m,
         "rtt_corrected": False, "in_extension": True},
    ]).to_csv(f"{prefix}.sites.tsv", sep="\t", index=False)

    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": BC, "LN": OLIGO_LEN}]}
    reads = []

    def add(name, n, intended_base, int_q, p_base, p_q, masked_alt=False):
        for i in range(n):
            s = list(seq)
            q = [40] * OLIGO_LEN
            s[I], q[I] = intended_base, int_q
            s[P], q[P] = p_base, p_q
            if masked_alt:
                s[M] = alt_m
            reads.append((f"{name}_{i}", "".join(s), q))

    ref_p = seq[P]
    add("WT_ref", 10, wt_i, 40, ref_p, 40, masked_alt=True)   # unedited (masked-site diff must not matter)
    add("MUT_ref", 10, mut_i, 40, ref_p, 40)                  # intended_only
    add("WT_alt_q40", 6, wt_i, 40, alt_p, 40)                 # unintended_only, supports the call
    add("MUT_alt_q40", 6, mut_i, 40, alt_p, 40)               # intended_and_unintended
    add("WT_alt_q30", 3, wt_i, 40, alt_p, 30)                 # lenient: unintended_only
    add("MUT_alt_q30", 3, mut_i, 40, alt_p, 30)               # lenient: intended_and_unintended
    add("WT_alt_q15", 3, wt_i, 40, alt_p, 15)                 # below both: unedited
    add("MUT_alt_q15", 3, mut_i, 40, alt_p, 15)               # below both: intended_only
    add("MUT_int_q30", 2, mut_i, 30, ref_p, 40)               # intended base q30: still MUT
    add("WT_int_q30", 2, wt_i, 30, ref_p, 40)                 # intended base q30: still WT
    add("LowQual_int_q15", 2, mut_i, 15, ref_p, 40)           # LowQual
    add("Other", 2, third_i, 40, ref_p, 40)                   # Other

    unsorted = work / "unsorted.bam"
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for name, s, q in reads:
            a = pysam.AlignedSegment(out.header)
            a.query_name, a.query_sequence = name, s
            a.flag, a.reference_id, a.reference_start = 0, 0, 0
            a.mapping_quality, a.cigarstring = 60, f"{OLIGO_LEN}M"
            a.query_qualities = pysam.qualitystring_to_array("".join(chr(33 + x) for x in q))
            out.write(a)
    bam = work / "synthetic.bam"
    pysam.sort("-o", str(bam), str(unsorted))
    pysam.index(str(bam))
    return prefix, bam, len(reads)


def run(work, prefix, bam, tag, extra, bam_out=False):
    out = work / tag
    cmd = [sys.executable, "-I", str(DEMUX), "--bam", str(bam), "--reference", str(prefix),
           "--output", str(out), "--threads", "1", "--min_alt_reads", "5", "--min_alt_af", "0.2", *extra]
    if bam_out:
        cmd += ["--bam_out", f"{out}.tagged.bam"]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stdout, r.stderr, sep="\n")
        sys.exit(f"demux_bam.py failed for run '{tag}' (exit {r.returncode})")
    return out


def tables(out):
    inten = pd.read_csv(f"{out}.intended.tsv", sep="\t").iloc[0]
    pile = pd.read_csv(f"{out}.reporter_pileup.tsv", sep="\t")
    return inten, pile, pile[pile.pos == P_POS].iloc[0]


def same_files(a, b):
    for suf in ["intended.tsv", "reporter_pileup.tsv", "unintended_edits.tsv", "alleles.tsv", "read_stats.tsv"]:
        if Path(f"{a}.{suf}").read_bytes() != Path(f"{b}.{suf}").read_bytes():
            return False, suf
    return True, ""


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    work = Path(sys.argv[1]) / "qtest"
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    print(f"demux_bam.py: {DEMUX}\nworkdir: {work}\npandas {pd.__version__}, pysam {pysam.__version__}")

    prefix, bam, n_reads = build(work)
    dflt = run(work, prefix, bam, "default", [], bam_out=True)
    expl = run(work, prefix, bam, "explicit", ["--min_baseq", "20", "--min_baseq_unintended", "40"])
    u20 = run(work, prefix, bam, "u20", ["--min_baseq_unintended", "20"])
    u40 = run(work, prefix, bam, "u40", ["--min_baseq_unintended", "40"])

    inten, pile, prow = tables(dflt)
    _, _, prow20 = tables(u20)

    check("setup: all reads used", inten.reads_used == n_reads, f"{inten.reads_used} vs {n_reads}")
    check("setup: P is called as unintended site (>=5 q40 non-ref reads)",
          bool(prow.unintended_call) and prow.nonref == 12, f"nonref={prow.nonref} call={prow.unintended_call}")
    check("setup: masked site never called", not pile[pile.pos == MASK_POS].iloc[0].unintended_call)

    # (a) q30 non-ref bases: lenient for read category, stringent for pileup
    check("(a) WT with q30 alt at P -> unintended_only (6 q40 + 3 q30 = 9)", inten.unintended_only == 9, inten.unintended_only)
    check("(a) MUT with q30 alt at P -> intended_and_unintended (9)", inten.intended_and_unintended == 9, inten.intended_and_unintended)
    check("(a) default pileup at P excludes q30 bases: nonref == 12", prow.nonref == 12, prow.nonref)
    check("(a) default pileup at P excludes q30/q15 bases: depth == 40", prow.depth == 40, prow.depth)
    check("(a) with --min_baseq_unintended 20 the q30 bases ARE in the pileup (nonref 18, depth 46)",
          prow20.nonref == 18 and prow20.depth == 46, f"nonref={prow20.nonref} depth={prow20.depth}")

    # (b) q15 non-ref bases: counted nowhere
    check("(b) WT with q15 alt stays unedited (10 + 3 + 2 WT_int_q30 = 15)", inten.unedited == 15, inten.unedited)
    check("(b) MUT with q15 alt stays intended_only (10 + 3 + 2 MUT_int_q30 = 15)", inten.intended_only == 15, inten.intended_only)
    check("(b) q15 bases not in pileup nonref even with u20 (18, not 24)", prow20.nonref == 18, prow20.nonref)

    # (e) intended-site base at q30 still called; q15 is LowQual
    check("(e) q30 intended-site reads called MUT/WT: MUT=24 WT=24", inten.MUT == 24 and inten.WT == 24, f"MUT={inten.MUT} WT={inten.WT}")
    check("(e) Other == 2, LowQual == 2 (only the q15 intended base)", inten.Other == 2 and inten.LowQual == 2,
          f"Other={inten.Other} LowQual={inten.LowQual}")
    check("(e) mut_freq == 24/50", abs(inten.mut_freq - 24 / 50) < 1e-12, inten.mut_freq)

    # (c) read-level assignment independent of --min_baseq_unintended
    cols = ["reads_used", "MUT", "WT", "Other", "LowQual", "mut_freq"]
    i20, i40 = tables(u20)[0], tables(u40)[0]
    check("(c) MUT/WT/Other/LowQual/mut_freq identical for u20 vs u40 vs default",
          all(i20[c] == i40[c] == inten[c] for c in cols),
          {c: (i20[c], i40[c], inten[c]) for c in cols})
    cats = ["unedited", "intended_only", "unintended_only", "intended_and_unintended"]
    check("(c) read categories identical for u20 vs u40 here (site called either way)",
          all(i20[c] == i40[c] for c in cats), {c: (i20[c], i40[c]) for c in cats})

    # (d) defaults equal explicit
    ok, which = same_files(dflt, expl)
    check("(d) default output == explicit --min_baseq 20 --min_baseq_unintended 40", ok, f"differs: {which}")
    ok, which = same_files(dflt, u40)
    check("(d) default output == explicit --min_baseq_unintended 40", ok, f"differs: {which}")

    # rc tags in the tagged BAM
    tags = {}
    with pysam.AlignmentFile(f"{dflt}.tagged.bam") as t:
        for r in t.fetch(until_eof=True):
            tags[r.query_name] = (r.get_tag("rc") if r.has_tag("rc") else None,
                                  r.get_tag("ic") if r.has_tag("ic") else None)
    for name, rc, ic in [
        ("WT_alt_q30_0", "unintended_only", "WT"),
        ("MUT_alt_q30_0", "intended_and_unintended", "MUT"),
        ("WT_alt_q15_0", "unedited", "WT"),
        ("MUT_alt_q15_0", "intended_only", "MUT"),
        ("MUT_int_q30_0", "intended_only", "MUT"),
        ("WT_int_q30_0", "unedited", "WT"),
        ("LowQual_int_q15_0", None, "LowQual"),
        ("Other_0", None, "Other"),
    ]:
        check(f"tag: {name} rc={rc} ic={ic}", tags.get(name) == (rc, ic), tags.get(name))

    n_fail = sum(not ok for _, ok in results)
    print(f"\n{len(results) - n_fail}/{len(results)} checks passed")
    sys.exit(1 if n_fail else 0)


if __name__ == "__main__":
    main()
