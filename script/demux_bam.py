# BAM-based counterpart of demux.py.
#
# Input is R1 aligned (bwa mem, soft-clipping) to the library's FINAL_OLIGO sequences,
# one reference contig per oligo, named by BARCODE_USED (see Kinase_project/mapping.smk
# and scripts/make_oligo_fasta.py). The alignment places every read base in oligo
# coordinates, so the barcode / reporter / extension windows are read off directly
# instead of being located by flank search and fixed offsets.
#
# Oligo layout (forward strand, as in the BAM):
#   FWDprimer + spacer + Splitter + extension + polyT + barcode(12) + reporter(70)
#   + BsmBI(GAATCGAGACG) + revprimer(20)
# FINAL_OLIGO carries the WT reporter, so the intended edit shows up as mismatches.
# In the real construct the reporter is followed by vector, not the BsmBI adapter,
# so bwa soft-clips right after the reporter; a mismatch in the last few reporter
# bases can pull that clip into the reporter (rescued below, --max_rep_clip_rescue).
#
# Per oligo:
#   1. PAM / incidental RTT edits -- positions where the extension track differs from
#      mut_reporter while wt_reporter agrees with it, as in demux.py -- are masked out
#      of all calls. Where the track differs from mut_reporter at an *intended* site
#      instead (wt, mut and the track all differ), FINAL_OLIGO is what was synthesized,
#      so the track's base replaces mut_reporter's as the expected edit; those
#      positions are listed in rtt_corrected_sites.
#   2. The whole reporter is piled up; non-intended, non-masked positions whose
#      non-reference frequency passes --min_alt_reads / --min_alt_af are called
#      unintended edits. Bases (and insertions with any base) below --min_baseq are not
#      counted as non-reference. The extension window (extension_loc_in_rep) no longer
#      limits the scan -- it covers only ~37 of the 70 reporter bases, so real edits
#      outside it were invisible -- but each position is flagged with
#      in_extension_window, since a change beside the RTT means something different
#      from one at the reporter's edge.
#   3. Each read is called jointly across all intended sites (wt != mut):
#      MUT (all mut), WT (all ref), or Other; LowQual (any intended base below
#      --min_baseq) is reported but left out of mut_freq. WT / MUT reads are then
#      split by whether they are non-reference at any called unintended site:
#      unedited, intended_only, unintended_only, intended_and_unintended. Masked
#      (PAM / RTT) positions are never called, so they do not affect this split.
#   4. Reads are collapsed into alleles -- distinct observed reporter sequences --
#      so a byproduct stays linked to the rest of the read instead of being seen
#      only as a per-position count. This is the view CRISPResso2's allele
#      frequency table gives, computed here in the same single pass over the BAM.
#
# Internal coordinates are 0-based half-open; all output positions are 1-based oligo
# (BAM) coordinates, as shown by samtools / IGV.

import argparse
import sys
from collections import Counter, defaultdict, namedtuple
from multiprocessing import Pool, cpu_count

import pandas as pd
import pysam

from demux import SCAFFOLD_ANCHOR, find_unintended_edit_positions

BARCODE_LEN = 12
PILEUP_KEYS = ["A", "C", "G", "T", "N", "del", "ins", "nonref"]
READ_CATEGORIES = ["unedited", "intended_only", "unintended_only", "intended_and_unintended"]

Oligo = namedtuple("Oligo", [
    "barcode", "sequence_name", "seq",
    "bc_start", "bc_end", "rep_start", "rep_end",
    "ext_start", "ext_end",
    "intended",   # {pos: (wt_base, mut_base)}
    "masked",     # set of pos
    "corrected",  # set of pos whose mut_base came from the RTT, not mut_reporter
])


def rtt_track(final_oligo, barcode_used, extension_loc_in_rep):
    """The sequence the pegRNA's RTT writes into the reporter, taken from FINAL_OLIGO,
    with the reporter offset it starts at. (None, None) if the oligo can't be parsed --
    never guesses. Same parse as demux.find_unintended_edit_positions, which returns
    only the positions."""
    anchor = final_oligo.find(SCAFFOLD_ANCHOR)
    if anchor == -1:
        return None, None
    start = anchor + len(SCAFFOLD_ANCHOR)
    bc = final_oligo.find(barcode_used, start)
    if bc == -1:
        return None, None
    try:
        lo = int(extension_loc_in_rep.split("-")[0])
    except (ValueError, AttributeError):
        return None, None
    return final_oligo[start:bc].rstrip("T"), lo


def parse_arguments():
    parser = argparse.ArgumentParser(description="Call intended and unintended edits per oligo from an R1 -> FINAL_OLIGO BAM.")
    parser.add_argument("-b", "--bam", required=True, help="Sorted, indexed BAM (contigs named by BARCODE_USED).")
    parser.add_argument("-r", "--reference", required=True, help="Reference table (TSV) with sequence_name, wt_reporter, mut_reporter, extension_loc_in_rep, BARCODE_USED, FINAL_OLIGO.")
    parser.add_argument("-o", "--output", required=True, help="Output prefix.")
    parser.add_argument("--threads", type=int, default=cpu_count(), help="Number of worker processes.")
    parser.add_argument("--min_mapq", type=int, default=30, help="Minimum MAPQ. Reads below it map almost as well to another oligo, so the barcode they were assigned is not trustworthy.")
    parser.add_argument("--max_bc_mismatch", type=int, default=1, help="Maximum mismatches + indel bases within the barcode window.")
    parser.add_argument("--max_rep_clip_rescue", type=int, default=3, help="If the alignment stops at most this many bases before the reporter end, fill them from the right soft-clip; otherwise the read is reporter_incomplete.")
    parser.add_argument("--min_baseq", type=int, default=20, help="Bases below this quality count as N in the pileup, and a read with one at an intended site is LowQual (not called). Some sequence contexts get low-quality, near-random calls in most reads.")
    parser.add_argument("--min_alt_reads", type=int, default=10, help="Minimum non-reference reads to call an unintended edit.")
    parser.add_argument("--min_alt_af", type=float, default=0.05, help="Minimum non-reference frequency to call an unintended edit.")
    parser.add_argument("--max_alleles", type=int, default=20, help="Report at most this many of the most common alleles per oligo; 0 writes no allele table.")
    parser.add_argument("--min_allele_frac", type=float, default=0.001, help="Drop alleles below this fraction of an oligo's used reads. Rarer sequences are mostly single-read sequencing errors.")
    return parser.parse_args()


def load_oligos(file):
    df = pd.read_csv(file, sep="\t")
    oligos = {}
    n_corrected_sites = n_corrected_oligos = 0
    for row in df.itertuples():
        seq = row.FINAL_OLIGO.upper()
        wt = row.wt_reporter.upper()
        mut = row.mut_reporter.upper()
        bc_start = seq.find(row.BARCODE_USED.upper())
        rep_start = bc_start + BARCODE_LEN
        rep_end = rep_start + len(wt)
        if bc_start == -1 or seq[rep_start:rep_end] != wt or len(wt) != len(mut):
            print(f"Warning: {row.BARCODE_USED} ({row.sequence_name}): reporter not found after the barcode in FINAL_OLIGO, skipped.", file=sys.stderr)
            continue
        try:
            lo, hi = (int(x) for x in row.extension_loc_in_rep.split("-"))
        except (ValueError, AttributeError):
            print(f"Warning: {row.BARCODE_USED} ({row.sequence_name}): unparseable extension_loc_in_rep, skipped.", file=sys.stderr)
            continue
        # Reporter coordinates here; shifted to oligo coordinates once the RTT
        # correction below has been applied.
        by_rep = {k: (wt[k], mut[k]) for k in range(len(wt)) if wt[k] != mut[k]}
        # FINAL_OLIGO is what was synthesized, so where the RTT writes a third base at
        # an intended site (wt, mut and the track all differ) the cells receive the
        # track's base, not mut_reporter's. Ordinary PAM sites have wt == mut, are not
        # intended sites, and are left to the masking below.
        track, track_lo = rtt_track(seq, row.BARCODE_USED.upper(), row.extension_loc_in_rep)
        corrected_rep = set()
        if track is not None:
            for k, (wt_base, mut_base) in list(by_rep.items()):
                if track_lo <= k < track_lo + len(track):
                    track_base = track[k - track_lo]
                    if track_base != mut_base and track_base != wt_base:
                        by_rep[k] = (wt_base, track_base)
                        corrected_rep.add(k)
        n_corrected_sites += len(corrected_rep)
        n_corrected_oligos += bool(corrected_rep)

        intended = {rep_start + k: v for k, v in by_rep.items()}
        masked = {
            rep_start + p
            for p in find_unintended_edit_positions(wt, mut, row.extension_loc_in_rep, row.FINAL_OLIGO, row.BARCODE_USED)
        } - intended.keys()
        oligos[row.BARCODE_USED] = Oligo(
            row.BARCODE_USED, row.sequence_name, seq,
            bc_start, rep_start, rep_start, rep_end,
            rep_start + lo, rep_start + hi,
            intended, masked, {rep_start + k for k in corrected_rep},
        )
    if n_corrected_oligos:
        print(f"Note: mut_reporter and FINAL_OLIGO disagree about the edit at {n_corrected_sites} intended "
              f"site(s) in {n_corrected_oligos} oligo(s); the base the pegRNA's RTT writes was used. "
              f"See the rtt_corrected_sites column.", file=sys.stderr)
    return oligos


def read_bases(read, start, end, min_baseq):
    """Map ref pos -> read base ('-' for a deletion) over [start, end), and collect
    inserted bases against the ref pos they follow (as a string, so the inserted
    sequence itself is available for the allele table). Also returns the ref
    positions whose base is below min_baseq, and the ref positions followed by an
    insertion with any inserted base below min_baseq."""
    bases = {}
    ins = defaultdict(str)
    lowq = set()
    ins_lowq = set()
    seq = read.query_sequence
    qual = read.query_qualities
    last_ref = None
    for qpos, rpos in read.get_aligned_pairs():
        if rpos is None:
            # Insertion (soft clips also come through here, before the first or
            # after the last aligned base; those are not insertions).
            if qpos is not None and last_ref is not None and read.query_alignment_start <= qpos < read.query_alignment_end:
                if start <= last_ref < end:
                    ins[last_ref] += seq[qpos]
                    if qual[qpos] < min_baseq:
                        ins_lowq.add(last_ref)
            continue
        last_ref = rpos
        if start <= rpos < end:
            if qpos is None:
                bases[rpos] = "-"
            else:
                bases[rpos] = seq[qpos]
                if qual[qpos] < min_baseq:
                    lowq.add(rpos)
    return bases, ins, lowq, ins_lowq


def allele_string(bases, ins, start, end):
    """One read's reporter sequence: uppercase bases aligned to the reference,
    '-' for a deleted position, and any inserted bases in lowercase after the
    position they follow. Reads with the same string are the same allele."""
    return "".join(bases.get(p, "N") + ins[p].lower() for p in range(start, end))


def allele_stats(allele, ref):
    """Substitution / deletion / insertion counts for an allele_string against the
    oligo's own reference reporter."""
    aligned = "".join(c for c in allele if not c.islower())
    n_ins = sum(1 for c in allele if c.islower())
    n_del = aligned.count("-")
    n_sub = sum(1 for a, r in zip(aligned, ref) if a != r and a not in "-N")
    return n_sub, n_del, n_ins


def site_call(p, counter, oligo, args):
    """Depth, non-reference frequency and unintended-edit call for one pileup position.
    Only scan positions (neither intended nor masked) can be called."""
    # N (incl. low-quality bases) is not informative, so not in depth.
    depth = sum(counter[k] for k in ["A", "C", "G", "T", "del"])
    alt_af = counter["nonref"] / depth if depth else 0.0
    call = (p not in oligo.intended and p not in oligo.masked
            and counter["nonref"] >= args.min_alt_reads and alt_af >= args.min_alt_af)
    return depth, alt_af, call


def process_oligo(bam, oligo, args):
    stats = Counter()
    pileup = {p: Counter() for p in range(oligo.rep_start, oligo.rep_end)}
    calls = Counter()
    alleles = Counter()
    # (call, reporter positions where the read is non-reference) -> reads. Unintended
    # sites are only known once the whole pileup is in, so reads are classified
    # against them at the end rather than as they are seen.
    signatures = Counter()
    first_int = min(oligo.intended) if oligo.intended else None
    last_int = max(oligo.intended) if oligo.intended else None

    for read in bam.fetch(oligo.barcode):
        if read.is_secondary or read.is_supplementary:
            stats["secondary_or_supplementary"] += 1
            continue
        if read.mapping_quality < args.min_mapq:
            stats["low_mapq"] += 1
            continue
        # Barcode must be fully aligned (not clipped) within the mismatch budget.
        if read.reference_start > oligo.bc_start or read.reference_end < oligo.bc_end:
            stats["barcode_fail"] += 1
            continue
        bases, ins, lowq, ins_lowq = read_bases(read, oligo.bc_start, oligo.rep_end, args.min_baseq)
        bc_err = sum(bases[p] != oligo.seq[p] for p in range(oligo.bc_start, oligo.bc_end))
        bc_err += sum(len(ins[p]) for p in range(oligo.bc_start, oligo.bc_end - 1))
        if bc_err > args.max_bc_mismatch:
            stats["barcode_fail"] += 1
            continue

        # Reporter 3' end, at the vector junction.
        gap = oligo.rep_end - read.reference_end
        if gap > 0:
            right_clip = read.cigartuples[-1][1] if read.cigartuples[-1][0] == 4 else 0
            if gap > args.max_rep_clip_rescue or right_clip < gap:
                stats["reporter_incomplete"] += 1
                continue
            tail_start = read.query_alignment_end
            for i in range(gap):
                bases[read.reference_end + i] = read.query_sequence[tail_start + i]
                if read.query_qualities[tail_start + i] < args.min_baseq:
                    lowq.add(read.reference_end + i)
            stats["rescued"] += 1

        stats["used"] += 1

        nonref = set()
        for p, counter in pileup.items():
            b = "N" if p in lowq else bases[p]
            counter["del" if b == "-" else b] += 1
            has_ins = bool(ins[p]) and p not in ins_lowq
            if has_ins:
                counter["ins"] += 1
            if (b != oligo.seq[p] and b != "N") or has_ins:
                counter["nonref"] += 1
                nonref.add(p)

        call = ""
        if oligo.intended:
            observed = [bases[p] for p in oligo.intended]
            has_ins = any(ins[p] for p in range(first_int, last_int))
            if any(p in lowq for p in oligo.intended):
                call = "LowQual"
            elif not has_ins and all(b == m for b, (_, m) in zip(observed, oligo.intended.values())):
                call = "MUT"
            elif not has_ins and all(b == w for b, (w, _) in zip(observed, oligo.intended.values())):
                call = "WT"
            else:
                call = "Other"
            calls[call] += 1
        signatures[(call, frozenset(nonref))] += 1

        if args.max_alleles:
            alleles[(allele_string(bases, ins, oligo.rep_start, oligo.rep_end), call)] += 1

    # Reduced here rather than in the parent: at depth, most distinct alleles are
    # one-read sequencing errors, and shipping all of them back would dominate both
    # the inter-process traffic and the parent's memory.
    floor = max(1, round(args.min_allele_frac * stats["used"]))
    top = [(a, c, n) for (a, c), n in alleles.most_common() if n >= floor][:args.max_alleles]

    # A read has an unintended edit only if it is non-reference at a called site;
    # a mismatch anywhere else is taken as sequencing error. LowQual / Other reads
    # are not split.
    called = {p for p, c in pileup.items() if site_call(p, c, oligo, args)[2]}
    categories = Counter()
    for (call, nonref), n in signatures.items():
        hit = bool(nonref & called)
        if call == "WT":
            categories["unintended_only" if hit else "unedited"] += n
        elif call == "MUT":
            categories["intended_and_unintended" if hit else "intended_only"] += n
    return oligo.barcode, stats, pileup, calls, top, categories


def process_batch(barcodes):
    bam = pysam.AlignmentFile(_args.bam)
    results = [process_oligo(bam, _oligos[bc], _args) for bc in barcodes]
    bam.close()
    return results


def _init_worker(oligos, args):
    global _oligos, _args
    _oligos, _args = oligos, args


def fmt_sites(oligo):
    return ";".join(f"{p + 1}:{w}>{m}" for p, (w, m) in sorted(oligo.intended.items()))


if __name__ == "__main__":
    args = parse_arguments()
    oligos = load_oligos(args.reference)

    bam = pysam.AlignmentFile(args.bam)
    contig_len = dict(zip(bam.references, bam.lengths))
    unknown = [c for c in contig_len if c not in oligos]
    mismatched = [c for c, n in contig_len.items() if c in oligos and len(oligos[c].seq) != n]
    if mismatched:
        sys.exit(f"{len(mismatched)} BAM contig(s) differ in length from FINAL_OLIGO, e.g. {mismatched[0]} -- wrong reference table for this BAM?")
    unmapped = sum(s.unmapped for s in bam.get_index_statistics()) + bam.nocoordinate
    skipped_reads = sum(s.mapped for s in bam.get_index_statistics() if s.contig in unknown)
    bam.close()

    barcodes = [c for c in contig_len if c in oligos]
    n_batches = max(1, args.threads * 8)
    batches = [barcodes[i::n_batches] for i in range(n_batches)]
    batches = [b for b in batches if b]

    total_stats = Counter(unmapped=unmapped, oligo_skipped=skipped_reads)
    rows_intended, rows_pileup, rows_alleles = [], [], []
    with Pool(args.threads, initializer=_init_worker, initargs=(oligos, args)) as pool:
        for batch_result in pool.imap_unordered(process_batch, batches):
            for barcode, stats, pileup, calls, top_alleles, categories in batch_result:
                oligo = oligos[barcode]
                total_stats.update(stats)

                n_unintended = n_unintended_window = 0
                for p in sorted(pileup):
                    c = pileup[p]
                    depth, alt_af, call = site_call(p, c, oligo, args)
                    role = "intended" if p in oligo.intended else "masked" if p in oligo.masked else "scan"
                    in_window = oligo.ext_start <= p < oligo.ext_end
                    n_unintended += call
                    n_unintended_window += call and in_window
                    alts = {k: c[k] for k in ["A", "C", "G", "T", "del", "ins"] if k != oligo.seq[p]}
                    top_alt = max(alts, key=alts.get) if any(alts.values()) else ""
                    rows_pileup.append({
                        "barcode": barcode, "sequence_name": oligo.sequence_name,
                        "pos": p + 1, "ref": oligo.seq[p], "role": role,
                        "in_extension_window": in_window, "depth": depth,
                        **{k: c[k] for k in PILEUP_KEYS},
                        "alt_af": alt_af, "top_alt": top_alt, "unintended_call": call,
                    })

                ref_reporter = oligo.seq[oligo.rep_start:oligo.rep_end]
                for allele, call, n in top_alleles:
                    n_sub, n_del, n_ins = allele_stats(allele, ref_reporter)
                    rows_alleles.append({
                        "barcode": barcode, "sequence_name": oligo.sequence_name,
                        "allele": allele, "call": call,
                        "n_sub": n_sub, "n_del": n_del, "n_ins": n_ins,
                        "reads": n,
                        "pct_reads": 100.0 * n / stats["used"] if stats["used"] else float("nan"),
                    })

                mut, wt, other = calls["MUT"], calls["WT"], calls["Other"]
                n = mut + wt + other
                rows_intended.append({
                    "barcode": barcode, "sequence_name": oligo.sequence_name,
                    "intended_sites": fmt_sites(oligo),
                    "masked_sites": ";".join(str(p + 1) for p in sorted(oligo.masked)),
                    "rtt_corrected_sites": ";".join(str(p + 1) for p in sorted(oligo.corrected)),
                    "extension_window": f"{oligo.ext_start + 1}-{oligo.ext_end}",
                    "reads_used": stats["used"], "MUT": mut, "WT": wt, "Other": other,
                    "LowQual": calls["LowQual"],
                    **{k: categories[k] for k in READ_CATEGORIES},
                    "mut_freq": mut / n if n else float("nan"),
                    "mut_freq_wt_mut_only": mut / (mut + wt) if mut + wt else float("nan"),
                    "n_unintended_sites": n_unintended,
                    "n_unintended_sites_in_window": n_unintended_window,
                })

    # Oligos with no reads at all still get a row, so tables line up across samples.
    pd.DataFrame(rows_intended).sort_values(["sequence_name", "barcode"]).to_csv(
        args.output + ".intended.tsv", sep="\t", index=False)
    pileup_df = pd.DataFrame(rows_pileup).sort_values(["sequence_name", "barcode", "pos"])
    pileup_df.to_csv(args.output + ".reporter_pileup.tsv", sep="\t", index=False)
    pileup_df[pileup_df.unintended_call].to_csv(args.output + ".unintended_edits.tsv", sep="\t", index=False)
    if args.max_alleles:
        pd.DataFrame(rows_alleles).sort_values(["sequence_name", "barcode", "reads"],
                                               ascending=[True, True, False]).to_csv(
            args.output + ".alleles.tsv", sep="\t", index=False)

    order = ["unmapped", "oligo_skipped", "secondary_or_supplementary", "low_mapq",
             "barcode_fail", "reporter_incomplete", "used", "rescued"]
    with open(args.output + ".read_stats.tsv", "w") as f:
        for key in order:
            f.write(f"{key}\t{total_stats.get(key, 0)}\n")
