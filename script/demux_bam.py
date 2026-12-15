# BAM-based successor of the FASTQ-based demux.py (removed).
#
# Input is R1 aligned (bowtie2 --local, soft-clipping) to the library's FINAL_OLIGO
# sequences with intended and PAM sites masked as N, one reference contig per oligo,
# named by BARCODE_USED (see ../Snakefile and make_oligo_reference.py). The alignment
# places every read base in oligo coordinates, so the barcode / reporter / extension
# windows are read off directly instead of being located by flank search and fixed
# offsets. Base calls are compared against the unmasked oligo sequence from
# <reference>.oligos.tsv, never against the BAM's (masked) reference.
#
# Oligo layout (forward strand, as in the BAM):
#   FWDprimer + spacer + Splitter + extension + polyT + barcode(12) + reporter(70)
#   + BsmBI(GAATCGAGACG) + revprimer(20)
# FINAL_OLIGO carries the WT reporter, so the intended edit shows up as mismatches.
# In the real construct the reporter is followed by vector, not the BsmBI adapter,
# so the aligner soft-clips right after the reporter; a mismatch in the last few reporter
# bases can pull that clip into the reporter (rescued below, --max_rep_clip_rescue).
#
# Per oligo:
#   1. Site roles come from make_oligo_reference.py's <reference>.sites.tsv: PAM /
#      incidental RTT edits (role masked) are left out of all calls; intended sites
#      carry the expected edited base, which is the extension's rather than
#      mut_reporter's where the two disagree (listed in rtt_corrected_sites).
#   2. The whole reporter is piled up; non-intended, non-masked positions whose
#      non-reference frequency passes --min_alt_reads / --min_alt_af are called
#      unintended edits. Only this site calling uses the stringent --min_baseq_unintended
#      (default 40): bases (and insertions with any base) below it are not counted as
#      non-reference, since a single read's sequencing error must not become an edit. The extension window (extension_loc_in_rep) no longer
#      limits the scan -- it covers only ~37 of the 70 reporter bases, so real edits
#      outside it were invisible -- but each position is flagged with
#      in_extension_window, since a change beside the RTT means something different
#      from one at the reporter's edge.
#   3. Each read is called jointly across all intended sites (wt != mut):
#      MUT (all mut), WT (all ref), or Other; LowQual (any intended base below
#      --min_baseq) is reported but left out of mut_freq. Kept lenient: edited bases get
#      lower quality scores than WT ones, so a strict cut drops MUT reads preferentially
#      and biases mut_freq down. All read-level assignment uses this lenient cut
#      (--min_baseq, default 20). WT / MUT reads are then
#      split by whether they are non-reference at any called unintended site (bases
#      below --min_baseq count as N, insertions need --min_baseq; the sites themselves
#      are called at the stringent cut):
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
import os
import sys
from collections import Counter, defaultdict, namedtuple
from multiprocessing import Pool, cpu_count

import pandas as pd
import pysam

PILEUP_KEYS = ["A", "C", "G", "T", "N", "del", "ins", "nonref"]
READ_CATEGORIES = ["unedited", "intended_only", "unintended_only", "intended_and_unintended"]
# Tags written to --bam_out. Lowercase, so they cannot clash with the aligner's own
# (bowtie2 uses XS, XN, XM, XO, XG, YT, ...). Values are the names used in the count
# tables, so a group of reads in IGV ("Group alignments by > tag") reads off directly
# against a number. The definitions also go into the BAM header as @CO lines.
BAM_TAGS = {
    "fs": "filter status: used, or why the read was not -- the keys of <prefix>.read_stats.tsv",
    "ic": "call at the intended sites (MUT/WT/Other/LowQual), as counted in <prefix>.intended.tsv; used reads only",
    "rc": "read category (" + "/".join(READ_CATEGORIES) + "), as counted in <prefix>.intended.tsv; used WT/MUT reads only",
}

Oligo = namedtuple("Oligo", [
    "barcode", "sequence_name", "seq",
    "bc_start", "bc_end", "rep_start", "rep_end",
    "ext_start", "ext_end",
    "intended",   # {pos: (wt_base, mut_base)}
    "masked",     # set of pos
    "corrected",  # set of pos whose mut_base came from the RTT, not mut_reporter
])


def parse_arguments():
    parser = argparse.ArgumentParser(description="Call intended and unintended edits per oligo from an R1 -> FINAL_OLIGO BAM.")
    parser.add_argument("-b", "--bam", required=True, help="Sorted, indexed BAM (contigs named by BARCODE_USED).")
    parser.add_argument("-r", "--reference", required=True, help="Output prefix of make_oligo_reference.py: <reference>.oligos.tsv and <reference>.sites.tsv are read.")
    parser.add_argument("-o", "--output", required=True, help="Output prefix.")
    parser.add_argument("--bam_out", help="Also write the input's mapped reads here, sorted and indexed, each tagged with what this run did with it (see BAM_TAGS) -- for checking the count tables against the alignments in IGV.")
    parser.add_argument("--threads", type=int, default=cpu_count(), help="Number of worker processes.")
    parser.add_argument("--min_mapq", type=int, default=2, help="Minimum MAPQ. Reads below it map equally well to another oligo (bowtie2 gives MAPQ 0-1 only to exact ties); anything else is left to the barcode check.")
    parser.add_argument("--max_bc_mismatch", type=int, default=1, help="Maximum mismatches + indel bases within the barcode window.")
    parser.add_argument("--max_rep_clip_rescue", type=int, default=3, help="If the alignment stops at most this many bases before the reporter end, fill them from the right soft-clip; otherwise the read is reporter_incomplete.")
    parser.add_argument("--min_baseq", type=int, default=20, help="Base quality cut for all read-level assignment: a read with an intended-site base below this quality is LowQual (not called, left out of mut_freq), and bases below it count as N, not non-reference, when testing a read for called unintended sites. Keep lenient: edited bases score lower than WT ones, so a strict cut biases mut_freq down.")
    parser.add_argument("--min_baseq_unintended", type=int, default=40, help="Base quality cut for calling unintended sites only: bases below this count as N in the reporter pileup, so they cannot support an unintended edit. Does not affect read-level assignment (--min_baseq).")
    parser.add_argument("--min_alt_reads", type=int, default=10, help="Minimum non-reference reads to call an unintended edit.")
    parser.add_argument("--min_alt_af", type=float, default=0.05, help="Minimum non-reference frequency to call an unintended edit.")
    parser.add_argument("--max_alleles", type=int, default=20, help="Report at most this many of the most common alleles per oligo; 0 writes no allele table.")
    parser.add_argument("--min_allele_frac", type=float, default=0.001, help="Drop alleles below this fraction of an oligo's used reads. Rarer sequences are mostly single-read sequencing errors.")
    return parser.parse_args()


def load_oligos(prefix):
    oligos_df = pd.read_csv(prefix + ".oligos.tsv", sep="\t", keep_default_na=False)  # "NA" is not a missing sequence_name
    sites_df = pd.read_csv(prefix + ".sites.tsv", sep="\t")
    intended, masked, corrected = defaultdict(dict), defaultdict(set), defaultdict(set)
    for r in sites_df.itertuples():
        # sites.tsv positions are 1-based; internal ones 0-based.
        if r.role == "intended":
            intended[r.barcode][r.pos - 1] = (r.wt_base, r.expected_base)
            if r.rtt_corrected:
                corrected[r.barcode].add(r.pos - 1)
        else:
            masked[r.barcode].add(r.pos - 1)

    oligos = {}
    for r in oligos_df.itertuples():
        # The window the RTT writes over, in the reporter (not the extension's own place
        # in the oligo).
        lo, hi = (int(x) for x in r.extension_loc_in_rep.split("-"))
        rep_start = r.reporter_start - 1
        oligos[r.barcode] = Oligo(
            r.barcode, r.sequence_name, r.oligo_seq,
            r.barcode_start - 1, r.barcode_end, rep_start, r.reporter_end,
            rep_start + lo, rep_start + hi,
            intended[r.barcode], masked[r.barcode], corrected[r.barcode],
        )
    n_corrected = sum(map(len, corrected.values()))
    if n_corrected:
        print(f"Note: mut_reporter and FINAL_OLIGO disagree about the edit at {n_corrected} intended "
              f"site(s) in {sum(map(bool, corrected.values()))} oligo(s); the base the pegRNA's RTT writes was used. "
              f"See the rtt_corrected_sites column.", file=sys.stderr)
    return oligos


def read_bases(read, start, end):
    """Map ref pos -> read base ('-' for a deletion) over [start, end), and collect
    inserted bases against the ref pos they follow (as a string, so the inserted
    sequence itself is available for the allele table). Also returns ref pos -> base
    quality (deletions have none), and ref pos -> lowest quality among the bases
    inserted after it, so callers can apply their own thresholds."""
    bases = {}
    ins = defaultdict(str)
    bq = {}
    ins_minq = {}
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
                    ins_minq[last_ref] = min(ins_minq.get(last_ref, qual[qpos]), qual[qpos])
            continue
        last_ref = rpos
        if start <= rpos < end:
            if qpos is None:
                bases[rpos] = "-"
            else:
                bases[rpos] = seq[qpos]
                bq[rpos] = qual[qpos]
    return bases, ins, bq, ins_minq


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


def read_category(call, nonref, called):
    """Split of a WT / MUT read by whether it is non-reference at any called unintended
    site; '' for other calls, which are not split."""
    hit = bool(nonref & called)
    if call == "WT":
        return "unintended_only" if hit else "unedited"
    if call == "MUT":
        return "intended_and_unintended" if hit else "intended_only"
    return ""


def process_oligo(bam, oligo, args, out=None):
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
    # (read, filter status, call, signature) for --bam_out; tagged once the read
    # categories are known.
    tagged = [] if out is not None else None

    def drop(read, reason):
        stats[reason] += 1
        if tagged is not None:
            tagged.append((read, reason, "", None))

    for read in bam.fetch(oligo.barcode):
        if read.is_secondary or read.is_supplementary:
            drop(read, "secondary_or_supplementary")
            continue
        if read.mapping_quality < args.min_mapq:
            drop(read, "low_mapq")
            continue
        # Barcode must be fully aligned (not clipped) within the mismatch budget.
        if read.reference_start > oligo.bc_start or read.reference_end < oligo.bc_end:
            drop(read, "barcode_fail")
            continue
        bases, ins, bq, ins_minq = read_bases(read, oligo.bc_start, oligo.rep_end)
        bc_err = sum(bases[p] != oligo.seq[p] for p in range(oligo.bc_start, oligo.bc_end))
        bc_err += sum(len(ins[p]) for p in range(oligo.bc_start, oligo.bc_end - 1))
        if bc_err > args.max_bc_mismatch:
            drop(read, "barcode_fail")
            continue

        # Reporter 3' end, at the vector junction.
        gap = oligo.rep_end - read.reference_end
        if gap > 0:
            right_clip = read.cigartuples[-1][1] if read.cigartuples[-1][0] == 4 else 0
            if gap > args.max_rep_clip_rescue or right_clip < gap:
                drop(read, "reporter_incomplete")
                continue
            tail_start = read.query_alignment_end
            for i in range(gap):
                bases[read.reference_end + i] = read.query_sequence[tail_start + i]
                bq[read.reference_end + i] = read.query_qualities[tail_start + i]
            stats["rescued"] += 1

        stats["used"] += 1

        nonref = set()
        for p, counter in pileup.items():
            # Pileup counters (unintended-site calling): stringent cut.
            b = "N" if bq.get(p, 99) < args.min_baseq_unintended else bases[p]
            counter["del" if b == "-" else b] += 1
            has_ins = bool(ins[p]) and ins_minq[p] >= args.min_baseq_unintended
            if has_ins:
                counter["ins"] += 1
            if (b != oligo.seq[p] and b != "N") or has_ins:
                counter["nonref"] += 1
            # The read's own non-reference set (read category): lenient cut, like the
            # intended call.
            b = "N" if bq.get(p, 99) < args.min_baseq else bases[p]
            has_ins = bool(ins[p]) and ins_minq[p] >= args.min_baseq
            if (b != oligo.seq[p] and b != "N") or has_ins:
                nonref.add(p)

        call = ""
        if oligo.intended:
            observed = [bases[p] for p in oligo.intended]
            has_ins = any(ins[p] for p in range(first_int, last_int))
            if any(bq.get(p, 99) < args.min_baseq for p in oligo.intended):
                call = "LowQual"
            elif not has_ins and all(b == m for b, (_, m) in zip(observed, oligo.intended.values())):
                call = "MUT"
            elif not has_ins and all(b == w for b, (w, _) in zip(observed, oligo.intended.values())):
                call = "WT"
            else:
                call = "Other"
            calls[call] += 1
        signature = (call, frozenset(nonref))
        signatures[signature] += 1
        if tagged is not None:
            tagged.append((read, "used", call, signature))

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
        category = read_category(call, nonref, called)
        if category:
            categories[category] += n

    if tagged is not None:
        # fetch() returns reads in coordinate order, so the chunk stays sorted.
        for read, status, call, signature in tagged:
            read.set_tag("fs", status, "Z")
            if call:
                read.set_tag("ic", call, "Z")
            category = read_category(*signature, called) if signature else ""
            if category:
                read.set_tag("rc", category, "Z")
            out.write(read)
    return oligo.barcode, stats, pileup, calls, top, categories


def chunk_path(i):
    return f"{_args.bam_out}.chunk{i}.bam"


def process_batch(batch):
    i, barcodes = batch
    bam = pysam.AlignmentFile(_args.bam)
    out = pysam.AlignmentFile(chunk_path(i), "wb", header=_out_header) if _args.bam_out else None
    results = [process_oligo(bam, _oligos[bc], _args, out) for bc in barcodes]
    if out is not None:
        out.close()
    bam.close()
    return results


def _init_worker(oligos, args, out_header):
    global _oligos, _args, _out_header
    _oligos, _args, _out_header = oligos, args, out_header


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
    # Chunks get the input's header; the tag definitions are added once, at the merge
    # (merge would otherwise concatenate every chunk's @CO lines).
    chunk_header = final_header = None
    if args.bam_out:
        chunk_header = bam.header.to_dict()
        final_header = bam.header.to_dict()
        final_header["CO"] = final_header.get("CO", []) + [f"{tag}:Z = {desc}" for tag, desc in BAM_TAGS.items()] + [
            "Unmapped reads, and reads on contigs not in the reference, are not included."]
        final_header["PG"] = final_header.get("PG", []) + [{"ID": "demux_bam", "PN": "demux_bam.py", "CL": " ".join(sys.argv)}]
    bam.close()

    barcodes = [c for c in contig_len if c in oligos]
    n_batches = max(1, args.threads * 8)
    batches = [barcodes[i::n_batches] for i in range(n_batches)]
    batches = list(enumerate(b for b in batches if b))

    total_stats = Counter(unmapped=unmapped, oligo_skipped=skipped_reads)
    rows_intended, rows_pileup, rows_alleles = [], [], []
    _init_worker(oligos, args, chunk_header)  # chunk_path() in the parent
    with Pool(args.threads, initializer=_init_worker, initargs=(oligos, args, chunk_header)) as pool:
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
        # allele breaks ties in read count, so the order does not depend on the pandas version
        pd.DataFrame(rows_alleles).sort_values(["sequence_name", "barcode", "reads", "allele"],
                                               ascending=[True, True, False, True]).to_csv(
            args.output + ".alleles.tsv", sep="\t", index=False)

    if args.bam_out:
        # Each chunk is sorted, so a merge (not a sort) gives the final BAM.
        chunks = [chunk_path(i) for i, _ in batches]
        header_file = args.bam_out + ".header.bam"
        with pysam.AlignmentFile(header_file, "wb", header=final_header):
            pass
        pysam.merge("-f", "-c", "-p", "--no-PG", "-h", header_file, "-@", str(args.threads), args.bam_out, *chunks)
        pysam.index(args.bam_out)
        for c in chunks + [header_file]:
            os.remove(c)

    order = ["unmapped", "oligo_skipped", "secondary_or_supplementary", "low_mapq",
             "barcode_fail", "reporter_incomplete", "used", "rescued"]
    with open(args.output + ".read_stats.tsv", "w") as f:
        for key in order:
            f.write(f"{key}\t{total_stats.get(key, 0)}\n")
