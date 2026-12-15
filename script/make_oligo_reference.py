# Build the per-library mapping reference and oligo annotation from a reference table
# (sequence_name, wt_reporter, mut_reporter, extension_loc_in_rep, BARCODE_USED,
# FINAL_OLIGO).
#
# Oligo layout (README):
#   FWDprimer + spacer + Splitter + extension + polyT + barcode(12) + reporter(70)
#   + BsmBI(GAATCGAGACG) + revprimer(20)
# The extension is in the reporter's sense: it is the sequence the pegRNA's PBS+RTT
# writes over reporter[extension_loc_in_rep]. Its length is taken from
# extension_loc_in_rep, not by stripping T's off the polyT -- the polyT is not always 7
# (when the barcode starts with T it absorbs one), and an extension can end in T.
#
# Each reporter position that differs between alleles is classified:
#   intended  wt_reporter != mut_reporter. The expected edited base is mut_reporter's,
#             except where the extension writes a third base (wt, mut and extension all
#             differ): FINAL_OLIGO is what was synthesized, so the extension's base is
#             used and the site is marked rtt_corrected.
#   masked    wt == mut, but the extension writes a different base -- a PAM-disrupting
#             or other incidental RTT edit, not part of the readout.
# Both are written as N in the masked FASTA, so the aligner cannot prefer either allele
# there. This needs an aligner that scores a reference N the same for every read base:
# bwa does NOT -- it replaces reference N's with random bases at index time -- so use
# bowtie2 (--np 0) or minimap2.
#
# Outputs (<prefix> = -o):
#   <prefix>.masked.fa    FINAL_OLIGO with intended + masked sites as N; contigs named
#                         by BARCODE_USED (sequence_name is not unique), sequence_name in
#                         the description.
#   <prefix>.oligos.tsv   one row per oligo: unmasked sequence and feature coordinates.
#   <prefix>.sites.tsv    one row per intended / masked site.
#   <prefix>.features.bed features + sites for IGV, alongside the BAM.
# Oligos whose barcode or reporter cannot be located are left out of all outputs.
# Output positions are 1-based, inclusive (as samtools / IGV show them), except the BED.

import argparse
import sys

import pandas as pd

FWD_PRIMER = "AGCGTACACGTCTCACACC"
SPLITTER = "GTTTGGCAGCAGGTGGCATGCCACCTGCCCACGTGC"
BSMBI_REV = "GAATCGAGACG"
FEATURES = ["fwd_primer", "spacer", "splitter", "extension", "polyT",
            "barcode", "reporter", "bsmbi", "rev_primer"]
REQUIRED_COLUMNS = {"sequence_name", "wt_reporter", "mut_reporter",
                    "extension_loc_in_rep", "BARCODE_USED", "FINAL_OLIGO"}


def parse_arguments():
    parser = argparse.ArgumentParser(description="Annotate oligos and write an intended/PAM-site-masked mapping reference.")
    parser.add_argument("-r", "--reference", required=True, help="Reference table (TSV).")
    parser.add_argument("-o", "--output", required=True, help="Output prefix.")
    parser.add_argument("--max_intended_sites", type=int, default=10,
                        help="Warn about oligos with more intended sites than this -- usually a "
                             "wt_reporter / mut_reporter that are out of register, not a real edit.")
    return parser.parse_args()


def annotate(row):
    """Feature coordinates (0-based half-open, oligo coordinates) and sites for one
    reference row. Raises ValueError if the barcode / reporter cannot be located;
    features that are merely missing are left out and listed in notes."""
    seq = row.FINAL_OLIGO.upper()
    bc = row.BARCODE_USED.upper()
    wt = row.wt_reporter.upper()
    mut = row.mut_reporter.upper()
    notes = []

    if seq.count(bc) != 1:
        raise ValueError("barcode not found exactly once in FINAL_OLIGO")
    bc_start = seq.find(bc)
    rep_start = bc_start + len(bc)
    rep_end = rep_start + len(wt)
    if seq[rep_start:rep_end] != wt or len(wt) != len(mut):
        raise ValueError("wt_reporter does not follow the barcode in FINAL_OLIGO")
    feats = {"barcode": (bc_start, rep_start), "reporter": (rep_start, rep_end)}

    if seq.startswith(FWD_PRIMER):
        feats["fwd_primer"] = (0, len(FWD_PRIMER))
    else:
        notes.append("no_fwd_primer")
    if seq[rep_end:rep_end + len(BSMBI_REV)] == BSMBI_REV:
        feats["bsmbi"] = (rep_end, rep_end + len(BSMBI_REV))
        feats["rev_primer"] = (rep_end + len(BSMBI_REV), len(seq))
    else:
        notes.append("no_bsmbi")

    # Extension: from the end of the Splitter, extension_loc_in_rep long, followed by a
    # run of T's up to the barcode. Without all three, no extension -- never guessed.
    track = None
    try:
        lo, hi = (int(x) for x in row.extension_loc_in_rep.split("-"))
    except (ValueError, AttributeError):
        raise ValueError("unparseable extension_loc_in_rep")
    if seq.count(SPLITTER) != 1:
        notes.append("no_splitter")
    elif not 0 <= lo < hi <= len(wt):
        notes.append("extension_loc_outside_reporter")
    else:
        spl = seq.find(SPLITTER)
        ext_start = spl + len(SPLITTER)
        ext_end = ext_start + (hi - lo)
        feats["splitter"] = (spl, ext_start)
        if "fwd_primer" in feats:
            feats["spacer"] = (len(FWD_PRIMER), spl)
        poly = seq[ext_end:bc_start]
        if poly and set(poly) == {"T"}:
            feats["extension"] = (ext_start, ext_end)
            feats["polyT"] = (ext_end, bc_start)
            track = seq[ext_start:ext_end]
        else:
            notes.append("extension_not_followed_by_polyT")

    # Sites, in reporter coordinates: k -> (role, wt_base, expected_base, rtt_corrected)
    sites = {k: ["intended", wt[k], mut[k], False] for k in range(len(wt)) if wt[k] != mut[k]}
    track_wt = 0
    if track is not None:
        for j, t in enumerate(track):
            k = lo + j
            if k in sites:
                if t != wt[k] and t != mut[k]:
                    sites[k][2] = t
                    sites[k][3] = True
                elif t == wt[k]:
                    track_wt += 1
            elif t != mut[k]:
                sites[k] = ["masked", wt[k], t, False]
    if track_wt:
        # The pegRNA does not write mut_reporter's base here. Left as intended (so the
        # call is unchanged), but flagged: the reference row is probably wrong.
        notes.append(f"extension_has_wt_at_{track_wt}_intended_sites")
    return seq, feats, sites, notes, (lo, hi)


def main():
    args = parse_arguments()
    df = pd.read_csv(args.reference, sep="\t")
    missing = REQUIRED_COLUMNS - set(df.columns)
    if missing:
        sys.exit(f"{args.reference} has no {', '.join(sorted(missing))} column(s).")
    duplicated = df.BARCODE_USED[df.BARCODE_USED.duplicated()].unique()
    if len(duplicated):
        sys.exit(f"{args.reference} has {len(duplicated)} duplicated BARCODE_USED value(s), "
                 f"e.g. {duplicated[0]} -- it cannot key the mapping reference.")

    oligo_rows, site_rows, bed_rows = [], [], []
    n_skipped = n_noted = 0
    with open(args.output + ".masked.fa", "w") as fa:
        for row in df.itertuples():
            name = f"{row.BARCODE_USED} ({row.sequence_name})"
            try:
                seq, feats, sites, notes, (lo, hi) = annotate(row)
            except ValueError as e:
                print(f"Warning: {name}: {e}, skipped.", file=sys.stderr)
                n_skipped += 1
                continue
            n_intended = sum(r[0] == "intended" for r in sites.values())
            if n_intended > args.max_intended_sites:
                notes.append(f"{n_intended}_intended_sites")
            if notes:
                print(f"Warning: {name}: {', '.join(notes)}", file=sys.stderr)
                n_noted += 1

            rep_start = feats["reporter"][0]
            masked = list(seq)
            for k in sites:
                masked[rep_start + k] = "N"
            fa.write(f">{row.BARCODE_USED} {row.sequence_name}\n{''.join(masked)}\n")

            oligo_rows.append({
                "barcode": row.BARCODE_USED, "sequence_name": row.sequence_name,
                "length": len(seq),
                **{f"{f}_{e}": (feats[f][0] + 1 if e == "start" else feats[f][1]) if f in feats else pd.NA
                   for f in FEATURES for e in ("start", "end")},
                "extension_loc_in_rep": row.extension_loc_in_rep,
                "n_intended": n_intended,
                "n_masked": sum(r[0] == "masked" for r in sites.values()),
                "n_rtt_corrected": sum(r[3] for r in sites.values()),
                "notes": ";".join(notes),
                "oligo_seq": seq,
            })
            for k, (role, wt_base, expected, corrected) in sorted(sites.items()):
                p = rep_start + k
                in_ext = "extension" in feats and lo <= k < hi
                site_rows.append({
                    "barcode": row.BARCODE_USED, "sequence_name": row.sequence_name,
                    "pos": p + 1, "reporter_pos": k + 1, "role": role,
                    "wt_base": wt_base, "expected_base": expected,
                    "mut_reporter_base": row.mut_reporter[k].upper(),
                    "rtt_corrected": corrected, "in_extension": in_ext,
                })
                bed_rows.append((row.BARCODE_USED, p, p + 1, f"{role}:{wt_base}>{expected}"))
            for f in FEATURES:
                if f in feats:
                    bed_rows.append((row.BARCODE_USED, feats[f][0], feats[f][1], f))

    pd.DataFrame(oligo_rows).to_csv(args.output + ".oligos.tsv", sep="\t", index=False)
    pd.DataFrame(site_rows, columns=[
        "barcode", "sequence_name", "pos", "reporter_pos", "role", "wt_base",
        "expected_base", "mut_reporter_base", "rtt_corrected", "in_extension",
    ]).to_csv(args.output + ".sites.tsv", sep="\t", index=False)
    with open(args.output + ".features.bed", "w") as bed:
        for r in sorted(bed_rows, key=lambda r: (r[0], r[1], r[2])):
            bed.write("\t".join(map(str, r)) + "\n")

    roles = [r["role"] for r in site_rows]
    print(f"{len(oligo_rows)} oligos written ({n_skipped} skipped, {n_noted} with notes); "
          f"{roles.count('intended')} intended sites "
          f"({sum(r['rtt_corrected'] for r in site_rows)} RTT-corrected), {roles.count('masked')} masked sites.",
          file=sys.stderr)


if __name__ == "__main__":
    main()
