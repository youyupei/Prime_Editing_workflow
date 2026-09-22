# Read structure:
# GTACCTAGCGTGACGATCCGCGTCTCGATTC + Reporter(RC)+Barcode(RC)+AAA
#
# The right-hand AAA is NOT checked.
# Only the left flanking sequence is required.

from fast_edit_distance import edit_distance
from collections import Counter, namedtuple
from multiprocessing import Pool, cpu_count
from tqdm import tqdm
import pandas as pd
import sys
import gzip
import io
from functools import partial
import argparse

pegRNA = namedtuple("pegRNA", [
    "wt_reporter", "mut_reporter",
    "wt_reporter_masked", "mut_reporter_masked",
    "unintended_edits", "sequence_name"
])

# Marks the end of the fixed sgRNA scaffold in FINAL_OLIGO; the PBS+RTT
# extension track (which encodes the intended edit plus any incidental
# edits, e.g. a PAM-disrupting silent mutation) immediately follows it,
# up to where BARCODE_USED appears.
SCAFFOLD_ANCHOR = "GTTTGGCAGCAGGTGGCATGCCACCTGCCCACGTGC"


def parse_arguments():
    parser = argparse.ArgumentParser(description="Demultiplex sequencing reads based on barcodes and reporters.")
    parser.add_argument("-r", "--reference", required=True, help="Path to the reference file (TSV format), containing BARCODE_USED, wt_reporter, mut_reporter, sequence_name columns.")
    parser.add_argument("-f", "--fastq", required=True, help="Path to the input FASTQ file (gzipped).")
    parser.add_argument("-o", "--output", required=True, help="Path to the output file.")
    parser.add_argument("--fix_left", default="AGGAATTC", help="Left flanking sequence.")
    parser.add_argument("--threads", type=int, default=cpu_count(), help="Number of threads to use.")
    parser.add_argument("--max_ed", type=int, default=5, help="Maximum edit distance allowed for reporter matching. Keep this comfortably above the true distances you expect -- fast_edit_distance's early-stop banding can return inconsistent values when the true distance is close to or exceeds max_ed (see e.g. indel-containing reads).")
    return parser.parse_args()

def reverse_complement(seq):
    complement = str.maketrans('ATCGN', 'TAGCN')
    return seq.translate(complement)[::-1]


def find_unintended_edit_positions(wt_reporter_fwd, mut_reporter_fwd, extension_loc_in_rep, final_oligo, barcode_used):
    """Locate edits the pegRNA's RTT track writes into the reporter that are
    NOT already captured by mut_reporter (e.g. a silent PAM-disrupting edit).
    Returns a list of 0-based positions (in wt_reporter_fwd's own coordinates),
    or [] if none are found / the oligo can't be parsed (never guesses)."""
    anchor_idx = final_oligo.find(SCAFFOLD_ANCHOR)
    if anchor_idx == -1:
        return []
    track_start = anchor_idx + len(SCAFFOLD_ANCHOR)
    barcode_idx = final_oligo.find(barcode_used, track_start)
    if barcode_idx == -1:
        return []
    track = final_oligo[track_start:barcode_idx].rstrip('Tt')
    try:
        lo = int(extension_loc_in_rep.split('-')[0])
    except (ValueError, AttributeError):
        return []
    if lo + len(track) > len(mut_reporter_fwd):
        return []
    expected_window = mut_reporter_fwd[lo: lo + len(track)]
    return [lo + j for j in range(len(track)) if track[j].upper() != expected_window[j].upper()]


def load_reference_file(file):
    df = pd.read_csv(file, sep='\t')
    has_pam_cols = {'extension_loc_in_rep', 'FINAL_OLIGO'}.issubset(df.columns)

    # Bululd a dictionary mapping barcode to reporter
    barcode_reporter_map = {}
    barcode_lengths = []
    wt_reporters_lengths = []
    mut_reporters_lengths = []
    for row in df.itertuples():
        # add named tuple to dict with row.sequence_name, row.BARCODE_USED, row.wt_reporter, row.mut_reporter
        barcode_lengths.append(len(row.BARCODE_USED))
        wt_reporters_lengths.append(len(row.wt_reporter))
        mut_reporters_lengths.append(len(row.mut_reporter))

        wt_fwd = row.wt_reporter.upper()
        mut_fwd = row.mut_reporter.upper()
        reporter_len = len(wt_fwd)

        unintended_fwd_positions = (
            find_unintended_edit_positions(wt_fwd, mut_fwd, row.extension_loc_in_rep, row.FINAL_OLIGO, row.BARCODE_USED)
            if has_pam_cols else []
        )
        # (rc_pos, 1-based fwd position for reporting, wt base at that fwd position)
        unintended_edits = [
            (reporter_len - 1 - p, p + 1, wt_fwd[p])
            for p in unintended_fwd_positions
        ]

        wt_reporter_rc = reverse_complement(wt_fwd)
        mut_reporter_rc = reverse_complement(mut_fwd)
        wt_reporter_masked = list(wt_reporter_rc)
        mut_reporter_masked = list(mut_reporter_rc)
        for rc_pos, _, _ in unintended_edits:
            wt_reporter_masked[rc_pos] = 'N'
            mut_reporter_masked[rc_pos] = 'N'

        barcode_reporter_map[reverse_complement(row.BARCODE_USED)] = pegRNA(
            wt_reporter_rc,
            mut_reporter_rc,
            ''.join(wt_reporter_masked),
            ''.join(mut_reporter_masked),
            unintended_edits,
            row.sequence_name
        )
    # Check barcode and reporter lengths consistency, exit if not consistent, return the barcode length and reporter length if consistent
    if len(set(barcode_lengths)) != 1 or len(set(wt_reporters_lengths)) != 1 or len(set(mut_reporters_lengths)) != 1:
        print("Inconsistent barcode or reporter lengths found in the reference file.")
        sys.exit(1)
    else:
        barcode_length = barcode_lengths[0]
        wt_reporter_length = wt_reporters_lengths[0]
        mut_reporter_length = mut_reporters_lengths[0]
    if mut_reporter_length != wt_reporter_length:
        print("Inconsistent reporter lengths found in the reference file.")
        sys.exit(1)
    else:
        reporter_length = wt_reporter_length
    return barcode_reporter_map, barcode_length, reporter_length


def parse_fastq_chunks(file, chunk_size=1_000_000):
    chunk = []
    with gzip.open(file, 'rb') as f:
        reader = io.BufferedReader(f)
        while True:
            header = reader.readline()
            if not header:
                break
            seq = reader.readline().decode().strip()
            reader.readline()  # plus
            reader.readline()  # qual
            chunk.append(seq)
            if len(chunk) >= chunk_size:
                yield chunk
                chunk = []
    if chunk:  # yield any remaining sequences
        yield chunk

def process_chunk(chunk, barcode_reporter_map, barcode_length, reporter_length, fix_left, max_ed):
    results = Counter()
    rst_count_mut = Counter()
    rst_count_wt = Counter()
    rst_count_mut_amb = Counter()
    rst_count_wt_amb = Counter()
    rst_count_no_match = Counter()
    # keyed by (barcode, reporter_seq) -- counts exact-duplicate reads within
    # the "assigned with mismatch" bucket, regardless of shift
    rst_unintended_mut = Counter()
    rst_unintended_wt = Counter()

    for seq in chunk:
        start_idx = seq.find(fix_left)
        if start_idx == -1:
            results['Invalid_flanking'] += 1
            continue
        # Everything after the left flank is retained; the right-hand AAA is not checked.
        seq = seq[start_idx + len(fix_left):]
        # Extract 3 potential reporter and  barcode pairs (to allow for 1 shifts in reportor (the barcode is after the reporter))
        shifts = [0, -1, 1] # allow for 1 nt shift in reporter sequence to account for potential indels
        potential_pairs = [(shift, seq[:reporter_length + shift], seq[reporter_length + shift: reporter_length + shift + barcode_length]) for shift in shifts]
        # Exact match version
        barcode_found = False
        for shift, reporter_seq, barcode_seq in potential_pairs:
            pegRNA = barcode_reporter_map.get(barcode_seq)
            if not pegRNA:
                continue
            else:
                barcode_found = True
                results['Valid_barcode'] += 1
                rc_barcode = reverse_complement(barcode_seq)

                # Only mask out unintended-edit positions (e.g. a PAM-disrupting
                # silent edit) when shift == 0: under a +/-1 shift we don't know
                # which side of the indel those positions now fall on, so we
                # don't guess and fall back to the unmasked comparison instead.
                use_masked = shift == 0 and pegRNA.unintended_edits
                if use_masked:
                    reporter_seq_cmp = list(reporter_seq)
                    for rc_pos, _, _ in pegRNA.unintended_edits:
                        reporter_seq_cmp[rc_pos] = 'N'
                    reporter_seq_cmp = ''.join(reporter_seq_cmp)
                    mut_ref = pegRNA.mut_reporter_masked
                    wt_ref = pegRNA.wt_reporter_masked
                else:
                    reporter_seq_cmp = reporter_seq
                    mut_ref = pegRNA.mut_reporter
                    wt_ref = pegRNA.wt_reporter

                dist_mut = edit_distance(reporter_seq_cmp, mut_ref, max_ed=max_ed)
                if dist_mut == 0:
                    rst_count_mut[rc_barcode] += 1
                else:
                    dist_wt = edit_distance(reporter_seq_cmp, wt_ref, max_ed=max_ed)
                    if dist_wt == 0:
                        rst_count_wt[rc_barcode] += 1
                    elif dist_mut < dist_wt:
                        rst_count_mut_amb[rc_barcode] += 1
                        # Tally the exact read sequence (not a specific position --
                        # avoids needing to align around a shift != 0 indel). Many
                        # reads sharing the same non-clean sequence is a real,
                        # recurring variant; a one-off is more likely noise.
                        rst_unintended_mut[(rc_barcode, reporter_seq)] += 1
                    elif dist_wt < dist_mut:
                        rst_count_wt_amb[rc_barcode] += 1
                        rst_unintended_wt[(rc_barcode, reporter_seq)] += 1
                    else:
                        rst_count_no_match[rc_barcode] += 1
                break
        if not barcode_found:
            results['Invalid_barcode'] += 1
    return (
        results, rst_count_mut, rst_count_wt, rst_count_mut_amb, rst_count_wt_amb,
        rst_count_no_match, rst_unintended_mut, rst_unintended_wt
    )




if __name__ == "__main__":

    args = parse_arguments()

    # Load reference
    barcode_reporter_map, barcode_length, reporter_length = load_reference_file(args.reference)

    # Main
    fq_handle = parse_fastq_chunks(args.fastq)

    # Wrap process_chunk to accept extra arguments
    process_func = partial(
        process_chunk,
        barcode_reporter_map=barcode_reporter_map,
        barcode_length=barcode_length,
        reporter_length=reporter_length,
        fix_left=args.fix_left,
        max_ed=args.max_ed
    )

    # Aggregate results
    total_counts = Counter()
    total_mut = Counter()
    total_wt = Counter()
    total_mut_amb = Counter()
    total_wt_amb = Counter()
    total_no_match = Counter()
    total_unintended_mut = Counter()
    total_unintended_wt = Counter()

    with Pool(args.threads) as pool:
        for chunk_result in tqdm(pool.imap(process_func, fq_handle), desc="Processing reads",  unit="Millions"):
            (
                bc_count, rst_count_mut, rst_count_wt, rst_count_mut_amb, rst_count_wt_amb,
                rst_count_no_match, rst_unintended_mut, rst_unintended_wt
            ) = chunk_result
            total_counts.update(bc_count)
            total_mut.update(rst_count_mut)
            total_wt.update(rst_count_wt)
            total_mut_amb.update(rst_count_mut_amb)
            total_wt_amb.update(rst_count_wt_amb)
            total_no_match.update(rst_count_no_match)
            total_unintended_mut.update(rst_unintended_mut)
            total_unintended_wt.update(rst_unintended_wt)

    # Make a data frame for output for total_mut, total_wt, total_no_match
    all_sequence_names = list(set(total_mut.keys()).union(set(total_wt.keys())).union(set(total_no_match.keys())))
    output_df = pd.DataFrame(
        index=all_sequence_names, 
        columns=['Mutant', 'Wildtype', 'Mutant assigned with mismatch', 'Wildtype assigned with mismatch', 'Unassigned'])

    for name in all_sequence_names:
        output_df.at[name, 'Mutant'] = total_mut.get(name, 0)
        output_df.at[name, 'Wildtype'] = total_wt.get(name, 0)
        output_df.at[name, 'Mutant assigned with mismatch'] = total_mut_amb.get(name, 0)
        output_df.at[name, 'Wildtype assigned with mismatch'] = total_wt_amb.get(name, 0)
        output_df.at[name, 'Unassigned'] = total_no_match.get(name, 0)
    output_df = output_df.fillna(0).astype(int)

    # Pull pegRNA info straight from the reference input, keyed by barcode,
    # so each row is interpretable without cross-referencing the reference
    # file separately.
    output_df['sequence_name'] = [
        barcode_reporter_map[reverse_complement(name)].sequence_name for name in output_df.index
    ]
    output_df['wt_reporter'] = [
        reverse_complement(barcode_reporter_map[reverse_complement(name)].wt_reporter) for name in output_df.index
    ]
    output_df['mut_reporter'] = [
        reverse_complement(barcode_reporter_map[reverse_complement(name)].mut_reporter) for name in output_df.index
    ]
    output_df = output_df[
        ['sequence_name', 'wt_reporter', 'mut_reporter']
        + [c for c in output_df.columns if c not in ('sequence_name', 'wt_reporter', 'mut_reporter')]
    ]

    # update the Mutant and Wildtype columns to include the assigned with mismatch counts
    output_df['Mutant'] += output_df['Mutant assigned with mismatch']
    output_df['Wildtype'] += output_df['Wildtype assigned with mismatch']

    # For each barcode, the largest number of "assigned with mismatch" reads
    # that are exact duplicates of each other (same sequence, whether the
    # difference from the reference is a substitution or an indel). A high
    # max relative to the mismatch total signals a real recurring variant;
    # a low max means the mismatch bucket is just scattered, non-repeating
    # bystander edits.
    def max_repeated_mismatch_count(counts_by_barcode):
        best = {}
        for (name, reporter_seq), count in counts_by_barcode.items():
            if count > best.get(name, 0):
                best[name] = count
        return best

    max_mut_mismatch = max_repeated_mismatch_count(total_unintended_mut)
    max_wt_mismatch = max_repeated_mismatch_count(total_unintended_wt)

    output_df['Dominant Mutant mismatch count'] = [
        max_mut_mismatch.get(name, 0) for name in output_df.index
    ]
    output_df['Dominant Wildtype mismatch count'] = [
        max_wt_mismatch.get(name, 0) for name in output_df.index
    ]

    output_df = output_df[[
        'sequence_name', 'wt_reporter', 'mut_reporter',
        'Mutant', 'Wildtype',
        'Mutant assigned with mismatch', 'Dominant Mutant mismatch count',
        'Wildtype assigned with mismatch', 'Dominant Wildtype mismatch count',
        'Unassigned'
    ]]

    # Col sum the output df
    #print(output_df.sum(numeric_only=True, axis=0))
    output_df.to_csv(args.output, sep='\t')

    #output the barcode statistics
    with open(args.output + ".barcode_stats.txt", 'w') as f:
        for key, value in total_counts.items():
            f.write(f"{key}\t{value}\n")    