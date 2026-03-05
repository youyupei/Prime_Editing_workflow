# Read structure:
# GTACCTAGCGTGACGATCCGCGTCTCGATTC + Reporter(RC)+Barcode(RC)+AAA

from fast_edit_distance import edit_distance
from collections import Counter, defaultdict, namedtuple
from multiprocessing import Pool, cpu_count
from tqdm import tqdm
import pandas as pd
import sys
import gzip
import io
from functools import partial
import subprocess
import argparse

pegRNA = namedtuple("pegRNA", ["wt_reporter", "mut_reporter", "sequence_name"])


def parse_arguments():
    parser = argparse.ArgumentParser(description="Demultiplex sequencing reads based on barcodes and reporters.")
    parser.add_argument("-r", "--reference", required=True, help="Path to the reference file (TSV format), containing BARCODE_USED, wt_reporter, mut_reporter, sequence_name columns.")
    parser.add_argument("-f", "--fastq", required=True, help="Path to the input FASTQ file (gzipped).")
    parser.add_argument("-o", "--output", required=True, help="Path to the output file.")
    parser.add_argument("--fix_left", default="AGGAATTC", help="Left flanking sequence.")
    parser.add_argument("--fix_right", default="AAA", help="Right flanking sequence.")
    parser.add_argument("--threads", type=int, default=cpu_count(), help="Number of threads to use.")
    parser.add_argument("--max_ed", type=int, default=4, help="Maximum edit distance allowed for reporter matching.")
    return parser.parse_args()

def reverse_complement(seq):
    complement = str.maketrans('ATCGN', 'TAGCN')
    return seq.translate(complement)[::-1]


def load_reference_file(file):
    df = pd.read_csv(file, sep='\t')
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
        barcode_reporter_map[reverse_complement(row.BARCODE_USED)] = \
            pegRNA(reverse_complement(row.wt_reporter.upper()), reverse_complement(row.mut_reporter.upper()), row.sequence_name)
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

def process_chunk(chunk, barcode_reporter_map, barcode_length, reporter_length, fix_left, fix_right, max_ed):
    results = Counter()
    rst_count_mut = Counter()
    rst_count_wt = Counter()
    rst_count_mut_amb = Counter()
    rst_count_wt_amb = Counter()
    rst_count_no_match = Counter()

    for seq in chunk:
        start_idx = seq.find(fix_left)
        if start_idx == -1:
            results['Invalid_flanking'] += 1
            continue
        end_idx = seq.rfind(fix_right)
        if end_idx == -1:
            results['Invalid_polyA'] += 1
            continue
        if start_idx != -1 and end_idx != -1 and end_idx - start_idx < 70:
            results['Invalid_flanking_polyA_dist'] += 1
            continue
        else:
            # Trim the flanking sequences
            seq = seq[start_idx + len(fix_left): end_idx]
        # Extract 3 potential reporter and  barcode pairs (to allow for 1 shifts in reportor (the barcode is after the reporter))
        shifts = [0, -1, 1] # No shift for now
        potential_pairs = [(seq[:reporter_length + shift], seq[reporter_length + shift: reporter_length + shift + barcode_length]) for shift in shifts]
        # Exact match version
        barcode_found = False
        for reporter_seq, barcode_seq in potential_pairs:
            pegRNA = barcode_reporter_map.get(barcode_seq)
            if not pegRNA:
                continue
            else:
                barcode_found = True
                results['Valid_barcode'] += 1 
                dist_mut = edit_distance(reporter_seq, pegRNA.mut_reporter, max_ed=max_ed)
                if dist_mut == 0:
                    rst_count_mut[reverse_complement(barcode_seq)] += 1
                else:
                    dist_wt = edit_distance(reporter_seq, pegRNA.wt_reporter, max_ed=max_ed)
                    if dist_wt == 0:
                        rst_count_wt[reverse_complement(barcode_seq)] += 1
                    elif dist_mut < dist_wt:
                        rst_count_mut_amb[reverse_complement(barcode_seq)] += 1
                    elif dist_wt < dist_mut:
                        rst_count_wt_amb[reverse_complement(barcode_seq)] += 1
                    else:
                        rst_count_no_match[reverse_complement(barcode_seq)] += 1
                break
        if not barcode_found:
            results['Invalid_barcode'] += 1
    return results, rst_count_mut, rst_count_wt, rst_count_mut_amb, rst_count_wt_amb, rst_count_no_match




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
        fix_right=args.fix_right,
        max_ed=args.max_ed
    )

    # Aggregate results
    total_counts = Counter()
    total_mut = Counter()
    total_wt = Counter()
    total_mut_amb = Counter()
    total_wt_amb = Counter()
    total_no_match = Counter()

    with Pool(args.threads) as pool:
        for chunk_result in tqdm(pool.imap(process_func, fq_handle), desc="Processing reads",  unit="Millions"):
            bc_count, rst_count_mut, rst_count_wt, rst_count_mut_amb, rst_count_wt_amb, rst_count_no_match = chunk_result
            total_counts.update(bc_count)
            total_mut.update(rst_count_mut)
            total_wt.update(rst_count_wt)
            total_mut_amb.update(rst_count_mut_amb)
            total_wt_amb.update(rst_count_wt_amb)
            total_no_match.update(rst_count_no_match)

    # Make a data frame for output for total_mut, total_wt, total_no_match
    all_sequence_names = list(set(total_mut.keys()).union(set(total_wt.keys())).union(set(total_no_match.keys())))
    output_df = pd.DataFrame(
        index=all_sequence_names, 
        columns=['Mutant', 'Wildtype', 'Mutant assigned with mismatch', 'Wildtype assigned with mismatch', 'Ambiguous'])

    for name in all_sequence_names:
        output_df.at[name, 'Mutant'] = total_mut.get(name, 0)
        output_df.at[name, 'Wildtype'] = total_wt.get(name, 0)
        output_df.at[name, 'Mutant assigned with mismatch'] = total_mut_amb.get(name, 0)
        output_df.at[name, 'Wildtype assigned with mismatch'] = total_wt_amb.get(name, 0)
        output_df.at[name, 'Ambiguous'] = total_no_match.get(name, 0)
    output_df = output_df.fillna(0).astype(int)

    # update the Mutant and Wildtype columns to include the assigned with mismatch counts
    output_df['Mutant'] += output_df['Mutant assigned with mismatch']
    output_df['Wildtype'] += output_df['Wildtype assigned with mismatch']

    # Col sum the output df
    #print(output_df.sum(numeric_only=True, axis=0))
    output_df.to_csv(args.output, sep='\t')

    #output the barcode statistics
    with open(args.output + ".barcode_stats.txt", 'w') as f:
        for key, value in total_counts.items():
            f.write(f"{key}\t{value}\n")    