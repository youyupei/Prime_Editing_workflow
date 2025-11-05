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
            pegRNA(reverse_complement(row.wt_reporter), reverse_complement(row.mut_reporter), row.sequence_name)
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



# def parse_fastq_chunks(file, chunk_size=1_000_000):
#     chunk = []
#     with gzip.open(file, 'rb') as f:
#         reader = io.BufferedReader(f)
#         while True:
#             header = reader.readline()
#             if not header:
#                 break
#             seq = reader.readline().decode().strip()
#             reader.readline()  # plus
#             reader.readline()  # qual
#             chunk.append(seq)
#             if len(chunk) >= chunk_size:
#                 yield chunk
#                 chunk = []
#     if chunk:  # yield any remaining sequences
#         yield chunk

def parse_fastq_chunks(file, chunk_size=1_000_000):
    chunk = []
    cmd = ["pigz", "-dc", file]  # decompress in parallel
    with subprocess.Popen(cmd, stdout=subprocess.PIPE) as proc:
        reader = io.BufferedReader(proc.stdout)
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

def process_chunk(chunk, barcode_reporter_map, barcode_length, reporter_length, fix_left, fix_right):
    results = Counter()
    rst_count_mut = Counter()
    rst_count_wt = Counter()
    rst_count_no_match = Counter()

    for seq in chunk:
        start_idx = seq.find(fix_left)
        end_idx = seq.rfind(fix_right)
        if end_idx - start_idx < 70:
            results['Invalid_flanking'] += 1
            continue
        else:
            # Trim the flanking sequences
            seq = seq[start_idx + len(fix_left): end_idx]
        # Extract 3 potential reporter and  barcode pairs (to allow for 1 shifts in reportor (the barcode is after the reporter))
        shifts = [0] # No shift for now
        potential_pairs = [(seq[:reporter_length + shift], seq[reporter_length + shift: reporter_length + shift + barcode_length]) for shift in shifts]
        max_ed = 2
        # Exact match version
        reporter_seq, barcode_seq = potential_pairs[0]
        pegRNA = barcode_reporter_map.get(barcode_seq)
        if not pegRNA:
            results['Invalid_barcode'] += 1
        else:
            results['Valid_barcode'] += 1 
            dist_mut = edit_distance(reporter_seq, pegRNA.mut_reporter, max_ed=max_ed)
            if dist_mut == 0:
                rst_count_mut[pegRNA.sequence_name] += 1
            else:
                dist_wt = edit_distance(reporter_seq, pegRNA.wt_reporter, max_ed=max_ed)
                if dist_wt == 0:
                    rst_count_wt[pegRNA.sequence_name] += 1
                else:
                    rst_count_no_match[pegRNA.sequence_name] += 1
    return results, rst_count_mut, rst_count_wt, rst_count_no_match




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
        fix_right=args.fix_right
    )

    results = []
    with Pool(cpu_count()) as pool:
        for chunk_result in tqdm(pool.imap(process_func, fq_handle), desc="Processing chunks"):
            results.extend(chunk_result)