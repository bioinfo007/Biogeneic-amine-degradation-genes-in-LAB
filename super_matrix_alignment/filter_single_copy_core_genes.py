#!/usr/bin/env python3

import os
import argparse
from Bio import SeqIO
from collections import Counter
import shutil

def parse_args():
    parser = argparse.ArgumentParser(
        description="Filter true single-copy ortholog alignments based on genome IDs"
    )
    parser.add_argument(
        "-i", "--input", required=True,
        help="Input directory containing .aln files"
    )
    parser.add_argument(
        "-o", "--output", required=True,
        help="Output directory for true single-copy ortholog alignments"
    )
    parser.add_argument(
        "-n", "--num_genomes", type=int, default=5317,
        help="Expected number of seed genomes (default: 5317)"
    )
    return parser.parse_args()

def get_genome_id(header):
    return header.split('_', 1)[0]

def main():
    args = parse_args()
    os.makedirs(args.output, exist_ok=True)

    aln_files = sorted(f for f in os.listdir(args.input) if f.endswith(".aln"))
    print(f"Found {len(aln_files)} alignment files.")

    kept = 0
    skipped = 0

    for aln in aln_files:
        aln_path = os.path.join(args.input, aln)

        genome_ids = []
        for record in SeqIO.parse(aln_path, "fasta"):
            genome_ids.append(get_genome_id(record.id))

        genome_count = Counter(genome_ids)

        # Conditions for true single-copy ortholog
        if (
            len(genome_count) == args.num_genomes and
            all(count == 1 for count in genome_count.values())
        ):
            shutil.copy(aln_path, os.path.join(args.output, aln))
            kept += 1
        else:
            skipped += 1

    print(f"Kept {kept} true single-copy ortholog alignments.")
    print(f"Skipped {skipped} alignments.")

if __name__ == "__main__":
    main()
