import os
import argparse
from collections import defaultdict
from Bio import SeqIO

def parse_args():
    parser = argparse.ArgumentParser(description="Concatenate aligned core gene sequences into a supermatrix.")
    parser.add_argument('--input', '-i', required=True, help='Input folder with aligned gene FASTA files')
    parser.add_argument('--output', '-o', required=True, help='Output concatenated supermatrix FASTA file')
    return parser.parse_args()

def main():
    args = parse_args()
    gene_files = sorted([f for f in os.listdir(args.input) if f.endswith(('.faa', '.fasta', '.aln'))])
    print(f"Found {len(gene_files)} alignment files.")

    # Dict of {genome_id: list of sequences}
    genome_seqs = defaultdict(list)
    genome_order = None

    for gene_file in gene_files:
        gene_path = os.path.join(args.input, gene_file)
        gene_seqs = SeqIO.to_dict(SeqIO.parse(gene_path, "fasta"))

        if genome_order is None:
            genome_order = list(gene_seqs.keys())
        else:
            assert set(genome_seqs.keys()) == set(genome_order), \
                f"Genome IDs mismatch in file: {gene_file}"

        for genome_id in genome_order:
            genome_seqs[genome_id].append(str(gene_seqs[genome_id].seq))

    # Write concatenated sequences
    with open(args.output, "w") as out_f:
        for genome_id in genome_order:
            concat_seq = "".join(genome_seqs[genome_id])
            out_f.write(f">{genome_id}\n{concat_seq}\n")

    print(f"Concatenated supermatrix written to: {args.output}")

if __name__ == "__main__":
    main()
