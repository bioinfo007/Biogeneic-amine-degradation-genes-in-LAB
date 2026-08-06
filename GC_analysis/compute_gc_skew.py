#!/usr/bin/env python3
"""
compute_gc_skew.py
------------------
For each GenBank/GBFF file in a folder, finds CDS features whose locus_tag
matches gene ids in a provided list, and compares GC content and GC skew of the
gene vs the whole genome.


Usage:
    python compute_gc_skew.py -g prokka_gbks/ -l targets.txt -o gc_comparison.tsv
    python compute_gc_skew.py -g prokka_gbks/ -l targets.txt -o gc_comparison.tsv --threads 8

Requirements:
    pip install biopython pandas tqdm
"""

import os
import argparse
import multiprocessing as mp
from functools import partial

import pandas as pd
from Bio import SeqIO

try:
    from tqdm import tqdm
    HAS_TQDM = True
except ImportError:
    HAS_TQDM = False


# ── Core calculations ─────────────────────────────────────────────────────────

def gc_content(seq: str):
    """Return (GC%, GC skew) for a sequence string."""
    seq = seq.upper()
    g = seq.count('G')
    c = seq.count('C')
    t = len(seq)
    gc_pct  = (g + c) / t * 100 if t > 0 else 0.0
    gc_skew = (g - c) / (g + c) if (g + c) > 0 else 0.0
    return gc_pct, gc_skew


# ── Per-file worker ───────────────────────────────────────────────────────────

def process_file(gbk_path: str, target_tags: frozenset) -> list:
    """
    Parse one GenBank file and return a list of result dicts
    (one per matching locus_tag found).

    Uses a single pass over all records:
      - Accumulates full genome sequence for GC calculation
      - Collects all matching CDS features
    Early-exits the feature loop as soon as ALL target tags are matched
    (useful when target_tags is small).
    """
    results      = []
    genome_name  = os.path.splitext(os.path.basename(gbk_path))[0]

    try:
        # ── Single parse pass ─────────────────────────────────────────────────
        genome_seq_parts = []
        hits             = {}  # tag -> gene_seq

        for record in SeqIO.parse(gbk_path, "genbank"):
            genome_seq_parts.append(str(record.seq))

            for feature in record.features:
                if feature.type != "CDS":
                    continue
                qualifiers = feature.qualifiers
                if "locus_tag" not in qualifiers:
                    continue
                tag = qualifiers["locus_tag"][0]
                if tag in target_tags and tag not in hits:
                    hits[tag] = str(feature.extract(record.seq))

        if not hits:
            return results

        # ── Genome-level GC (computed once) ───────────────────────────────────
        full_genome          = "".join(genome_seq_parts)
        genome_gc, genome_sk = gc_content(full_genome)

        # ── Per-hit results ───────────────────────────────────────────────────
        for tag, gene_seq in hits.items():
            gene_gc, gene_sk = gc_content(gene_seq)
            results.append({
                "genome":            genome_name,
                "locus_tag":         tag,
                "gene_gc_percent":   round(gene_gc,  3),
                "genome_gc_percent": round(genome_gc, 3),
                "gene_gc_skew":      round(gene_sk,  4),
                "genome_gc_skew":    round(genome_sk, 4),
                "gc_diff":           round(gene_gc  - genome_gc, 3),
                "skew_diff":         round(gene_sk  - genome_sk, 4),
            })

    except Exception as exc:
        print(f"  [WARN] Could not parse {gbk_path}: {exc}")

    return results


# ── Main ──────────────────────────────────────────────────────────────────────

def main(gbk_folder: str, locus_tag_file: str, output_file: str, threads: int):

    # Load target locus tags
    with open(locus_tag_file) as fh:
        target_tags = frozenset(
            line.strip() for line in fh if line.strip()
        )
    print(f"Loaded {len(target_tags):,} target locus tags.")

    # Collect GenBank files
    gbk_files = [
        os.path.join(gbk_folder, f)
        for f in os.listdir(gbk_folder)
        if f.endswith((".gbk", ".gbff"))
    ]
    print(f"Found {len(gbk_files):,} GenBank files.")

    if not gbk_files:
        print("No .gbk/.gbff files found. Exiting.")
        return

    # Worker with frozen target_tags baked in
    worker = partial(process_file, target_tags=target_tags)

    # ── Parallel execution ────────────────────────────────────────────────────
    n_threads = min(threads, len(gbk_files))
    print(f"Running with {n_threads} worker(s)...\n")

    all_results = []
    with mp.Pool(processes=n_threads) as pool:
        iter_ = pool.imap_unordered(worker, gbk_files, chunksize=4)

        if HAS_TQDM:
            iter_ = tqdm(iter_, total=len(gbk_files), unit="genome")

        for batch in iter_:
            all_results.extend(batch)

    # ── Output ────────────────────────────────────────────────────────────────
    if not all_results:
        print("\nNo matching locus tags found in any genome.")
        return

    df = pd.DataFrame(all_results).sort_values(["genome", "locus_tag"])
    df.to_csv(output_file, sep='\t', index=False)

    print(f"\n✅ Results saved to: {output_file}")
    print(f"   Matched genomes : {df['genome'].nunique():,}")
    print(f"   Total hits      : {len(df):,}")

    # Quick summary stats
    print(f"\n── GC difference (gene − genome) ────────────────────────────")
    print(f"   Mean  : {df['gc_diff'].mean():.2f}%")
    print(f"   Median: {df['gc_diff'].median():.2f}%")
    print(f"   Min   : {df['gc_diff'].min():.2f}%")
    print(f"   Max   : {df['gc_diff'].max():.2f}%")
    print(f"\n── GC skew difference ───────────────────────────────────────")
    print(f"   Mean  : {df['skew_diff'].mean():.4f}")
    print(f"   Median: {df['skew_diff'].median():.4f}")


# ── CLI ───────────────────────────────────────────────────────────────────────

if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Compare GC content and GC skew for genes by locus_tag."
    )
    parser.add_argument(
        "-g", "--gbk_folder", required=True,
        help="Folder with Prokka-annotated .gbk/.gbff files"
    )
    parser.add_argument(
        "-l", "--locus_tags", required=True,
        help="Text file with locus_tag list (one per line)"
    )
    parser.add_argument(
        "-o", "--output", default="gc_skew_output.tsv",
        help="Output TSV file (default: gc_skew_output.tsv)"
    )
    parser.add_argument(
        "-t", "--threads", type=int, default=mp.cpu_count(),
        help=f"Number of parallel workers (default: all CPUs = {mp.cpu_count()})"
    )
    args = parser.parse_args()
    main(args.gbk_folder, args.locus_tags, args.output, args.threads)
