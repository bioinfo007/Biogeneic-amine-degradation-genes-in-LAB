#!/usr/bin/env python3
"""
gc_skew_plot.py
---------------
Generates per-gene GC content and GC skew comparison plots for mco and patA.
Produces:
  - Per-gene 4-panel figure (violin + histogram)
  - Per-gene 2D scatter (GC content vs GC skew)
  - Combined comparison figure (mco vs patA side by side)

Usage:
    python gc_skew_plot.py

Input files expected in ./gc_data/:
    mco_GC_result.txt   (tab-separated, from compute_gc_skew.py)
    patA_GC_result.txt

Output saved to ./plots/
"""

import os
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib import font_manager

# ── Config ────────────────────────────────────────────────────────────────────
INPUT_DIR  = "./"
OUTPUT_DIR = "./plots"
os.makedirs(OUTPUT_DIR, exist_ok=True)

GENES = ["mco", "patA"]

FILE_MAP = {
    "mco":  "mco_GC_result.txt",
    "patA": "patA_GC_result.txt",
}

# Nature-style muted palette
GENE_COLOR    = "#2166AC"   # blue  — gene
GENOME_COLOR  = "#D6604D"   # red   — genome
MCO_COLOR     = "#2A9D8F"   # teal  — mco in comparison
PATA_COLOR    = "#E76F51"   # orange — patA in comparison

PALETTE = {"Gene": GENE_COLOR, "Genome": GENOME_COLOR}

# ── Font ──────────────────────────────────────────────────────────────────────
def resolve_font():
    preferred = ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"]
    available = {f.name for f in font_manager.fontManager.ttflist}
    for f in preferred:
        if f in available:
            return f
    return "sans-serif"

FONT = resolve_font()
plt.rcParams["font.family"] = FONT
plt.rcParams["font.size"]   = 11
sns.set_style("whitegrid")
sns.set_context("paper", font_scale=1.2)


# ── Per-gene 4-panel figure ───────────────────────────────────────────────────

def plot_gene_gc_skew(df, gene_name):
    df = df.copy()
    df["gc_diff"]   = df["gene_gc_percent"] - df["genome_gc_percent"]
    df["skew_diff"] = df["gene_gc_skew"]    - df["genome_gc_skew"]

    gc_melt = pd.melt(
        df, id_vars=["genome"],
        value_vars=["gene_gc_percent", "genome_gc_percent"],
        var_name="Region", value_name="GC_Content"
    )
    gc_melt["Region"] = gc_melt["Region"].map(
        {"gene_gc_percent": "Gene", "genome_gc_percent": "Genome"}
    )

    skew_melt = pd.melt(
        df, id_vars=["genome"],
        value_vars=["gene_gc_skew", "genome_gc_skew"],
        var_name="Region", value_name="GC_Skew"
    )
    skew_melt["Region"] = skew_melt["Region"].map(
        {"gene_gc_skew": "Gene", "genome_gc_skew": "Genome"}
    )

    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    fig.suptitle(
        f"GC Content and Skew Analysis — {gene_name} (n = {len(df):,})",
        fontsize=14, fontweight="bold", y=0.98
    )

    # Panel A: GC content violin
    sns.violinplot(
        x="Region", y="GC_Content", data=gc_melt,
        palette=PALETTE, inner="box", ax=axes[0, 0]
    )
    if len(df) <= 300:
        sns.swarmplot(
            x="Region", y="GC_Content", data=gc_melt,
            color=".25", size=2.5, ax=axes[0, 0]
        )
    axes[0, 0].set_title(f"{gene_name} — GC Content", fontweight="bold")
    axes[0, 0].set_ylabel("GC Content (%)")
    axes[0, 0].set_xlabel("")
    axes[0, 0].text(
        0.97, 0.03,
        f"Mean diff: +{df['gc_diff'].mean():.2f}%",
        transform=axes[0, 0].transAxes,
        ha="right", va="bottom", fontsize=9, color="#444"
    )

    # Panel B: GC skew violin
    sns.violinplot(
        x="Region", y="GC_Skew", data=skew_melt,
        palette=PALETTE, inner="box", ax=axes[0, 1]
    )
    if len(df) <= 300:
        sns.swarmplot(
            x="Region", y="GC_Skew", data=skew_melt,
            color=".25", size=2.5, ax=axes[0, 1]
        )
    axes[0, 1].axhline(0, ls="--", c="grey", lw=1.2, alpha=0.7)
    axes[0, 1].set_title(f"{gene_name} — GC Skew", fontweight="bold")
    axes[0, 1].set_ylabel("GC Skew")
    axes[0, 1].set_xlabel("")
    axes[0, 1].text(
        0.97, 0.03,
        f"Mean diff: +{df['skew_diff'].mean():.4f}",
        transform=axes[0, 1].transAxes,
        ha="right", va="bottom", fontsize=9, color="#444"
    )

    # Panel C: GC content difference histogram
    sns.histplot(
        df["gc_diff"], bins=30, color=GENE_COLOR,
        alpha=0.8, ax=axes[1, 0], edgecolor="white", linewidth=0.4
    )
    axes[1, 0].axvline(0, ls="--", c="grey", lw=1.2)
    axes[1, 0].axvline(
        df["gc_diff"].mean(), ls="-", c=GENE_COLOR, lw=1.5,
        label=f"Mean = {df['gc_diff'].mean():.2f}%"
    )
    axes[1, 0].axvline(
        df["gc_diff"].median(), ls=":", c=GENE_COLOR, lw=1.5,
        label=f"Median = {df['gc_diff'].median():.2f}%"
    )
    axes[1, 0].set_title(
        f"{gene_name} — GC Content Difference (Gene − Genome)",
        fontweight="bold"
    )
    axes[1, 0].set_xlabel("GC Content Difference (%)")
    axes[1, 0].legend(fontsize=9)

    # Panel D: GC skew difference histogram
    sns.histplot(
        df["skew_diff"], bins=30, color=GENOME_COLOR,
        alpha=0.8, ax=axes[1, 1], edgecolor="white", linewidth=0.4
    )
    axes[1, 1].axvline(0, ls="--", c="grey", lw=1.2)
    axes[1, 1].axvline(
        df["skew_diff"].mean(), ls="-", c=GENOME_COLOR, lw=1.5,
        label=f"Mean = {df['skew_diff'].mean():.4f}"
    )
    axes[1, 1].axvline(
        df["skew_diff"].median(), ls=":", c=GENOME_COLOR, lw=1.5,
        label=f"Median = {df['skew_diff'].median():.4f}"
    )
    axes[1, 1].set_title(
        f"{gene_name} — GC Skew Difference (Gene − Genome)",
        fontweight="bold"
    )
    axes[1, 1].set_xlabel("GC Skew Difference")
    axes[1, 1].legend(fontsize=9)

    plt.tight_layout(rect=[0, 0, 1, 0.96])
    out = os.path.join(OUTPUT_DIR, f"{gene_name}_GC_Skew_analysis.svg")
    plt.savefig(out, format="svg", dpi=300, bbox_inches="tight", facecolor="white")
    plt.savefig(out.replace(".svg", ".png"), dpi=300,
                bbox_inches="tight", facecolor="white")
    plt.close()
    print(f"  Saved: {out}")


# ── Per-gene 2D scatter ───────────────────────────────────────────────────────

def plot_2d_gc_skew(df, gene_name):
    fig, ax = plt.subplots(figsize=(8, 6))

    ax.scatter(
        df["genome_gc_percent"], df["genome_gc_skew"],
        label="Genome", s=30, alpha=0.6, c=GENOME_COLOR, edgecolors="none"
    )
    ax.scatter(
        df["gene_gc_percent"], df["gene_gc_skew"],
        label=f"{gene_name} gene", s=30, alpha=0.6,
        c=GENE_COLOR, edgecolors="none"
    )

    # Draw arrows connecting genome → gene for each genome
    if len(df) <= 200:
        for _, row in df.iterrows():
            ax.annotate(
                "", xy=(row["gene_gc_percent"], row["gene_gc_skew"]),
                xytext=(row["genome_gc_percent"], row["genome_gc_skew"]),
                arrowprops=dict(arrowstyle="->", color="grey",
                                lw=0.5, alpha=0.4)
            )

    ax.set_xlabel("GC Content (%)", fontweight="bold")
    ax.set_ylabel("GC Skew", fontweight="bold")
    ax.set_title(
        f"GC Content vs GC Skew: {gene_name} Gene vs Genome (n = {len(df):,})",
        fontweight="bold"
    )
    ax.axhline(0, ls="--", c="grey", lw=0.8, alpha=0.5)
    ax.legend(frameon=True, framealpha=0.9)
    plt.tight_layout()

    out = os.path.join(OUTPUT_DIR, f"{gene_name}_GCvsSkew_scatter.svg")
    plt.savefig(out, format="svg", dpi=300, bbox_inches="tight", facecolor="white")
    plt.savefig(out.replace(".svg", ".png"), dpi=300,
                bbox_inches="tight", facecolor="white")
    plt.close()
    print(f"  Saved: {out}")


# ── Combined mco vs patA comparison figure ───────────────────────────────────

def plot_combined_comparison(data: dict):
    """
    Side-by-side violin plots comparing GC diff and skew diff
    between mco and patA — the key figure for the paper.
    """
    records = []
    for gene, df in data.items():
        df = df.copy()
        df["gc_diff"]   = df["gene_gc_percent"] - df["genome_gc_percent"]
        df["skew_diff"] = df["gene_gc_skew"]    - df["genome_gc_skew"]
        df["Gene"]      = gene
        records.append(df[["Gene", "gc_diff", "skew_diff"]])

    combined = pd.concat(records, ignore_index=True)

    gene_palette = {"mco": MCO_COLOR, "patA": PATA_COLOR}

    fig, axes = plt.subplots(1, 2, figsize=(12, 6))
    fig.suptitle(
        "Compositional Bias of BADG Loci — mco vs patA",
        fontsize=14, fontweight="bold", y=1.01
    )

    # Panel A: GC content difference
    sns.violinplot(
        x="Gene", y="gc_diff", data=combined,
        palette=gene_palette, inner="box", ax=axes[0]
    )
    sns.swarmplot(
        x="Gene", y="gc_diff", data=combined,
        palette=gene_palette, size=3, alpha=0.6,
        dodge=False, ax=axes[0]
    )
    axes[0].axhline(0, ls="--", c="grey", lw=1.2, alpha=0.7)
    axes[0].set_title("GC Content Difference (Gene − Genome)",
                       fontweight="bold")
    axes[0].set_ylabel("GC Content Difference (%)")
    axes[0].set_xlabel("")

    # Annotate means
    for i, gene in enumerate(["mco", "patA"]):
        mean_val = combined[combined["Gene"] == gene]["gc_diff"].mean()
        axes[0].text(
            i, axes[0].get_ylim()[1] * 0.92,
            f"mean = {mean_val:.2f}%",
            ha="center", fontsize=9, color="black", fontweight="bold"
        )

    # Panel B: GC skew difference
    sns.violinplot(
        x="Gene", y="skew_diff", data=combined,
        palette=gene_palette, inner="box", ax=axes[1]
    )
    sns.swarmplot(
        x="Gene", y="skew_diff", data=combined,
        palette=gene_palette, size=3, alpha=0.6,
        dodge=False, ax=axes[1]
    )
    axes[1].axhline(0, ls="--", c="grey", lw=1.2, alpha=0.7)
    axes[1].set_title("GC Skew Difference (Gene − Genome)",
                       fontweight="bold")
    axes[1].set_ylabel("GC Skew Difference")
    axes[1].set_xlabel("")

    for i, gene in enumerate(["mco", "patA"]):
        mean_val = combined[combined["Gene"] == gene]["skew_diff"].mean()
        axes[1].text(
            i, axes[1].get_ylim()[1] * 0.92,
            f"mean = {mean_val:.4f}",
            ha="center", fontsize=9, color="black", fontweight="bold"
        )

    # Legend
    handles = [
        mpatches.Patch(color=MCO_COLOR,  label=f"mco  (n = {len(data['mco']):,})"),
        mpatches.Patch(color=PATA_COLOR, label=f"patA (n = {len(data['patA']):,})"),
    ]
    fig.legend(
        handles=handles, loc="lower center",
        bbox_to_anchor=(0.5, -0.05), ncol=2,
        frameon=True, framealpha=0.9, fontsize=10
    )

    plt.tight_layout()
    out = os.path.join(OUTPUT_DIR, "mco_vs_patA_GC_comparison.svg")
    plt.savefig(out, format="svg", dpi=300, bbox_inches="tight", facecolor="white")
    plt.savefig(out.replace(".svg", ".png"), dpi=300,
                bbox_inches="tight", facecolor="white")
    plt.close()
    print(f"  Saved: {out}")


# ── Main ──────────────────────────────────────────────────────────────────────

def main():
    data = {}

    for gene in GENES:
        file_path = os.path.join(INPUT_DIR, FILE_MAP[gene])
        if not os.path.exists(file_path):
            print(f"[WARN] {file_path} not found — skipping {gene}.")
            continue

        df = pd.read_csv(file_path, sep="\t")
        print(f"\nProcessing {gene} ({len(df):,} genomes)")
        data[gene] = df

        plot_gene_gc_skew(df, gene)
        plot_2d_gc_skew(df, gene)

    # Combined comparison — only if both loaded
    if len(data) == 2:
        print("\nGenerating combined mco vs patA comparison figure...")
        plot_combined_comparison(data)

    print(f"\n✅ All plots saved to: {OUTPUT_DIR}/")


if __name__ == "__main__":
    main()
