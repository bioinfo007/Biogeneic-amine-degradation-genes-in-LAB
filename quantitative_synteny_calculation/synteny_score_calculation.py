"""
Synteny Conservation Scoring from Clinker JSON  —  v2.1 (genus-aware)
=======================================================================
Scores flanking gene conservation around a focal gene using
Clinker's sequence-homology GROUPS (not product names), which
correctly handles hypothetical proteins as distinct homology units.

  Genus-stratified SCI: splits SCI_overall into within-genus and
  between-genus components using an optional metadata TSV/CSV file.
  Also generates a genus-annotated pairwise SCI heatmap.

Outputs (all SVG):
  <gene>_linkage_frequency.svg          — global per-group linkage frequency bar chart
  <gene>_identity_scatter.svg           — frequency vs identity scatter
  <gene>_pairwise_SCI_heatmap.svg       — locus × locus SCI matrix
  <gene>_pairwise_SCI_genus.svg         — same heatmap, genus-annotated (if --metadata)
  <gene>_linkage_freq_stratified.svg    — global vs per-genus linkage freq (if --metadata)
  <gene>_SCI_comparison.svg            — global/within/between SCI bar chart (if --metadata)
  <gene>_gene_linkage_stats.csv         — global per-group stats table
  <gene>_stratified_linkage_stats.csv   — per-genus + cross-genus linkage freq (if --metadata)
  <gene>_pairwise_SCI_matrix.csv        — raw pairwise SCI matrix
  <gene>_summary_metrics.json           — key scalar metrics incl. genus-stratified SCI

Metadata file format (TSV or CSV, header required):
  cluster_id    genus
  SAMN02369449  Lactococcus
  SAMN04023369  Lentilactobacillus
  ...
  Column names are case-insensitive. "cluster_id" or "biosample" accepted.

Usage:
    python synteny_score_v2.py \
        --json clinker.json \
        --focal "Spermine/spermidine acetyltransferase" \
        --gene-name speG \
        --window 5 \
        --core-threshold 0.25 \
        --metadata metadata.tsv \
        --outdir ./speG_output
"""

import json, math, argparse, os, re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
from collections import defaultdict, Counter
from itertools import combinations

# ── matplotlib global style ──────────────────────────────────────
plt.rcParams.update({
    "font.family":      "DejaVu Sans",
    "axes.spines.top":  False,
    "axes.spines.right":False,
    "axes.grid":        False,
    "figure.dpi":       150,
})

# ─────────────────────────────────────────────────────────────────
# 1. LOAD & PARSE
# ─────────────────────────────────────────────────────────────────

def load_data(json_path):
    with open(json_path) as f:
        raw = json.load(f)
    return raw["data"]

def build_maps(data):
    """
    Returns:
      uid_to_info   : uid → {product, cluster, start, end, strand}
      uid_to_group  : uid → group_label
      group_products: group_label → set of product strings
      group_uids    : group_label → list of uids
      cluster_order : list of cluster names in JSON order
      locus_genes   : cluster_name → ordered list of gene dicts
    """
    uid_to_info   = {}
    cluster_order = []
    locus_genes   = {}

    for cluster in data["clusters"]:
        cname = cluster["name"]
        cluster_order.append(cname)
        genes = []
        for locus in cluster["loci"]:
            for gene in locus["genes"]:
                uid = gene["uid"]
                uid_to_info[uid] = {
                    "uid":     uid,
                    "product": gene["names"].get("product", "hypothetical protein"),
                    "cluster": cname,
                    "start":   gene["start"],
                    "end":     gene["end"],
                    "strand":  gene["strand"],
                }
                genes.append(gene)
        locus_genes[cname] = genes

    uid_to_group   = {}
    group_products = defaultdict(set)
    group_uids     = defaultdict(list)

    for grp in data["groups"]:
        label = grp["label"]
        for uid in grp["genes"]:
            uid_to_group[uid] = label
            group_uids[label].append(uid)
            if uid in uid_to_info:
                group_products[label].add(uid_to_info[uid]["product"])

    return uid_to_info, uid_to_group, group_products, group_uids, cluster_order, locus_genes


def find_focal_groups(group_products, focal_keyword):
    """
    Return set of group labels whose products EXACTLY match the focal keyword
    (case-insensitive). Exact match prevents partial substring hits — e.g.
    focal='Putrescine aminotransferase' will NOT accidentally match
    'Spermidine/putrescine import ATP-binding protein PotA'.
    Falls back to substring only if exact match yields nothing, with a warning.
    """
    exact = {
        label for label, prods in group_products.items()
        if any(focal_keyword.lower() == p.lower() for p in prods)
    }
    if exact:
        return exact
    substr = {
        label for label, prods in group_products.items()
        if any(focal_keyword.lower() in p.lower() for p in prods)
    }
    if substr:
        print(f"  WARNING: No exact product match for '{focal_keyword}'.")
        print(f"  Falling back to substring match — matched groups: {substr}")
        print(f"  Verify --focal matches the product field exactly in your JSON.")
    return substr


def find_focal_positions(locus_genes, focal_keyword):
    """
    Return dict: cluster_name -> index of focal gene in locus gene list.
    Uses exact product match first, falls back to substring with warning.
    """
    pos = {}
    for cname, genes in locus_genes.items():
        for i, gene in enumerate(genes):
            if focal_keyword.lower() == gene["names"].get("product", "").lower():
                pos[cname] = i
    if pos:
        return pos
    # fallback
    for cname, genes in locus_genes.items():
        for i, gene in enumerate(genes):
            if focal_keyword.lower() in gene["names"].get("product", "").lower():
                pos[cname] = i
    return pos

# ─────────────────────────────────────────────────────────────────
# 2. FLANKING WINDOW
# ─────────────────────────────────────────────────────────────────

def get_flanking_groups(locus_genes, focal_pos, uid_to_group,
                        focal_groups, window):
    """
    For each locus, return the list of GROUP LABELS in the ±window
    around the focal gene (focal gene itself excluded).
    Used for entropy calculation.
    """
    flanking = {}
    for cname, genes in locus_genes.items():
        if cname not in focal_pos:
            continue
        idx   = focal_pos[cname]
        left  = max(0, idx - window)
        right = min(len(genes), idx + window + 1)
        grps  = []
        for i in range(left, right):
            uid  = genes[i]["uid"]
            grp  = uid_to_group.get(uid, "unassigned")
            if grp not in focal_groups:
                grps.append(grp)
        flanking[cname] = grps
    return flanking

# ─────────────────────────────────────────────────────────────────
# 3. PARSE LINKS BY GROUP
# ─────────────────────────────────────────────────────────────────

def parse_links_by_group(data, uid_to_info, uid_to_group, focal_groups):
    """
    Split all Clinker links into:
      flank_links : list of dicts for non-focal same-group links
      focal_links : list of dicts for focal-gene same-group links
    Links between different groups are ignored (not syntenic).
    """
    flank_links = []
    focal_links = []

    for link in data["links"]:
        q_uid  = link["query"]["uid"]
        t_uid  = link["target"]["uid"]
        q_grp  = uid_to_group.get(q_uid, "unassigned")
        t_grp  = uid_to_group.get(t_uid, "unassigned")

        # Only within-group links are syntenic homologs
        if q_grp != t_grp:
            continue

        q_info = uid_to_info.get(q_uid, {})
        t_info = uid_to_info.get(t_uid, {})
        identity = link["identity"]

        entry = {
            "group":          q_grp,
            "query_cluster":  q_info.get("cluster", "?"),
            "target_cluster": t_info.get("cluster", "?"),
            "identity":       identity,
            "similarity":     link["similarity"],
        }

        if q_grp in focal_groups:
            focal_links.append(entry)
        else:
            flank_links.append(entry)

    return flank_links, focal_links

# ─────────────────────────────────────────────────────────────────
# 4. PER-GROUP LINKAGE STATS
# ─────────────────────────────────────────────────────────────────

def group_linkage_stats(flank_links, group_products, cluster_order):
    """
    For each Clinker group, compute linkage frequency and identity stats.
    Label: named annotation if available, else 'Group N (hypothetical)'.
    """
    n_loci  = len(cluster_order)
    n_pairs = n_loci * (n_loci - 1) / 2

    group_ids = defaultdict(list)
    for lnk in flank_links:
        if lnk["query_cluster"] != lnk["target_cluster"]:
            group_ids[lnk["group"]].append(lnk["identity"])

    rows = []
    for grp, ids in group_ids.items():
        prods     = group_products.get(grp, {"hypothetical protein"})
        named     = [p for p in prods if p != "hypothetical protein"]
        is_hypo   = len(named) == 0
        prod_label = named[0] if named else f"{grp} (hypothetical)"

        rows.append({
            "clinker_group":   grp,
            "gene_product":    prod_label,
            "is_hypothetical": is_hypo,
            "n_links":         len(ids),
            "linkage_freq":    len(ids) / n_pairs,
            "mean_identity":   np.mean(ids),
            "std_identity":    np.std(ids),
            "median_identity": np.median(ids),
            "min_identity":    np.min(ids),
            "max_identity":    np.max(ids),
        })

    df = pd.DataFrame(rows).sort_values("linkage_freq", ascending=False)
    return df, n_pairs

# ─────────────────────────────────────────────────────────────────
# 5. SYNTENY CONSERVATION INDEX
# ─────────────────────────────────────────────────────────────────

def compute_sci(flank_links, stats_df, core_threshold):
    """
    SCI_overall = mean identity of all within-group flank links
    SCI_core    = mean identity restricted to core-flank groups
                  (linkage_freq >= core_threshold)
    """
    all_ids = [l["identity"] for l in flank_links
               if l["query_cluster"] != l["target_cluster"]]
    sci_overall = np.mean(all_ids) if all_ids else 0.0

    core_groups = set(
        stats_df.loc[stats_df["linkage_freq"] >= core_threshold, "clinker_group"]
    )
    core_ids = [l["identity"] for l in flank_links
                if l["group"] in core_groups
                and l["query_cluster"] != l["target_cluster"]]
    sci_core = np.mean(core_ids) if core_ids else 0.0

    return sci_overall, sci_core, core_groups

# ─────────────────────────────────────────────────────────────────
# 6. PAIRWISE LOCUS SCI MATRIX
# ─────────────────────────────────────────────────────────────────

def pairwise_sci_matrix(flank_links, cluster_order):
    pair_ids = defaultdict(list)
    for lnk in flank_links:
        qc, tc = lnk["query_cluster"], lnk["target_cluster"]
        if qc != tc:
            pair_ids[tuple(sorted([qc, tc]))].append(lnk["identity"])

    n       = len(cluster_order)
    idx_map = {c: i for i, c in enumerate(cluster_order)}
    arr     = np.full((n, n), np.nan)

    for (a, b), ids in pair_ids.items():
        i, j      = idx_map[a], idx_map[b]
        arr[i, j] = np.mean(ids)
        arr[j, i] = arr[i, j]
    np.fill_diagonal(arr, 1.0)

    return pd.DataFrame(arr, index=cluster_order, columns=cluster_order)

# ─────────────────────────────────────────────────────────────────
# 7. LOCUS ENTROPY  (group-based)
# ─────────────────────────────────────────────────────────────────

def locus_entropy(flanking_groups):
    """Shannon entropy over Clinker group labels across all loci."""
    all_grps = [g for grps in flanking_groups.values() for g in grps]
    counts   = Counter(all_grps)
    total    = sum(counts.values())
    if total == 0:
        return 0.0
    return -sum((c / total) * math.log2(c / total) for c in counts.values())

# ─────────────────────────────────────────────────────────────────
# 8. FOCAL GENE STATS
# ─────────────────────────────────────────────────────────────────

def focal_gene_stats(focal_links):
    ids = [l["identity"] for l in focal_links
           if l["query_cluster"] != l["target_cluster"]]
    if not ids:
        return {}
    return {
        "n_focal_links":         len(ids),
        "focal_mean_identity":   float(np.mean(ids)),
        "focal_std_identity":    float(np.std(ids)),
        "focal_median_identity": float(np.median(ids)),
    }


# ─────────────────────────────────────────────────────────────────
# 8b. GENUS METADATA & STRATIFIED SCI  (new in v2.1)
# ─────────────────────────────────────────────────────────────────

def load_metadata(path):
    """
    Load metadata TSV/CSV mapping cluster_id (or biosample) → genus.
    Returns dict {cluster_name: genus_string}.
    """
    if path is None:
        return {}
    df = pd.read_csv(path, sep=None, engine="python")
    df.columns = [c.strip().lower() for c in df.columns]
    key = next((c for c in ["cluster_id","biosample"] if c in df.columns), None)
    if key is None:
        raise ValueError("Metadata file must have a 'cluster_id' or 'biosample' column.")
    if "genus" not in df.columns:
        raise ValueError("Metadata file must have a 'genus' column.")
    return dict(zip(df[key].astype(str), df["genus"].astype(str)))


def assign_genus(cluster_order, metadata):
    """
    Map each cluster to its genus.
    Falls back to 'Unknown' for any cluster not in metadata.
    Does NOT attempt regex guessing — BioSample IDs are not genus names.
    Prints a warning for any unmatched clusters so user knows.
    """
    mapping = {}
    unmatched = []
    for c in cluster_order:
        if c in metadata:
            mapping[c] = metadata[c]
        else:
            mapping[c] = "Unknown"
            unmatched.append(c)
    if unmatched:
        print(f"  WARNING: {len(unmatched)} loci not found in metadata → genus = 'Unknown'")
        print(f"           First few: {unmatched[:5]}")
    return mapping


def compute_stratified_sci(flank_links, genus_map):
    """
    Split SCI_overall into:
      SCI_within  — mean flank identity for same-genus locus pairs
      SCI_between — mean flank identity for different-genus locus pairs

    Returns dict with counts and means, or None if genus_map is empty / all Unknown.
    """
    within_ids  = []
    between_ids = []

    for lnk in flank_links:
        qc, tc = lnk["query_cluster"], lnk["target_cluster"]
        if qc == tc:
            continue
        g1 = genus_map.get(qc, "Unknown")
        g2 = genus_map.get(tc, "Unknown")
        # Skip pairs where either genus is Unknown to avoid polluting results
        if g1 == "Unknown" or g2 == "Unknown":
            continue
        if g1 == g2:
            within_ids.append(lnk["identity"])
        else:
            between_ids.append(lnk["identity"])

    if not within_ids and not between_ids:
        return None   # no genus info available

    return {
        "SCI_within_genus":   round(float(np.mean(within_ids)),  4) if within_ids  else None,
        "SCI_between_genus":  round(float(np.mean(between_ids)), 4) if between_ids else None,
        "n_within_links":     len(within_ids),
        "n_between_links":    len(between_ids),
        "genera_present":     sorted(set(genus_map.values()) - {"Unknown"}),
    }



def stratified_linkage_freq(flank_links, genus_map, group_products, cluster_order):
    """
    Compute per-group linkage frequency separately for:
      - each genus (within-genus pairs only)
      - cross-genus (between-genus pairs only)
      - global (all pairs, same as group_linkage_stats)

    This corrects for phylogenetic imbalance: a gene conserved only
    within one over-represented genus will show high global freq but
    low cross-genus freq, making the bias transparent.

    Returns a DataFrame with columns:
      clinker_group, gene_product, is_hypothetical,
      global_freq, cross_genus_freq,
      freq_within_<Genus>, identity_within_<Genus>  (one pair per genus)
    """
    genera = sorted(set(genus_map.values()) - {"Unknown"})

    # Count pairs per context
    genus_pairs  = {g: 0 for g in genera}   # within-genus pair counts
    cross_pairs  = 0
    total_pairs  = 0

    clusters = list(cluster_order)
    n = len(clusters)
    for i in range(n):
        for j in range(i+1, n):
            c1, c2 = clusters[i], clusters[j]
            g1 = genus_map.get(c1, "Unknown")
            g2 = genus_map.get(c2, "Unknown")
            if g1 == "Unknown" or g2 == "Unknown":
                continue
            total_pairs += 1
            if g1 == g2:
                genus_pairs[g1] += 1
            else:
                cross_pairs += 1

    # Accumulate per-group link identities by context
    from collections import defaultdict
    group_global  = defaultdict(list)
    group_within  = defaultdict(lambda: defaultdict(list))  # group -> genus -> [ids]
    group_between = defaultdict(list)

    for lnk in flank_links:
        qc, tc = lnk["query_cluster"], lnk["target_cluster"]
        if qc == tc:
            continue
        g1 = genus_map.get(qc, "Unknown")
        g2 = genus_map.get(tc, "Unknown")
        if g1 == "Unknown" or g2 == "Unknown":
            continue
        grp = lnk["group"]
        group_global[grp].append(lnk["identity"])
        if g1 == g2:
            group_within[grp][g1].append(lnk["identity"])
        else:
            group_between[grp].append(lnk["identity"])

    all_groups = set(group_global.keys())

    rows = []
    for grp in all_groups:
        prods  = group_products.get(grp, {"hypothetical protein"})
        named  = [p for p in prods if p != "hypothetical protein"]
        is_hyp = len(named) == 0
        label  = named[0] if named else f"{grp} (hypothetical)"

        row = {
            "clinker_group":    grp,
            "gene_product":     label,
            "is_hypothetical":  is_hyp,
            "global_freq":      round(len(group_global[grp]) / (n*(n-1)/2), 4),
            "cross_genus_freq": round(len(group_between[grp]) / cross_pairs, 4)
                                if cross_pairs else 0,
            "cross_genus_mean_identity": round(float(np.mean(group_between[grp])), 4)
                                         if group_between[grp] else None,
        }
        for g in genera:
            n_pairs_g = genus_pairs[g]
            links_g   = group_within[grp].get(g, [])
            row[f"freq_within_{g}"]     = round(len(links_g)/n_pairs_g, 4) if n_pairs_g else 0
            row[f"identity_within_{g}"] = round(float(np.mean(links_g)), 4) if links_g else None

        rows.append(row)

    df = pd.DataFrame(rows).sort_values("cross_genus_freq", ascending=False)
    return df, genera, genus_pairs, cross_pairs


def plot_stratified_linkage(strat_df, genera, gene_name, core_threshold, outpath):
    """
    Side-by-side bar chart: global linkage frequency vs per-genus frequency
    for the top N most frequent groups.
    Shows clearly which genes are genus-restricted vs genuinely cross-genus.
    """
    # Take top 25 by global_freq for readability
    df = strat_df.nlargest(25, "global_freq").copy()
    df["short_label"] = df["gene_product"].apply(
        lambda x: x[:32]+"…" if len(x)>32 else x)
    df = df.sort_values("global_freq", ascending=True)

    n_bars   = 2 + len(genera)   # global + cross + one per genus
    width    = 0.75 / n_bars
    y_pos    = np.arange(len(df))

    # Colour palette
    palette = ["#37474F","#E65100","#1565C0","#2E7D32",
               "#6A1B9A","#AD1457","#00695C","#F57F17"]
    bar_cols = palette[:2+len(genera)]

    fig, ax = plt.subplots(figsize=(11, max(6, len(df)*0.38)))

    # Global bar
    ax.barh(y_pos + width*(n_bars-1)/2, df["global_freq"],
            height=width, color=bar_cols[0], label="Global", align="center")
    # Cross-genus bar
    ax.barh(y_pos + width*(n_bars-3)/2, df["cross_genus_freq"],
            height=width, color=bar_cols[1], label="Cross-genus", align="center")
    # Per-genus bars
    for k, g in enumerate(genera):
        col_name = f"freq_within_{g}"
        if col_name in df.columns:
            ax.barh(y_pos + width*(n_bars-5-2*k)/2,
                    df[col_name].fillna(0),
                    height=width, color=bar_cols[2+k],
                    label=f"Within {g}", align="center")

    ax.axvline(core_threshold, color="#E53935", linestyle="--",
               linewidth=1.2, label=f"Core threshold ({core_threshold:.0%})")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(df["short_label"], fontsize=7)
    ax.set_xlabel("Linkage Frequency", fontsize=11)
    ax.set_title(
        (f"Global vs genus-stratified flanking gene linkage frequency — {gene_name}\n"
         f"(top 25 groups by global frequency; cross-genus freq is phylogeny-corrected)"),
        fontsize=10)
    ax.legend(fontsize=8, loc="lower right")
    ax.set_xlim(0, max(df["global_freq"].max(), 1.05) * 1.12)
    plt.tight_layout()
    fig.savefig(outpath, format="svg", bbox_inches="tight")
    plt.close()
    print(f"  Saved: {outpath}")


def plot_sci_comparison(sci_overall, sci_core, strat_sci, gene_name, outpath):
    """
    Horizontal bar chart comparing SCI_overall, SCI_core,
    SCI_within_genus, SCI_between_genus side by side.
    Gives an at-a-glance view of how much genus structure
    explains the overall SCI.
    """
    labels, values, colors, counts = [], [], [], []

    labels.append("SCI overall");     values.append(sci_overall)
    colors.append("#37474F");         counts.append("")

    if sci_core > 0:
        labels.append("SCI core flanks"); values.append(sci_core)
        colors.append("#546E7A");         counts.append("")

    if strat_sci:
        wg = strat_sci.get("SCI_within_genus")
        bg = strat_sci.get("SCI_between_genus")
        nw = strat_sci.get("n_within_links", 0)
        nb = strat_sci.get("n_between_links", 0)
        if wg:
            labels.append("SCI within genus");  values.append(wg)
            colors.append("#1565C0");            counts.append(f"n={nw}")
        if bg:
            labels.append("SCI between genus"); values.append(bg)
            colors.append("#E65100");            counts.append(f"n={nb}")

    fig, ax = plt.subplots(figsize=(7, max(3, len(labels)*0.7)))
    y = np.arange(len(labels))
    bars = ax.barh(y, values, color=colors, edgecolor="white",
                   linewidth=0.5, height=0.5)

    # Value labels
    for bar_, cnt, val in zip(bars, counts, values):
        label_txt = f"{val:.4f}  {cnt}".strip()
        ax.text(bar_.get_width() + 0.003, bar_.get_y() + bar_.get_height()/2,
                label_txt, va="center", ha="left", fontsize=9)

    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=10)
    ax.set_xlabel("Mean Pairwise Flanking Gene Identity", fontsize=11)
    ax.set_xlim(0, 1.15)
    ax.set_title(
        (f"Synteny Conservation Index decomposition — {gene_name}\n"
         f"(within-genus vs between-genus reveals phylogenetic bias in SCI_overall)"),
        fontsize=10)
    ax.axvline(sci_overall, color="#37474F", linestyle=":",
               linewidth=1.0, alpha=0.5)

    # Annotation: difference
    if strat_sci and strat_sci.get("SCI_within_genus") and strat_sci.get("SCI_between_genus"):
        diff = strat_sci["SCI_within_genus"] - strat_sci["SCI_between_genus"]
        sign = "+" if diff >= 0 else ""
        ax.text(0.98, 0.05,
                f"Within − Between = {sign}{diff:.4f}",
                transform=ax.transAxes, ha="right", va="bottom",
                fontsize=9, color="#333333",
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#CCCCCC"))

    plt.tight_layout()
    fig.savefig(outpath, format="svg", bbox_inches="tight")
    plt.close()
    print(f"  Saved: {outpath}")


def plot_genus_heatmap(pairwise_mat, genus_map, gene_name, outpath):
    """
    Pairwise SCI heatmap with genus colour-coded row/col labels.
    One colour per genus, shown in a legend strip.
    """
    import matplotlib.patches as mpatches

    cluster_order = list(pairwise_mat.index)
    genera = [genus_map.get(c, "Unknown") for c in cluster_order]
    unique_genera = sorted(set(genera))

    # Palette — up to 10 genera
    palette = ["#1565C0","#E65100","#2E7D32","#6A1B9A",
               "#AD1457","#00695C","#F57F17","#4527A0",
               "#37474F","#BF360C"]
    genus_color = {g: palette[i % len(palette)] for i, g in enumerate(unique_genera)}

    short = {c: c[:13]+"…" if len(c)>13 else c for c in cluster_order}
    mat   = pairwise_mat.rename(columns=short, index=short)

    arr      = pairwise_mat.values.copy()
    off_diag = arr[~np.eye(len(arr), dtype=bool)]
    vmin     = float(np.nanmin(off_diag[~np.isnan(off_diag)])) if not np.all(np.isnan(off_diag)) else 0

    n   = len(mat)
    fig, ax = plt.subplots(figsize=(max(8, n*0.52), max(7, n*0.46)))
    sns.heatmap(mat, ax=ax, cmap="Blues", vmin=vmin, vmax=1.0,
                annot=True, fmt=".2f", annot_kws={"size":6.5},
                linewidths=0.35, linecolor="white",
                cbar_kws={"label":"Mean Flanking Gene Identity (SCI)"})

    # Colour-code tick labels by genus
    short_order = [short[c] for c in cluster_order]
    for label, cluster in zip(ax.get_xticklabels(), cluster_order):
        label.set_color(genus_color.get(genus_map.get(cluster,"Unknown"), "black"))
        label.set_fontweight("bold")
    for label, cluster in zip(ax.get_yticklabels(), cluster_order):
        label.set_color(genus_color.get(genus_map.get(cluster,"Unknown"), "black"))
        label.set_fontweight("bold")

    ax.tick_params(axis="x", rotation=45, labelsize=6.5)
    ax.tick_params(axis="y", rotation=0,  labelsize=6.5)
    ax.set_title(
        f"Pairwise locus synteny conservation — {gene_name}\n"
        f"(tick label colour = genus; NaN = no shared flanking gene links)",
        fontsize=10)

    legend_handles = [
        mpatches.Patch(color=genus_color[g], label=g) for g in unique_genera
    ]
    ax.legend(handles=legend_handles, title="Genus", fontsize=8,
              bbox_to_anchor=(1.18, 1), loc="upper left")

    plt.tight_layout()
    fig.savefig(outpath, format="svg", bbox_inches="tight")
    plt.close()
    print(f"  Saved: {outpath}")

# ─────────────────────────────────────────────────────────────────
# 9. PLOTS  (SVG output)
# ─────────────────────────────────────────────────────────────────

COLORS = {
    "named_core":   "#1565C0",   # dark blue  — named + core
    "named_access": "#5C9BD6",   # mid blue   — named + accessory
    "hypo_core":    "#E65100",   # orange     — hypothetical + core
    "hypo_access":  "#BDBDBD",   # grey       — hypothetical + accessory
    "threshold":    "#E53935",   # red dashed — core threshold line
}

def _bar_color(row, core_threshold):
    if not row["is_hypothetical"]:
        return COLORS["named_core"] if row["linkage_freq"] >= core_threshold \
               else COLORS["named_access"]
    return COLORS["hypo_core"] if row["linkage_freq"] >= core_threshold \
           else COLORS["hypo_access"]

def _short(label, n=38):
    return label[:n] + "…" if len(label) > n else label


def plot_linkage_frequency(stats_df, core_threshold, gene_name, outpath):
    df = stats_df.copy()
    df["short_label"] = df["gene_product"].apply(_short)
    df = df.sort_values("linkage_freq", ascending=True)
    colors = [_bar_color(r, core_threshold) for _, r in df.iterrows()]

    fig, ax = plt.subplots(figsize=(10, max(5, len(df) * 0.32)))
    ax.barh(df["short_label"], df["linkage_freq"],
            color=colors, edgecolor="white", linewidth=0.4)
    ax.axvline(core_threshold, color=COLORS["threshold"],
               linestyle="--", linewidth=1.3,
               label=f"Core threshold ({core_threshold:.0%})")
    ax.set_xlabel("Linkage Frequency (fraction of locus pairs)", fontsize=11)
    ax.set_title(
        f"Flanking gene linkage frequency — {gene_name} locus\n"
        f"Scored by Clinker sequence-homology group  "
        f"(n = {len(df)} groups, {int(df['n_links'].sum())} total links)",
        fontsize=10)
    ax.set_xlim(0, min(1.05, df["linkage_freq"].max() * 1.15))
    ax.tick_params(axis="y", labelsize=7.5)

    legend_handles = [
        mpatches.Patch(color=COLORS["named_core"],   label="Named gene — core flank"),
        mpatches.Patch(color=COLORS["named_access"], label="Named gene — accessory flank"),
        mpatches.Patch(color=COLORS["hypo_core"],    label="Hypothetical — core flank"),
        mpatches.Patch(color=COLORS["hypo_access"],  label="Hypothetical — accessory flank"),
        plt.Line2D([0],[0], color=COLORS["threshold"], linestyle="--",
                   linewidth=1.3, label=f"Core threshold ({core_threshold:.0%})"),
    ]
    ax.legend(handles=legend_handles, fontsize=8, loc="lower right")
    plt.tight_layout()
    fig.savefig(outpath, format="svg", bbox_inches="tight")
    plt.close()
    print(f"  Saved: {outpath}")


def plot_identity_scatter(stats_df, core_threshold, gene_name, outpath):
    df = stats_df.copy()
    df["short_label"] = df["gene_product"].apply(lambda x: _short(x, 32))
    df["color"]       = [_bar_color(r, core_threshold) for _, r in df.iterrows()]

    fig, ax = plt.subplots(figsize=(8, 6))
    ax.scatter(df["linkage_freq"], df["mean_identity"],
               c=df["color"], s=60, edgecolors="white",
               linewidth=0.5, zorder=3)
    ax.errorbar(df["linkage_freq"], df["mean_identity"],
                yerr=df["std_identity"], fmt="none",
                ecolor="gray", alpha=0.45, linewidth=0.9, zorder=2)

    # Label core + named points only (avoid clutter)
    for _, row in df[(df["linkage_freq"] >= core_threshold) |
                     (~df["is_hypothetical"])].iterrows():
        ax.annotate(row["short_label"],
                    (row["linkage_freq"], row["mean_identity"]),
                    textcoords="offset points", xytext=(5, 3),
                    fontsize=6.5, color="#333333")

    ax.axvline(core_threshold, color=COLORS["threshold"],
               linestyle="--", linewidth=1.2)
    ax.axhline(0.5, color="gray", linestyle=":", linewidth=0.9, alpha=0.5)
    ax.set_xlabel("Linkage Frequency", fontsize=11)
    ax.set_ylabel("Mean Pairwise Identity (± 1 SD)", fontsize=11)
    ax.set_title(f"Flanking gene conservation — {gene_name} locus\n"
                 f"(group-based scoring)", fontsize=10)
    ax.set_xlim(-0.02, min(1.05, df["linkage_freq"].max() * 1.2))
    ax.set_ylim(0.2, 1.08)

    legend_handles = [
        mpatches.Patch(color=COLORS["named_core"],   label="Named — core"),
        mpatches.Patch(color=COLORS["named_access"], label="Named — accessory"),
        mpatches.Patch(color=COLORS["hypo_core"],    label="Hypothetical — core"),
        mpatches.Patch(color=COLORS["hypo_access"],  label="Hypothetical — accessory"),
        plt.Line2D([0],[0], color=COLORS["threshold"], linestyle="--",
                   linewidth=1.2, label=f"Core threshold ({core_threshold:.0%})"),
    ]
    ax.legend(handles=legend_handles, fontsize=8)
    plt.tight_layout()
    fig.savefig(outpath, format="svg", bbox_inches="tight")
    plt.close()
    print(f"  Saved: {outpath}")


def plot_pairwise_heatmap(matrix_df, gene_name, outpath):
    short = {c: c[:13] + "…" if len(c) > 13 else c for c in matrix_df.columns}
    mat   = matrix_df.rename(columns=short, index=short)

    arr      = matrix_df.values.copy()
    off_diag = arr[~np.eye(len(arr), dtype=bool)]
    vmin     = np.nanmin(off_diag[~np.isnan(off_diag)]) if not np.all(np.isnan(off_diag)) else 0

    n   = len(mat)
    fig, ax = plt.subplots(figsize=(max(7, n * 0.52), max(6, n * 0.46)))
    sns.heatmap(
        mat, ax=ax,
        cmap="Blues", vmin=vmin, vmax=1.0,
        annot=True, fmt=".2f", annot_kws={"size": 6.5},
        linewidths=0.35, linecolor="white",
        cbar_kws={"label": "Mean Flanking Gene Identity (SCI)"},
        mask=np.zeros_like(mat, dtype=bool),   # show all cells
    )
    ax.set_title(
        f"Pairwise locus synteny conservation — {gene_name}\n"
        f"(cell values = mean flank-gene identity; NaN = no shared syntenic links)",
        fontsize=10)
    ax.tick_params(axis="x", rotation=45, labelsize=6.5)
    ax.tick_params(axis="y", rotation=0,  labelsize=6.5)
    plt.tight_layout()
    fig.savefig(outpath, format="svg", bbox_inches="tight")
    plt.close()
    print(f"  Saved: {outpath}")

# ─────────────────────────────────────────────────────────────────
# 10. CONSOLE SUMMARY
# ─────────────────────────────────────────────────────────────────

def print_summary(gene_name, n_loci, n_pairs, stats_df,
                  sci_overall, sci_core, core_groups,
                  entropy, f_stats, core_threshold, strat_sci=None):
    W = 68
    print("\n" + "=" * W)
    print(f"  SYNTENY CONSERVATION REPORT — {gene_name}")
    print("=" * W)
    print(f"  Loci analysed          : {n_loci}")
    print(f"  Locus pairs            : {int(n_pairs)}")
    print(f"  Unique homology groups : {len(stats_df)}")
    print(f"  Core threshold         : ≥ {core_threshold:.0%} of pairs")
    print(f"  Core flank groups      : {len(core_groups)}")
    print()
    if f_stats:
        print(f"  ── Focal gene ({gene_name}) ──────────────────────────────")
        print(f"    Mean pairwise identity  : {f_stats['focal_mean_identity']:.4f}")
        print(f"    Median identity         : {f_stats['focal_median_identity']:.4f}")
        print(f"    SD                      : {f_stats['focal_std_identity']:.4f}")
        print()
    print(f"  ── Synteny Conservation Index (SCI) ──────────────────────")
    print(f"    SCI_overall (all flank links) : {sci_overall:.4f}")
    print(f"    SCI_core    (core groups only): {sci_core:.4f}")
    if strat_sci:
        wg = strat_sci['SCI_within_genus']
        bg = strat_sci['SCI_between_genus']
        print(f"    SCI_within_genus             : {wg:.4f}  (n={strat_sci['n_within_links']} links)")
        print(f"    SCI_between_genus            : {bg:.4f}  (n={strat_sci['n_between_links']} links)")
        if wg and bg:
            diff = wg - bg
            print(f"    Within − Between             : {diff:+.4f}")
    print()
    print(f"  ── Locus Compositional Entropy ───────────────────────────")
    print(f"    Shannon entropy : {entropy:.4f} bits")
    if   entropy > 4.0: interp = "Very high diversity — extensive locus rewiring"
    elif entropy > 3.0: interp = "High diversity — multiple distinct locus architectures"
    elif entropy > 1.5: interp = "Moderate diversity"
    else:               interp = "Low diversity — conserved locus composition"
    print(f"    Interpretation  : {interp}")
    print()
    print(f"  ── Core Flanking Groups (≥ {core_threshold:.0%} of pairs) ────────────────")
    core_df = stats_df[stats_df["clinker_group"].isin(core_groups)] \
                .sort_values("linkage_freq", ascending=False)
    for _, row in core_df.iterrows():
        flag = "[hypo]" if row["is_hypothetical"] else "[named]"
        print(f"    {row['linkage_freq']:.3f} freq | {row['mean_identity']:.4f} id "
              f"| {flag:7s} {row['gene_product']}")
    print()
    print(f"  ── All Groups (sorted by linkage frequency) ──────────────")
    print(stats_df[["clinker_group","gene_product","is_hypothetical",
                     "linkage_freq","mean_identity","std_identity","n_links"]]
          .to_string(index=False, float_format="{:.4f}".format))
    print("=" * W + "\n")

# ─────────────────────────────────────────────────────────────────
# MAIN
# ─────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="Quantitative synteny conservation scoring from Clinker JSON (v2)")
    parser.add_argument("--json",           required=True)
    parser.add_argument("--focal",          required=True,
                        help="Substring matching the focal gene product name")
    parser.add_argument("--gene-name",      default="gene",
                        help="Short gene name used in output filenames and plot titles")
    parser.add_argument("--window",         type=int,   default=5,
                        help="±N genes around focal to consider as flanking window")
    parser.add_argument("--core-threshold", type=float, default=0.25,
                        help="Min linkage_freq to classify a group as core flank")
    parser.add_argument("--metadata",       default=None,
                        help="Optional TSV/CSV: cluster_id and genus columns")
    parser.add_argument("--outdir",         default=".")
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    prefix = os.path.join(args.outdir, args.gene_name)

    # ── Load ─────────────────────────────────────────────────────
    print(f"\nLoading {args.json} …")
    data = load_data(args.json)

    (uid_to_info, uid_to_group, group_products,
     group_uids, cluster_order, locus_genes) = build_maps(data)

    # ── Genus assignment ─────────────────────────────────────────
    metadata  = load_metadata(args.metadata)
    genus_map = assign_genus(cluster_order, metadata)
    if metadata:
        genera_found = sorted(set(genus_map.values()) - {'Unknown'})
        print(f'  Genera assigned: {genera_found}')
    else:
        print('  No metadata provided — genus-stratified SCI skipped.')

    focal_groups = find_focal_groups(group_products, args.focal)
    focal_pos    = find_focal_positions(locus_genes, args.focal)

    print(f"  {len(cluster_order)} loci found")
    print(f"  Focal gene matched in {len(focal_pos)} loci  "
          f"(groups: {focal_groups})")

    # ── Compute ──────────────────────────────────────────────────
    flanking_groups          = get_flanking_groups(
        locus_genes, focal_pos, uid_to_group, focal_groups, args.window)
    flank_links, focal_links = parse_links_by_group(
        data, uid_to_info, uid_to_group, focal_groups)

    print(f"  {len(flank_links)} flank links | {len(focal_links)} focal-gene links")

    stats_df, n_pairs = group_linkage_stats(
        flank_links, group_products, cluster_order)
    sci_overall, sci_core, core_groups = compute_sci(
        flank_links, stats_df, args.core_threshold)
    strat_sci    = compute_stratified_sci(flank_links, genus_map)
    strat_freq_df, genera_list, genus_pairs, cross_pairs = \
        stratified_linkage_freq(flank_links, genus_map,
                               group_products, cluster_order) \
        if metadata else (None, [], {}, 0)
    pairwise_mat = pairwise_sci_matrix(flank_links, cluster_order)
    entropy      = locus_entropy(flanking_groups)
    f_stats      = focal_gene_stats(focal_links)

    # ── Report ───────────────────────────────────────────────────
    print_summary(args.gene_name, len(cluster_order), n_pairs,
                  stats_df, sci_overall, sci_core, core_groups,
                  entropy, f_stats, args.core_threshold, strat_sci)

    # ── Save CSVs ────────────────────────────────────────────────
    stats_df.to_csv(f"{prefix}_gene_linkage_stats.csv", index=False)
    pairwise_mat.to_csv(f"{prefix}_pairwise_SCI_matrix.csv")
    print(f"  Saved: {prefix}_gene_linkage_stats.csv")
    print(f"  Saved: {prefix}_pairwise_SCI_matrix.csv")
    if strat_freq_df is not None:
        strat_freq_df.to_csv(f"{prefix}_stratified_linkage_stats.csv", index=False)
        print(f"  Saved: {prefix}_stratified_linkage_stats.csv")

    # ── Save JSON summary ─────────────────────────────────────────
    core_df   = stats_df[stats_df["clinker_group"].isin(core_groups)]
    core_info = core_df[["clinker_group","gene_product","is_hypothetical",
                          "linkage_freq","mean_identity"]].to_dict(orient="records")
    summary = {
        "gene":                         args.gene_name,
        "n_loci":                       len(cluster_order),
        "n_locus_pairs":                int(n_pairs),
        "n_homology_groups":            len(stats_df),
        "core_threshold":               args.core_threshold,
        "n_core_flank_groups":          len(core_groups),
        "SCI_overall":                  round(sci_overall, 4),
        "SCI_core":                     round(sci_core, 4),
        "locus_entropy_bits":           round(entropy, 4),
        "focal_mean_identity":          round(f_stats.get("focal_mean_identity", 0), 4),
        "focal_std_identity":           round(f_stats.get("focal_std_identity", 0), 4),
        "focal_median_identity":        round(f_stats.get("focal_median_identity", 0), 4),
        "core_flanking_groups":         core_info,
        "SCI_within_genus":             strat_sci["SCI_within_genus"]  if strat_sci else None,
        "SCI_between_genus":            strat_sci["SCI_between_genus"] if strat_sci else None,
        "n_within_genus_links":         strat_sci["n_within_links"]    if strat_sci else None,
        "n_between_genus_links":        strat_sci["n_between_links"]   if strat_sci else None,
        "genera_present":               strat_sci["genera_present"]    if strat_sci else [],
    }
    with open(f"{prefix}_summary_metrics.json", "w") as fh:
        json.dump(summary, fh, indent=2)
    print(f"  Saved: {prefix}_summary_metrics.json")

    # ── Plots (SVG) ───────────────────────────────────────────────
    print("\nGenerating SVG plots …")
    plot_linkage_frequency(stats_df, args.core_threshold, args.gene_name,
                           f"{prefix}_linkage_frequency.svg")
    plot_identity_scatter(stats_df, args.core_threshold, args.gene_name,
                          f"{prefix}_identity_scatter.svg")
    plot_pairwise_heatmap(pairwise_mat, args.gene_name,
                          f"{prefix}_pairwise_SCI_heatmap.svg")
    if metadata:
        plot_genus_heatmap(pairwise_mat, genus_map, args.gene_name,
                           f"{prefix}_pairwise_SCI_genus.svg")
        plot_stratified_linkage(strat_freq_df, genera_list, args.gene_name,
                                args.core_threshold,
                                f"{prefix}_linkage_freq_stratified.svg")
        plot_sci_comparison(sci_overall, sci_core, strat_sci,
                            args.gene_name,
                            f"{prefix}_SCI_comparison.svg")
    print("\nDone.")


if __name__ == "__main__":
    main()
