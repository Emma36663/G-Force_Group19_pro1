"""
05 — 可视化 & 主流程 / Visualization & Main Pipeline
=====================================================
Generates all plots:
  1. Bray-Curtis clustered heatmap
  2. Jaccard clustered heatmap
  3. UMAP ordination (Jaccard + Bray-Curtis side by side)
  4. Simpson's Index box plot by season

Also contains the main() entry point that orchestrates the full pipeline:
  Load → Alpha Diversity → Beta Diversity → Visualization
"""
import os
import warnings
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.cluster.hierarchy import linkage, dendrogram
from scipy.spatial.distance import squareform

warnings.filterwarnings("ignore", module="numba")

# --- Local modules ---
import p01_load_data
from p03_alpha_diversity import richness_map, simpsons_map
from p04_beta_diversity import beta_diversity_matrix

# --- Configuration ---
DATA_DIR = "data/2019_Samples"
OUT_DIR = "output"

SEASON_ORDER = ["Spring", "Summer", "Fall", "Winter"]
SEASON_COLORS = {
    "Spring": "#4caf50",
    "Summer": "#ff9800",
    "Fall":   "#d32f2f",
    "Winter": "#2196f3",
}


# =====================================================================
# Plotting Functions
# =====================================================================

def clustered_heatmap(dist_array, names, title, filename, cmap="YlOrRd"):
    """
    Creates a clustered heatmap from a distance matrix using
    hierarchical clustering (UPGMA / average linkage).

    Parameters:
    - dist_array: 2D numpy array of pairwise distances
    - names: list of sample names
    - title: plot title
    - filename: output filename (e.g. "01_heatmap.png")
    - cmap: matplotlib colormap name
    """
    condensed = squareform(dist_array)
    Z = linkage(condensed, method="average")
    dn = dendrogram(Z, no_plot=True)
    order = dn["leaves"]

    ordered = dist_array[np.ix_(order, order)]
    ordered_labels = [names[i] for i in order]

    fig, ax = plt.subplots(figsize=(11, 9))
    im = ax.imshow(ordered, cmap=cmap, aspect="auto", vmin=0, vmax=1)

    step = max(1, len(ordered_labels) // 25)
    ax.set_xticks(range(0, len(ordered_labels), step))
    ax.set_yticks(range(0, len(ordered_labels), step))
    ax.set_xticklabels(
        [ordered_labels[i] for i in range(0, len(ordered_labels), step)],
        rotation=90, fontsize=6,
    )
    ax.set_yticklabels(
        [ordered_labels[i] for i in range(0, len(ordered_labels), step)],
        fontsize=6,
    )

    cbar = fig.colorbar(im, ax=ax, shrink=0.8)
    cbar.set_label("Distance")

    ax.set_title(title)
    fig.tight_layout()
    os.makedirs(OUT_DIR, exist_ok=True)
    fig.savefig(f"{OUT_DIR}/{filename}", dpi=150)
    plt.close(fig)
    print(f"  -> Saved {OUT_DIR}/{filename}")


def draw_umap(ax, dist_matrix, names, seasons, richness_vals, title):
    """
    Fit a UMAP model on a precomputed distance matrix and draw the
    2D scatter plot. Points are colored by season and sized by richness.
    """
    import umap

    reducer = umap.UMAP(
        metric="precomputed", random_state=42, n_neighbors=10, min_dist=0.3,
    )
    embedding = reducer.fit_transform(dist_matrix)

    for season in SEASON_ORDER:
        mask = [s == season for s in seasons]
        xs = embedding[mask, 0]
        ys = embedding[mask, 1]
        sizes = [
            max(30, r * 1.5)
            for i, r in enumerate(richness_vals) if seasons[i] == season
        ]
        ax.scatter(
            xs, ys, c=SEASON_COLORS[season], label=season,
            edgecolors="black", linewidth=0.5, s=sizes, alpha=0.85,
        )

    ax.set_xlabel("UMAP 1")
    ax.set_ylabel("UMAP 2")
    ax.set_title(title, fontsize=11)
    ax.legend(fontsize=8)
    ax.set_aspect("equal", adjustable="datalim")


def group_by(values, categories, order):
    """
    Group values by their category, returned in the specified order.

    Example:
      group_by([1,2,3,4], ["A","B","A","B"], ["A","B"]) → [[1,3], [2,4]]
    """
    return [
        [v for v, c in zip(values, categories) if c == cat]
        for cat in order
    ]


# =====================================================================
# Main Pipeline
# =====================================================================

def main():
    """
    Full metagenomics analysis pipeline:
      Load data → Alpha diversity → Beta diversity → 4 plots
    """
    os.makedirs(OUT_DIR, exist_ok=True)

    # ---- Step 1: Load data ----
    print("[1/4] Loading samples...")
    all_maps = p01_load_data.read_samples_from_directory(DATA_DIR)
    print(f"      Loaded {len(all_maps)} samples.")

    # ---- Step 2: Alpha diversity ----
    print("[2/4] Computing alpha diversity...")
    rich = richness_map(all_maps)
    simp = simpsons_map(all_maps)

    names = sorted(all_maps)
    seasons = [n.split("_")[0] for n in names]
    rich_vals = [rich[n] for n in names]
    simp_vals = [simp[n] for n in names]

    # ---- Step 3: Beta diversity ----
    print("[3/4] Computing beta diversity matrices...")
    j_names, j_matrix = beta_diversity_matrix(all_maps, "Jaccard")
    b_names, b_matrix = beta_diversity_matrix(all_maps, "Bray-Curtis")

    j_array = np.array(j_matrix)
    b_array = np.array(b_matrix)

    j_seasons = [n.split("_")[0] for n in j_names]
    b_seasons = [n.split("_")[0] for n in b_names]
    j_rich = [rich[n] for n in j_names]
    b_rich = [rich[n] for n in b_names]

    # ---- Step 4: Generate plots ----
    print("[4/4] Generating plots...")

    # Plot 1: Bray-Curtis Heatmap
    clustered_heatmap(
        b_array, b_names,
        "Clustered Heatmap -- Bray-Curtis Distances",
        "01_braycurtis_heatmap.png",
    )

    # Plot 2: Jaccard Heatmap
    clustered_heatmap(
        j_array, j_names,
        "Clustered Heatmap -- Jaccard Distances",
        "02_jaccard_heatmap.png",
    )

    # Plot 3: UMAP side-by-side
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 7))
    draw_umap(
        ax1, j_array, j_names, j_seasons, j_rich,
        "UMAP -- Jaccard Distances\n(presence / absence)  dot size = richness",
    )
    draw_umap(
        ax2, b_array, b_names, b_seasons, b_rich,
        "UMAP -- Bray-Curtis Distances\n(abundance-weighted)  dot size = richness",
    )
    fig.suptitle("Beta Diversity -- UMAP Ordination", fontsize=14, fontweight="bold")
    fig.tight_layout()
    fig.savefig(f"{OUT_DIR}/03_umap.png", dpi=150)
    plt.close(fig)
    print(f"  -> Saved {OUT_DIR}/03_umap.png")

    # Plot 4: Simpson's Index by Season
    fig, ax = plt.subplots(figsize=(7, 5))
    data = group_by(simp_vals, seasons, SEASON_ORDER)
    bp = ax.boxplot(data, patch_artist=True)
    for patch, season in zip(bp["boxes"], SEASON_ORDER):
        patch.set_facecolor(SEASON_COLORS[season])
        patch.set_alpha(0.6)
    ax.set_xticklabels(SEASON_ORDER)
    ax.set_ylabel("Simpson's Index (lower = more even)")
    ax.set_title("Simpson's Index by Season")
    fig.tight_layout()
    fig.savefig(f"{OUT_DIR}/04_simpson_by_season.png", dpi=150)
    plt.close(fig)
    print(f"  -> Saved {OUT_DIR}/04_simpson_by_season.png")

    print(f"\n  All 4 plots saved to '{OUT_DIR}/'")


if __name__ == "__main__":
    main()
