"""
plot_metagenomics.py
Generates heatmaps (Jaccard + Bray-Curtis) and UMAP ordination
for the Three Rivers Metagenomics project.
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

import io_python
from richnessMap import richness_map
from simpsonsMap import simpsons_map
from betaDiversityMatrix import beta_diversity_matrix

# ---------------------------------------------------------------------------
# 1 — Load & prepare data
# ---------------------------------------------------------------------------
DATA_DIR = "Data/2019_Samples"
OUT_DIR  = "plots"
os.makedirs(OUT_DIR, exist_ok=True)

all_maps = io_python.read_samples_from_directory(DATA_DIR)

# Alpha diversity (richness for UMAP marker size, Simpson for box plot)
rich = richness_map(all_maps)
simp = simpsons_map(all_maps)

names = sorted(all_maps)
seasons = [n.split("_")[0] for n in names]
rich_vals = [rich[n] for n in names]
simp_vals = [simp[n] for n in names]

# Season order & colors
SEASON_ORDER   = ["Spring", "Summer", "Fall", "Winter"]
SEASON_COLORS = {
    "Spring": "#4caf50", "Summer": "#ff9800",
    "Fall":   "#d32f2f", "Winter": "#2196f3",
}

# ---------------------------------------------------------------------------
# 2 — Beta diversity matrices (Jaccard + Bray-Curtis)
# ---------------------------------------------------------------------------
j_names, j_matrix = beta_diversity_matrix(all_maps, "Jaccard")
b_names, b_matrix = beta_diversity_matrix(all_maps, "Bray-Curtis")

j_array = np.array(j_matrix)
b_array = np.array(b_matrix)

# Parse seasons for sorted names
j_seasons = [n.split("_")[0] for n in j_names]
b_seasons = [n.split("_")[0] for n in b_names]

# Richness for each sample in sorted order
j_rich = [rich[n] for n in j_names]
b_rich = [rich[n] for n in b_names]


# ---------------------------------------------------------------------------
# 3 — Helper: clustered heatmap
# ---------------------------------------------------------------------------
def clustered_heatmap(dist_array, names, title, filename, cmap="YlOrRd"):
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
    ax.set_xticklabels([ordered_labels[i] for i in range(0, len(ordered_labels), step)],
                        rotation=90, fontsize=6)
    ax.set_yticklabels([ordered_labels[i] for i in range(0, len(ordered_labels), step)],
                        fontsize=6)
    cbar = fig.colorbar(im, ax=ax, shrink=0.8)
    cbar.set_label("Distance")
    ax.set_title(title)
    fig.tight_layout()
    fig.savefig(f"{OUT_DIR}/{filename}", dpi=150)
    plt.close(fig)
    print(f"Saved {OUT_DIR}/{filename}")


# =============================================================================
# PLOT 1 — Bray-Curtis Heatmap
# =============================================================================
clustered_heatmap(b_array, b_names,
                  "Clustered Heatmap — Bray-Curtis Distances",
                  "01_braycurtis_heatmap.png")

# =============================================================================
# PLOT 2 — Jaccard Heatmap
# =============================================================================
clustered_heatmap(j_array, j_names,
                  "Clustered Heatmap — Jaccard Distances",
                  "02_jaccard_heatmap.png")


# ---------------------------------------------------------------------------
# 4 — UMAP ordination
# ---------------------------------------------------------------------------
def draw_umap(ax, dist_matrix, names, seasons, richness_vals, title):
    """Fit UMAP on the distance matrix and draw the 2D embedding."""
    import umap
    reducer = umap.UMAP(metric="precomputed", random_state=42, n_neighbors=10,
                        min_dist=0.3)
    embedding = reducer.fit_transform(dist_matrix)

    for season in SEASON_ORDER:
        mask = [s == season for s in seasons]
        xs = embedding[mask, 0]
        ys = embedding[mask, 1]
        sizes = [max(30, r * 1.5) for i, r in enumerate(richness_vals) if seasons[i] == season]
        ax.scatter(xs, ys, c=SEASON_COLORS[season], label=season,
                   edgecolors="black", linewidth=0.5, s=sizes, alpha=0.85)
    ax.set_xlabel("UMAP 1")
    ax.set_ylabel("UMAP 2")
    ax.set_title(title, fontsize=11)
    ax.legend(fontsize=8)
    ax.set_aspect("equal", adjustable="datalim")


# =============================================================================
# PLOT 3 — UMAP: Jaccard + Bray-Curtis side by side
# =============================================================================
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 7))

draw_umap(ax1, j_array, j_names, j_seasons, j_rich,
          "UMAP — Jaccard Distances\n(presence / absence)  dot size = richness")
draw_umap(ax2, b_array, b_names, b_seasons, b_rich,
          "UMAP — Bray-Curtis Distances\n(abundance-weighted)  dot size = richness")

fig.suptitle("Beta Diversity — UMAP Ordination", fontsize=14, fontweight="bold")
fig.tight_layout()
fig.savefig(f"{OUT_DIR}/03_umap.png", dpi=150)
plt.close(fig)
print(f"Saved {OUT_DIR}/03_umap.png")

# =============================================================================
# PLOT 4 — Simpson's Index by Season
# =============================================================================
def group_by(values, categories, order):
    return [[v for v, c in zip(values, categories) if c == cat]
            for cat in order]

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
print(f"Saved {OUT_DIR}/04_simpson_by_season.png")

print(f"\nAll 4 plots saved to '{OUT_DIR}/'")
