"""
plot_beta_diversity.py
Generates PCoA ordination plots for both Jaccard and Bray-Curtis
distance metrics, allowing comparison of how presence/absence (Jaccard)
vs. abundance-weighted (Bray-Curtis) beta diversity cluster the samples.
"""

import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import io_python
from betaDiversityMatrix import beta_diversity_matrix

# ---------------------------------------------------------------------------
# 1 — Load data
# ---------------------------------------------------------------------------
DATA_DIR = "Data/2019_Samples"
OUT_DIR  = "plots"
os.makedirs(OUT_DIR, exist_ok=True)

all_maps = io_python.read_samples_from_directory(DATA_DIR)

# Season order and colors (consistent with existing plots)
SEASON_ORDER   = ["Spring", "Summer", "Fall", "Winter"]
SEASON_COLORS = {
    "Spring": "#4caf50", "Summer": "#ff9800",
    "Fall":   "#d32f2f", "Winter": "#2196f3",
}

# Compute both distance matrices
jaccard_names, jaccard_matrix = beta_diversity_matrix(all_maps, "Jaccard")
bc_names, bc_matrix = beta_diversity_matrix(all_maps, "Bray-Curtis")

jaccard_array = np.array(jaccard_matrix)
bc_array      = np.array(bc_matrix)

# Parse season for each sample in the sorted order
jaccard_seasons = [n.split("_")[0] for n in jaccard_names]
bc_seasons      = [n.split("_")[0] for n in bc_names]


# ---------------------------------------------------------------------------
# 2 — PCoA function (classical MDS)
# ---------------------------------------------------------------------------
def pcoa(dist_matrix):
    """Return (eigenvalues, coords_2d) from a square distance matrix."""
    n = dist_matrix.shape[0]
    D2 = dist_matrix ** 2
    J = np.eye(n) - np.ones((n, n)) / n          # centring matrix
    B = -0.5 * J @ D2 @ J
    eigvals, eigvecs = np.linalg.eigh(B)
    # Sort descending
    idx = np.argsort(eigvals)[::-1]
    eigvals = eigvals[idx]
    eigvecs = eigvecs[:, idx]
    # Keep only positive eigenvalues
    pos = eigvals > 1e-10
    eigvals = eigvals[pos]
    eigvecs = eigvecs[:, pos]
    coords = eigvecs * np.sqrt(eigvals)
    return eigvals, coords[:, :2]


# ---------------------------------------------------------------------------
# 3 — Helper: draw a PCoA plot
# ---------------------------------------------------------------------------
def draw_pcoa(ax, coords, evals, names, seasons, title):
    for season in SEASON_ORDER:
        mask = [s == season for s in seasons]
        xs = coords[mask, 0]
        ys = coords[mask, 1]
        ax.scatter(xs, ys, c=SEASON_COLORS[season], label=season,
                   edgecolors="black", linewidth=0.5, s=80, alpha=0.9)
    pc1_var = evals[0] / evals.sum() * 100
    pc2_var = evals[1] / evals.sum() * 100
    ax.set_xlabel(f"PCo 1  ({pc1_var:.1f}%)")
    ax.set_ylabel(f"PCo 2  ({pc2_var:.1f}%)")
    ax.set_title(title)
    ax.legend(fontsize=8)
    ax.set_aspect("equal", adjustable="datalim")


# ===========================================================================
# PLOT A  —  Jaccard PCoA (presence/absence based)
# ===========================================================================
j_evals, j_coords = pcoa(jaccard_array)

fig, ax = plt.subplots(figsize=(8, 6))
draw_pcoa(ax, j_coords, j_evals, jaccard_names, jaccard_seasons,
          "PCoA of Jaccard Distances\n(presence / absence)")
fig.tight_layout()
fig.savefig(f"{OUT_DIR}/jaccard_pcoa.png", dpi=150)
plt.close(fig)
print(f"Saved {OUT_DIR}/jaccard_pcoa.png")

# ===========================================================================
# PLOT B  —  Bray-Curtis PCoA (abundance-weighted)
# ===========================================================================
bc_evals, bc_coords = pcoa(bc_array)

fig, ax = plt.subplots(figsize=(8, 6))
draw_pcoa(ax, bc_coords, bc_evals, bc_names, bc_seasons,
          "PCoA of Bray-Curtis Distances\n(abundance-weighted)")
fig.tight_layout()
fig.savefig(f"{OUT_DIR}/bray_curtis_pcoa.png", dpi=150)
plt.close(fig)
print(f"Saved {OUT_DIR}/bray_curtis_pcoa.png")


# ===========================================================================
# BONUS — Side-by-side comparison figure
# ===========================================================================
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 7))

draw_pcoa(ax1, j_coords, j_evals, jaccard_names, jaccard_seasons,
          "Jaccard (presence / absence)")
draw_pcoa(ax2, bc_coords, bc_evals, bc_names, bc_seasons,
          "Bray-Curtis (abundance-weighted)")

fig.suptitle("Beta Diversity Comparison", fontsize=14, fontweight="bold")
fig.tight_layout()
fig.savefig(f"{OUT_DIR}/beta_diversity_comparison.png", dpi=150)
plt.close(fig)
print(f"Saved {OUT_DIR}/beta_diversity_comparison.png")
