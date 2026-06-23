"""
plot_metagenomics.py
Generates visualizations for the Three Rivers Metagenomics project.
Run this script once — it produces PNG images in a 'plots/' folder.
Then open index.html in your browser to view them with explanations.
"""

import os
import numpy as np
import matplotlib
matplotlib.use("Agg")                     # no GUI needed; save to files
import matplotlib.pyplot as plt
from scipy.cluster.hierarchy import linkage, dendrogram
from scipy.spatial.distance import squareform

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

# --- Alpha diversity metrics (richness & Simpson) --------------------------
rich = richness_map(all_maps)     # dict name -> int
simp = simpsons_map(all_maps)     # dict name -> float

# --- Parse sample names into season, location, replicate -------------------
names   = sorted(all_maps)
seasons = []                      # parallel list to 'names'
locations = []
for name in names:
    parts = name.split("_")
    seasons.append(parts[0])      # "Fall", "Winter", etc.
    locations.append(parts[1])    # "Allegheny", "Braddock", etc.

rich_vals = [rich[n] for n in names]
simp_vals = [simp[n] for n in names]

# --- Season & location order (fixed for consistency across plots) ----------
SEASON_ORDER   = ["Spring", "Summer", "Fall", "Winter"]
LOCATION_ORDER = ["Allegheny", "Braddock", "Control",
                  "Monongahela", "Neville", "Sharpsburg"]
SEASON_COLORS = {
    "Spring": "#4caf50", "Summer": "#ff9800",
    "Fall":   "#d32f2f", "Winter": "#2196f3",
}

# --- Beta diversity (Bray-Curtis matrix) -----------------------------------
sorted_names, bc_matrix = beta_diversity_matrix(all_maps, "Bray-Curtis")
bc_array = np.array(bc_matrix)   # 49x49 float array


# ---------------------------------------------------------------------------
# 2 — Helper: grouped data for box / bar plots
# ---------------------------------------------------------------------------
def group_by(values, categories, order):
    """Return a list of lists of values for each category in 'order'."""
    return [[v for v, c in zip(values, categories) if c == cat]
            for cat in order]


# ===========================================================================
#  PLOT 1  —  Richness box plot by season
# ===========================================================================
fig, ax = plt.subplots(figsize=(7, 5))
data_by_season = group_by(rich_vals, seasons, SEASON_ORDER)
bp = ax.boxplot(data_by_season, patch_artist=True)
for patch, season in zip(bp["boxes"], SEASON_ORDER):
    patch.set_facecolor(SEASON_COLORS[season])
    patch.set_alpha(0.6)
ax.set_xticklabels(SEASON_ORDER)
ax.set_ylabel("Richness (number of distinct species)")
ax.set_title("Richness by Season")
fig.tight_layout()
fig.savefig(f"{OUT_DIR}/01_richness_by_season.png", dpi=150)
plt.close(fig)


# ===========================================================================
#  PLOT 2  —  Richness box plot by location
# ===========================================================================
fig, ax = plt.subplots(figsize=(8, 5))
data_by_loc = group_by(rich_vals, locations, LOCATION_ORDER)
ax.boxplot(data_by_loc, patch_artist=False)
ax.set_xticklabels(LOCATION_ORDER, rotation=30)
ax.set_ylabel("Richness (number of distinct species)")
ax.set_title("Richness by Location")
fig.tight_layout()
fig.savefig(f"{OUT_DIR}/02_richness_by_location.png", dpi=150)
plt.close(fig)


# ===========================================================================
#  PLOT 3  —  Simpson's index box plot by season
# ===========================================================================
fig, ax = plt.subplots(figsize=(7, 5))
data_by_season_s = group_by(simp_vals, seasons, SEASON_ORDER)
bp = ax.boxplot(data_by_season_s, patch_artist=True)
for patch, season in zip(bp["boxes"], SEASON_ORDER):
    patch.set_facecolor(SEASON_COLORS[season])
    patch.set_alpha(0.6)
ax.set_xticklabels(SEASON_ORDER)
ax.set_ylabel("Simpson's Index (lower = more even)")
ax.set_title("Simpson's Index by Season")
fig.tight_layout()
fig.savefig(f"{OUT_DIR}/03_simpson_by_season.png", dpi=150)
plt.close(fig)


# ===========================================================================
#  PLOT 4  —  Simpson's index box plot by location
# ===========================================================================
fig, ax = plt.subplots(figsize=(8, 5))
data_by_loc_s = group_by(simp_vals, locations, LOCATION_ORDER)
ax.boxplot(data_by_loc_s, patch_artist=False)
ax.set_xticklabels(LOCATION_ORDER, rotation=30)
ax.set_ylabel("Simpson's Index (lower = more even)")
ax.set_title("Simpson's Index by Location")
fig.tight_layout()
fig.savefig(f"{OUT_DIR}/04_simpson_by_location.png", dpi=150)
plt.close(fig)


# ===========================================================================
#  PLOT 5  —  Richness vs Simpson scatter (colored by season)
# ===========================================================================
fig, ax = plt.subplots(figsize=(7, 5))
for season in SEASON_ORDER:
    mask = [s == season for s in seasons]
    xs = [rich_vals[i] for i, m in enumerate(mask) if m]
    ys = [simp_vals[i] for i, m in enumerate(mask) if m]
    ax.scatter(xs, ys, c=SEASON_COLORS[season], label=season,
               edgecolors="black", linewidth=0.5, s=60, alpha=0.85)
ax.set_xlabel("Richness")
ax.set_ylabel("Simpson's Index")
ax.set_title("Richness vs. Evenness (Simpson)")
ax.legend()
fig.tight_layout()
fig.savefig(f"{OUT_DIR}/05_richness_vs_simpson.png", dpi=150)
plt.close(fig)


# ===========================================================================
#  PLOT 6  —  PCoA (NMDS-style ordination) from Bray-Curtis matrix
#  Classic Principal Coordinate Analysis (a.k.a. metric MDS).
#  Step 1: square the distances  →  D2
#  Step 2: double-centre          →  B = -0.5 * J @ D2 @ J
#  Step 3: eigendecompose B        →  take the top 2 eigenvectors
#  Step 4: scale each eigenvector by sqrt(eigenvalue) to get coordinates
# ===========================================================================
def pcoa(dist_matrix):
    """Return (eigenvalues, coords_2d) from a square distance matrix."""
    n = dist_matrix.shape[0]
    D2 = dist_matrix ** 2
    # Centring matrix: J = I - 1/n * 1·1ᵀ
    J = np.eye(n) - np.ones((n, n)) / n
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
    # Coordinates = eigenvectors scaled by sqrt(eigenvalue)
    coords = eigvecs * np.sqrt(eigvals)
    return eigvals, coords[:, :2]

evals, pcoa_coords = pcoa(bc_array)

# Parse sorted_names for season/location (matches the order of bc_matrix)
sorted_seasons = [n.split("_")[0] for n in sorted_names]

fig, ax = plt.subplots(figsize=(8, 6))
for season in SEASON_ORDER:
    mask = [s == season for s in sorted_seasons]
    xs = pcoa_coords[mask, 0]
    ys = pcoa_coords[mask, 1]
    ax.scatter(xs, ys, c=SEASON_COLORS[season], label=season,
               edgecolors="black", linewidth=0.5, s=80, alpha=0.9)
ax.set_xlabel(f"PCo 1  ({evals[0] / evals.sum() * 100:.1f}%)")
ax.set_ylabel(f"PCo 2  ({evals[1] / evals.sum() * 100:.1f}%)")
ax.set_title("PCoA of Bray-Curtis Distances (colored by season)")
ax.legend()
fig.tight_layout()
fig.savefig(f"{OUT_DIR}/06_pcoa_by_season.png", dpi=150)
plt.close(fig)


# ===========================================================================
#  PLOT 7  —  Clustered heatmap of the Bray-Curtis distance matrix
# ===========================================================================
# Use scipy's linkage to produce a dendrogram ordering, then reorder.
condensed = squareform(bc_array)                  # flatten upper triangle
Z = linkage(condensed, method="average")          # hierarchical clustering
dn = dendrogram(Z, no_plot=True)                  # get the leaf order
order = dn["leaves"]                              # optimal ordering
ordered_matrix = bc_array[np.ix_(order, order)]   # reorder rows & cols
ordered_labels = [sorted_names[i] for i in order]

fig, ax = plt.subplots(figsize=(11, 9))
im = ax.imshow(ordered_matrix, cmap="YlOrRd", aspect="auto", vmin=0, vmax=1)
# Label every Nth tick so they're readable
step = max(1, len(ordered_labels) // 25)
ax.set_xticks(range(0, len(ordered_labels), step))
ax.set_yticks(range(0, len(ordered_labels), step))
ax.set_xticklabels([ordered_labels[i] for i in range(0, len(ordered_labels), step)],
                    rotation=90, fontsize=6)
ax.set_yticklabels([ordered_labels[i] for i in range(0, len(ordered_labels), step)],
                    fontsize=6)
cbar = fig.colorbar(im, ax=ax, shrink=0.8)
cbar.set_label("Bray-Curtis Distance")
ax.set_title("Clustered Heatmap — Bray-Curtis Distances")
fig.tight_layout()
fig.savefig(f"{OUT_DIR}/07_clustered_heatmap.png", dpi=150)
plt.close(fig)

print(f"All 7 plots saved to '{OUT_DIR}/'")
print(f"Open index.html to view them with explanations.")
