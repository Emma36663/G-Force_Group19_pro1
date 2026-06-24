"""
04 — Beta 多样性 / Beta Diversity
==================================
Computes pairwise distance matrices between all samples using
either Jaccard (presence/absence) or Bray-Curtis (abundance) distance.
"""
from p02_diversity_metrics import jaccard_distance, bray_curtis_distance


def beta_diversity_matrix(
    all_maps: dict[str, dict[str, int]],
    distance_metric: str
) -> tuple[list[str], list[list[float]]]:
    """
    Takes a map of frequency maps along with a distance metric ("Bray-Curtis"
    or "Jaccard") and returns a sorted list of the sample names, along with a
    distance matrix whose (i, j) entry is the distance between sample i and
    sample j.

    Parameters:
    - all_maps: dict[str, dict[str, int]]
    - distance_metric: str ("Bray-Curtis" or "Jaccard")

    Returns:
    - tuple[list[str], list[list[float]]]: sorted sample names and distance matrix
    """
    names = sorted(all_maps.keys())
    n = len(names)

    matrix: list[list[float]] = [[0.0] * n for _ in range(n)]

    if distance_metric == "Bray-Curtis":
        distance_fn = bray_curtis_distance
    else:
        distance_fn = jaccard_distance

    for i in range(n):
        for j in range(i + 1, n):
            name_i = names[i]
            name_j = names[j]
            dist = distance_fn(all_maps[name_i], all_maps[name_j])
            matrix[i][j] = dist
            matrix[j][i] = dist

    return names, matrix
