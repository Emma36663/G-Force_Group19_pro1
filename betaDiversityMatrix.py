from helperFunctions import jaccard_distance, bray_curtis_distance


def beta_diversity_matrix(all_maps: dict[str, dict[str, int]], distance_metric: str) -> tuple[list[str], list[list[float]]]:
    """
    Multiple Beta Diversity Problem.

    Takes a map of frequency maps along with a distance metric ("Bray-Curtis"
    or "Jaccard") and returns a sorted list of the sample names, along with a
    distance matrix whose (i, j) entry is the distance between sample i and
    sample j using the chosen metric.

    Parameters:
    - all_maps: dict[str, dict[str, int]]
    - distance_metric: str ("Bray-Curtis" or "Jaccard")

    Returns:
    - tuple[list[str], list[list[float]]]: sorted sample names and distance matrix
    """
    names = sorted(all_maps.keys())
    n = len(names)

    # Initialize an n x n matrix of zeros
    matrix: list[list[float]] = [[0.0] * n for _ in range(n)]

    # Choose the distance function based on the metric name
    if distance_metric == "Bray-Curtis":
        distance_fn = bray_curtis_distance
    else:
        distance_fn = jaccard_distance

    # Compute pairwise distances (only for i < j, fill symmetrically)
    for i in range(n):
        for j in range(i + 1, n):
            name_i = names[i]
            name_j = names[j]
            dist = distance_fn(all_maps[name_i], all_maps[name_j])
            matrix[i][j] = dist
            matrix[j][i] = dist

    return names, matrix
