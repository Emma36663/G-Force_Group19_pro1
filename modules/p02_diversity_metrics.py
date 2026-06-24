"""
02 — 多样性指标 / Diversity Metrics
===================================
Core mathematical functions for alpha and beta diversity.
  - Richness:       how many different species are present
  - Simpson's Index: how evenly species are distributed (0 = even, 1 = dominated)
  - Jaccard distance:  presence/absence based
  - Bray-Curtis distance: abundance based
"""


def richness(sample: dict[str, int]) -> int:
    """
    Returns the richness of the frequency map — the number of keys
    corresponding to nonzero values.
    """
    c = 0
    for key in sample:
        val = sample[key]
        if val < 0:
            raise ValueError("Error: negative value in frequency map given to richness()")
        if val > 0:
            c += 1
    return c


def simpsons_index(sample: dict[str, int]) -> float:
    """
    Returns Simpson's index: the sum of (n/N)^2 where n is the count for a
    given species and N is the total number of individuals.
    Lower value = more even distribution.
    """
    total = sample_total(sample)
    simpson = 0.0

    if total == 0:
        raise ValueError("Error: Empty frequency map given to simpsons_index()!")

    for key in sample:
        val = sample[key]
        x = float(val) / float(total)
        simpson += x * x

    return simpson


def jaccard_distance(map1: dict[str, int], map2: dict[str, int]) -> float:
    """
    Returns the Jaccard distance between two frequency maps.
    Based on presence/absence — uses per-key minima and maxima of counts.
    Range: 0 (identical) to 1 (completely different).
    """
    c = sum_of_minima(map1, map2)
    t = sum_of_maxima(map1, map2)
    return 1 - (float(c) / float(t))


def bray_curtis_distance(map1: dict[str, int], map2: dict[str, int]) -> float:
    """
    Returns the Bray-Curtis distance between two frequency maps.
    Based on abundance — considers how many of each species are present.
    Range: 0 (identical) to 1 (completely different).
    """
    c = sum_of_minima(map1, map2)
    s1 = sample_total(map1)
    s2 = sample_total(map2)

    if s1 == 0 or s2 == 0:
        raise ValueError("Error: sample given to bray_curtis_distance() has no positive values.")

    av = average(float(s1), float(s2))
    return 1 - (float(c) / av)


# --- Utility functions ---

def sample_total(freq_map: dict[str, int]) -> int:
    """Returns the sum of all counts in a frequency map."""
    total = 0
    for key in freq_map:
        total += freq_map[key]
    return total


def frequency_map(patterns: list[str]) -> dict[str, int]:
    """Produces the frequency map of a collection of patterns."""
    freq_map: dict[str, int] = {}
    for pattern in patterns:
        freq_map[pattern] = freq_map.get(pattern, 0) + 1
    return freq_map


def sum_of_minima(map1: dict[str, int], map2: dict[str, int]) -> int:
    """
    Returns the sum of per-key minima across the intersection of two maps.
    Only keys present in BOTH maps are included.
    """
    c = 0
    for key in map1:
        if key in map2:
            c += min_2(map1[key], map2[key])
    return c


def sum_of_maxima(map1: dict[str, int], map2: dict[str, int]) -> int:
    """
    Returns the sum of per-key maxima across the union of two maps.
    All keys from both maps are included.
    """
    c = 0
    for key in map2:
        if key in map1:
            c += max_2(map1[key], map2[key])
        else:
            c += map2[key]
    for key in map1:
        if key not in map2:
            c += map1[key]
    if c == 0:
        raise ValueError("Error: no species common to two maps given to sum_of_maxima")
    return c


def max_2(n1: int, n2: int) -> int:
    """Returns the larger of two integers."""
    return n2 if n1 < n2 else n1


def min_2(n1: int, n2: int) -> int:
    """Returns the smaller of two integers."""
    return n1 if n1 < n2 else n2


def average(x: float, y: float) -> float:
    """Returns the average of two floats."""
    return (x + y) / 2.0
