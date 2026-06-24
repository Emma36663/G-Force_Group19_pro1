"""
03 — Alpha 多样性 / Alpha Diversity
===================================
Computes alpha diversity (within-sample diversity) for all samples.
  - richness_map():  species count per sample
  - simpsons_map():  Simpson's index per sample (evenness)
"""
from p02_diversity_metrics import richness, simpsons_index


def richness_map(all_maps: dict[str, dict[str, int]]) -> dict[str, int]:
    """
    Takes a map of frequency maps and returns a map whose values are the
    richness of each sample.
    """
    result: dict[str, int] = {}
    for name, freq_map in all_maps.items():
        result[name] = richness(freq_map)
    return result


def simpsons_map(all_maps: dict[str, dict[str, int]]) -> dict[str, float]:
    """
    Takes a map of frequency maps and returns a map whose values are
    Simpson's index of each sample.
    """
    result: dict[str, float] = {}
    for name, freq_map in all_maps.items():
        result[name] = simpsons_index(freq_map)
    return result
