"""
Tests for p02_diversity_metrics.py — core diversity math functions.
"""
import pytest
from p02_diversity_metrics import (
    richness, jaccard_distance, bray_curtis_distance,
    simpsons_index, sample_total, frequency_map,
    sum_of_minima, sum_of_maxima, max_2, min_2, average,
)


class TestRichness:
    def test_empty_map_returns_zero(self, empty_map):
        assert richness(empty_map) == 0

    def test_single_species_returns_one(self, single_species_map):
        assert richness(single_species_map) == 1

    def test_multiple_species_counts_correctly(self, two_species_map):
        assert richness(two_species_map) == 2

    def test_zero_values_not_counted(self, all_zero_map):
        assert richness(all_zero_map) == 0

    def test_negative_value_raises_error(self):
        with pytest.raises(ValueError, match="negative value"):
            richness({"a": -1})


class TestMaxMin:
    def test_max_first_larger(self):
        assert max_2(5, 3) == 5
    def test_max_second_larger(self):
        assert max_2(2, 7) == 7
    def test_max_equal(self):
        assert max_2(4, 4) == 4
    def test_min_first_smaller(self):
        assert min_2(3, 7) == 3
    def test_min_second_smaller(self):
        assert min_2(9, 1) == 1
    def test_min_equal(self):
        assert min_2(4, 4) == 4


class TestAverage:
    def test_positive_numbers(self):
        assert average(10.0, 20.0) == 15.0
    def test_with_zero(self):
        assert average(0.0, 10.0) == 5.0
    def test_floats(self):
        assert average(1.5, 2.5) == 2.0


class TestSampleTotal:
    def test_empty_map(self, empty_map):
        assert sample_total(empty_map) == 0
    def test_single_species(self, single_species_many):
        assert sample_total(single_species_many) == 100
    def test_two_species(self, two_species_map):
        assert sample_total(two_species_map) == 16


class TestFrequencyMap:
    def test_empty_list(self):
        assert frequency_map([]) == {}
    def test_single_pattern(self):
        assert frequency_map(["A"]) == {"A": 1}
    def test_duplicates(self):
        result = frequency_map(["A", "B", "A", "A", "B", "C"])
        assert result == {"A": 3, "B": 2, "C": 1}


class TestSumOfMinima:
    def test_partial_overlap(self, identical_map, overlap_map):
        assert sum_of_minima(identical_map, overlap_map) == 10

    def test_no_overlap_returns_zero(self, identical_map, disjoint_map):
        assert sum_of_minima(identical_map, disjoint_map) == 0

    def test_full_overlap(self, identical_map):
        assert sum_of_minima(identical_map, identical_map) == sum(identical_map.values())


class TestSumOfMaxima:
    def test_partial_overlap(self, identical_map, overlap_map):
        assert sum_of_maxima(identical_map, overlap_map) == 45

    def test_identical_maps(self, identical_map):
        assert sum_of_maxima(identical_map, identical_map) == sum(identical_map.values())

    def test_disjoint_maps(self, identical_map, disjoint_map):
        assert sum_of_maxima(identical_map, disjoint_map) == 43

    def test_empty_maps_raises_error(self, empty_map):
        with pytest.raises(ValueError, match="no species common"):
            sum_of_maxima(empty_map, empty_map)


class TestJaccardDistance:
    def test_identical_maps_returns_zero(self, identical_map):
        assert jaccard_distance(identical_map, identical_map) == 0.0

    def test_partial_overlap(self, identical_map, overlap_map):
        expected = 1 - 10 / 45
        assert jaccard_distance(identical_map, overlap_map) == pytest.approx(expected)

    def test_disjoint_maps_returns_one(self, identical_map, disjoint_map):
        assert jaccard_distance(identical_map, disjoint_map) == 1.0

    def test_empty_vs_nonempty_returns_one(self, empty_map, two_species_map):
        assert jaccard_distance(empty_map, two_species_map) == 1.0


class TestBrayCurtisDistance:
    def test_identical_maps_returns_zero(self, identical_map):
        assert bray_curtis_distance(identical_map, identical_map) == 0.0

    def test_disjoint_maps_returns_one(self, identical_map, disjoint_map):
        assert bray_curtis_distance(identical_map, disjoint_map) == 1.0

    def test_partial_overlap(self, identical_map, overlap_map):
        expected = 1 - 10 / ((30 + 25) / 2)
        assert bray_curtis_distance(identical_map, overlap_map) == pytest.approx(expected)

    def test_empty_map_raises_error(self, empty_map, identical_map):
        with pytest.raises(ValueError):
            bray_curtis_distance(empty_map, identical_map)

    def test_all_zeros_raises_error(self, all_zero_map, identical_map):
        with pytest.raises(ValueError):
            bray_curtis_distance(all_zero_map, identical_map)


class TestSimpsonsIndex:
    def test_single_species_returns_one(self, single_species_many):
        assert simpsons_index(single_species_many) == 1.0

    def test_even_distribution(self, two_species_even):
        assert simpsons_index(two_species_even) == 0.5

    def test_uneven_distribution(self, two_species_map):
        expected = (10/16)**2 + (6/16)**2
        assert simpsons_index(two_species_map) == pytest.approx(expected)

    def test_empty_map_raises_error(self, empty_map):
        with pytest.raises(ValueError, match="Empty frequency map"):
            simpsons_index(empty_map)

    def test_all_zeros_raises_error(self, all_zero_map):
        with pytest.raises(ValueError, match="Empty frequency map"):
            simpsons_index(all_zero_map)
