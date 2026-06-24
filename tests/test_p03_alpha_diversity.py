"""
Tests for p03_alpha_diversity.py — richness & Simpson's index per sample.
"""
import pytest
from p03_alpha_diversity import richness_map, simpsons_map


class TestRichnessMap:
    def test_empty_input(self):
        assert richness_map({}) == {}

    def test_single_sample(self):
        all_maps = {"Sample1": {"A": 5, "B": 3}}
        assert richness_map(all_maps) == {"Sample1": 2}

    def test_multiple_samples(self):
        all_maps = {
            "S1": {"A": 5, "B": 3, "C": 1},
            "S2": {"X": 1},
            "S3": {"A": 0, "B": 0},
        }
        assert richness_map(all_maps) == {"S1": 3, "S2": 1, "S3": 0}

    def test_preserves_sample_names(self):
        all_maps = {"Spring_A": {"seq1": 10}, "Fall_B": {"seq2": 5}}
        result = richness_map(all_maps)
        assert set(result.keys()) == {"Spring_A", "Fall_B"}


class TestSimpsonsMap:
    def test_empty_input(self):
        assert simpsons_map({}) == {}

    def test_single_sample(self):
        all_maps = {"Sample1": {"A": 5, "B": 5}}
        assert simpsons_map(all_maps) == {"Sample1": 0.5}

    def test_multiple_samples(self):
        all_maps = {
            "S1": {"A": 10},
            "S2": {"A": 5, "B": 5},
        }
        result = simpsons_map(all_maps)
        assert result["S1"] == 1.0
        assert result["S2"] == 0.5

    def test_raises_on_empty_freq_map(self):
        with pytest.raises(ValueError):
            simpsons_map({"Bad": {}})

    def test_preserves_sample_names(self):
        all_maps = {"Spring_A": {"seq1": 10}, "Fall_B": {"seq2": 5}}
        result = simpsons_map(all_maps)
        assert set(result.keys()) == {"Spring_A", "Fall_B"}
