"""
Tests for p04_beta_diversity.py — pairwise distance matrix computation.
"""
import pytest
from p04_beta_diversity import beta_diversity_matrix


class TestBetaDiversityMatrix:
    def test_three_samples_jaccard(self, three_sample_maps):
        names, matrix = beta_diversity_matrix(three_sample_maps, "Jaccard")
        assert names == ["S1", "S2", "S3"]
        assert len(matrix) == 3
        assert all(len(row) == 3 for row in matrix)
        assert matrix[0][0] == 0.0
        assert matrix[1][1] == 0.0
        assert matrix[2][2] == 0.0
        assert matrix[0][1] == matrix[1][0]
        assert matrix[0][2] == matrix[2][0]
        assert matrix[1][2] == matrix[2][1]

    def test_three_samples_bray_curtis(self, three_sample_maps):
        names, matrix = beta_diversity_matrix(three_sample_maps, "Bray-Curtis")
        assert names == ["S1", "S2", "S3"]
        assert matrix[0][0] == 0.0
        assert matrix[0][1] == matrix[1][0]

    def test_identical_samples_braycurtis(self):
        all_maps = {"S1": {"A": 10, "B": 20}, "S2": {"A": 10, "B": 20}}
        _, matrix = beta_diversity_matrix(all_maps, "Bray-Curtis")
        assert matrix[0][1] == 0.0

    def test_jaccard_different_abundance(self):
        all_maps = {"S1": {"A": 5}, "S2": {"A": 100}}
        _, matrix = beta_diversity_matrix(all_maps, "Jaccard")
        assert matrix[0][1] == pytest.approx(0.95)

    def test_disjoint_samples(self):
        all_maps = {"S1": {"A": 10}, "S2": {"B": 20}}
        _, mj = beta_diversity_matrix(all_maps, "Jaccard")
        _, mb = beta_diversity_matrix(all_maps, "Bray-Curtis")
        assert mj[0][1] == 1.0
        assert mb[0][1] == 1.0

    def test_names_sorted(self):
        all_maps = {"C": {"A": 1}, "A": {"B": 2}, "B": {"C": 3}}
        names, _ = beta_diversity_matrix(all_maps, "Jaccard")
        assert names == ["A", "B", "C"]

    def test_two_samples_shape(self):
        all_maps = {"S1": {"A": 10}, "S2": {"B": 20}}
        names, matrix = beta_diversity_matrix(all_maps, "Bray-Curtis")
        assert names == ["S1", "S2"]
        assert len(matrix) == 2
