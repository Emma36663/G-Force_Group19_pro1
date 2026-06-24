"""
Tests for p05_visualization.py — helper functions and integration.
"""
import numpy as np
import pytest
from p05_visualization import group_by, SEASON_ORDER, SEASON_COLORS, OUT_DIR


class TestGroupBy:
    def test_basic(self):
        result = group_by([1, 2, 3, 4], ["A", "B", "A", "B"], ["A", "B"])
        assert result == [[1, 3], [2, 4]]

    def test_single_category(self):
        result = group_by([10, 20, 30], ["X", "X", "X"], ["X"])
        assert result == [[10, 20, 30]]

    def test_category_not_present(self):
        result = group_by([1, 2], ["A", "A"], ["A", "B"])
        assert result == [[1, 2], []]

    def test_empty(self):
        assert group_by([], [], []) == []

    def test_order_matters(self):
        result = group_by([10, 20, 30], ["Z", "A", "Z"], ["A", "Z"])
        assert result == [[20], [10, 30]]

    def test_season_pattern(self):
        result = group_by(
            [0.5, 0.3, 0.7, 0.4, 0.6, 0.2],
            ["Spring", "Spring", "Summer", "Summer", "Fall", "Winter"],
            ["Spring", "Summer", "Fall", "Winter"],
        )
        assert result == [[0.5, 0.3], [0.7, 0.4], [0.6], [0.2]]


class TestConstants:
    def test_season_order(self):
        assert SEASON_ORDER == ["Spring", "Summer", "Fall", "Winter"]

    def test_season_colors(self):
        for season in SEASON_ORDER:
            assert season in SEASON_COLORS
            assert SEASON_COLORS[season].startswith("#")

    def test_out_dir(self):
        assert OUT_DIR == "output"


class TestClusteredHeatmap:
    def test_creates_valid_output_file(self, tmp_path):
        from p05_visualization import clustered_heatmap
        import p05_visualization as pm

        dist = np.array([[0.0, 0.3, 0.8], [0.3, 0.0, 0.6], [0.8, 0.6, 0.0]])
        names = ["Sample_A", "Sample_B", "Sample_C"]

        original = pm.OUT_DIR
        pm.OUT_DIR = str(tmp_path)
        try:
            clustered_heatmap(dist, names, "Test Heatmap", "test.png")
            assert (tmp_path / "test.png").exists()
        finally:
            pm.OUT_DIR = original

    def test_no_crash_with_identical_samples(self, tmp_path):
        from p05_visualization import clustered_heatmap
        import p05_visualization as pm

        dist = np.zeros((3, 3))
        names = ["X", "Y", "Z"]

        original = pm.OUT_DIR
        pm.OUT_DIR = str(tmp_path)
        try:
            clustered_heatmap(dist, names, "Identical", "identical.png")
            assert (tmp_path / "identical.png").exists()
        finally:
            pm.OUT_DIR = original

    def test_no_crash_with_many_samples(self, tmp_path):
        from p05_visualization import clustered_heatmap
        import p05_visualization as pm

        n = 30
        rng = np.random.RandomState(42)
        dist = rng.rand(n, n)
        dist = (dist + dist.T) / 2
        np.fill_diagonal(dist, 0.0)
        names = [f"S{i:02d}" for i in range(n)]

        original = pm.OUT_DIR
        pm.OUT_DIR = str(tmp_path)
        try:
            clustered_heatmap(dist, names, "Large Heatmap", "large.png")
            assert (tmp_path / "large.png").exists()
        finally:
            pm.OUT_DIR = original


class TestModuleImport:
    def test_main_is_callable(self):
        from p05_visualization import main
        assert callable(main)
