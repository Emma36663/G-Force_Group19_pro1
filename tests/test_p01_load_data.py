"""
Tests for p01_load_data.py — file I/O for reading sample data.
"""
import os
import pytest
from p01_load_data import read_freq_map_from_file, read_samples_from_directory


class TestReadFreqMapFromFile:
    def test_empty_file(self, tmp_path):
        path = tmp_path / "empty.txt"
        path.write_text("")
        assert read_freq_map_from_file(str(path)) == {}

    def test_single_line_file(self, tmp_path):
        path = tmp_path / "single.txt"
        path.write_text("ATCG\n")
        assert read_freq_map_from_file(str(path)) == {"ATCG": 1}

    def test_file_with_duplicates(self, tmp_path):
        path = tmp_path / "dups.txt"
        path.write_text("ATCG\nGCTA\nATCG\nTTTT\nGCTA\n")
        result = read_freq_map_from_file(str(path))
        assert result == {"ATCG": 2, "GCTA": 2, "TTTT": 1}

    def test_strips_whitespace(self, tmp_path):
        path = tmp_path / "whitespace.txt"
        path.write_text("  ATCG  \n\tGCTA\t\n")
        result = read_freq_map_from_file(str(path))
        assert result == {"ATCG": 1, "GCTA": 1}

    def test_nonexistent_file_raises_error(self):
        with pytest.raises(FileNotFoundError):
            read_freq_map_from_file("/nonexistent/path/file.txt")


class TestReadSamplesFromDirectory:
    def test_empty_directory(self, tmp_sample_dir):
        assert read_samples_from_directory(tmp_sample_dir) == {}

    def test_single_sample_file(self, tmp_sample_dir):
        (os.path.join(tmp_sample_dir, "Sample_A.txt"))
        with open(os.path.join(tmp_sample_dir, "Sample_A.txt"), "w") as f:
            f.write("SEQ1\nSEQ2\nSEQ1\n")
        result = read_samples_from_directory(tmp_sample_dir)
        assert result["Sample_A"] == {"SEQ1": 2, "SEQ2": 1}

    def test_multiple_sample_files(self, tmp_sample_dir):
        with open(os.path.join(tmp_sample_dir, "X.txt"), "w") as f:
            f.write("A\nB\nA\n")
        with open(os.path.join(tmp_sample_dir, "Y.txt"), "w") as f:
            f.write("C\nD\nC\n")
        result = read_samples_from_directory(tmp_sample_dir)
        assert len(result) == 2
        assert result["X"] == {"A": 2, "B": 1}
        assert result["Y"] == {"C": 2, "D": 1}

    def test_ignores_non_txt_files(self, tmp_sample_dir):
        with open(os.path.join(tmp_sample_dir, "sample.txt"), "w") as f:
            f.write("X\n")
        with open(os.path.join(tmp_sample_dir, "notes.md"), "w") as f:
            f.write("not a sample")
        result = read_samples_from_directory(tmp_sample_dir)
        assert len(result) == 1

    def test_empty_lines_in_file(self, tmp_sample_dir):
        with open(os.path.join(tmp_sample_dir, "Sample.txt"), "w") as f:
            f.write("SEQ1\n\nSEQ2\n\nSEQ1\n")
        result = read_samples_from_directory(tmp_sample_dir)
        assert result["Sample"]["SEQ1"] == 2
        assert result["Sample"]["SEQ2"] == 1
