"""
Shared fixtures for all tests.
"""
import os
import sys
import tempfile
import pytest

# Add the modules directory to sys.path so p01_...p05_ can be imported
PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MODULES_DIR = os.path.join(PROJECT_ROOT, "modules")
for d in [PROJECT_ROOT, MODULES_DIR]:
    if d not in sys.path:
        sys.path.insert(0, d)


# --- Synthetic frequency maps for testing ---

@pytest.fixture
def empty_map():
    return {}


@pytest.fixture
def single_species_map():
    return {"species_A": 1}


@pytest.fixture
def single_species_many():
    return {"species_A": 100}


@pytest.fixture
def two_species_map():
    return {"species_A": 10, "species_B": 6}


@pytest.fixture
def two_species_even():
    return {"species_A": 5, "species_B": 5}


@pytest.fixture
def identical_map():
    return {"species_A": 10, "species_B": 20}


@pytest.fixture
def overlap_map():
    return {"species_A": 10, "species_C": 15}


@pytest.fixture
def disjoint_map():
    return {"species_X": 5, "species_Y": 8}


@pytest.fixture
def all_zero_map():
    return {"species_A": 0, "species_B": 0}


@pytest.fixture
def three_sample_maps():
    return {
        "S1": {"A": 10, "B": 20, "C": 15},
        "S2": {"A": 12, "B": 18, "D": 5},
        "S3": {"X": 5, "Y": 10, "Z": 8},
    }


# --- Temporary directories for I/O testing ---

@pytest.fixture
def tmp_sample_dir():
    with tempfile.TemporaryDirectory() as dirpath:
        yield dirpath
