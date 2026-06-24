#!/usr/bin/env python3
"""
TDD Runner — Metagenomics
==========================
Phase 1: Run ALL tests. If any fail → stop, fix them first.
Phase 2: Run the full analysis pipeline and generate plots.

Usage:
    python setup/run.py              # Test → Generate plots
    python setup/run.py --test-only  # Test only, skip plot generation
    python setup/run.py -v           # Verbose test output
"""
import sys
import os

PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MODULES_DIR = os.path.join(PROJECT_ROOT, "modules")

# Add modules directory to path so imports work
os.chdir(PROJECT_ROOT)
sys.path.insert(0, PROJECT_ROOT)
sys.path.insert(0, MODULES_DIR)

import pytest

test_only = "--test-only" in sys.argv
pytest_args = [a for a in sys.argv[1:] if a != "--test-only"]

print("=" * 60)
print("  Metagenomics TDD Runner")
print("=" * 60)
print()

# ---- Phase 1: Run tests ----
print("[PHASE 1] Running all tests...")
print("-" * 40)

args = ["tests/", "-v"] + pytest_args
exit_code = pytest.main(args)

print()
if exit_code == pytest.ExitCode.OK:
    print("[PASS] All " + "tests passed!")
else:
    print(f"[FAIL] Tests failed with exit code {exit_code}.")
    print("=" * 60)
    print("  DEPLOYMENT BLOCKED: Fix failing tests before running.")
    print("=" * 60)
    sys.exit(exit_code)

if test_only:
    print("\n[SKIP] --test-only flag set. Skipping plot generation.")
    sys.exit(0)

# ---- Phase 2: Run pipeline ----
print()
print("[PHASE 2] Running full pipeline...")
print("-" * 40)

try:
    from p05_visualization import main
    main()
    print()
    print("=" * 60)
    print("  All tests passed. Plots generated successfully.")
    print("=" * 60)
except Exception as e:
    print(f"\n[ERROR] Pipeline failed: {e}")
    import traceback
    traceback.print_exc()
    sys.exit(1)
