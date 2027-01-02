"""Reproduce the timing experiment of Table 1 with the Jacobi programs."""
from pathlib import Path
import runpy
import sys

if __name__ == "__main__":
    folder = Path(__file__).resolve().parent / "jacobi"
    sys.path.insert(0, str(folder))
    runpy.run_path(str(folder / "bench.py"), run_name="__main__")
