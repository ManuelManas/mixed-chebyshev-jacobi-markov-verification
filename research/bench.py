"""Run the auxiliary bidiagonal scan. For Table 1 use comparison/compare.py --time."""
from pathlib import Path
import runpy
import sys

if __name__ == "__main__":
    folder = Path(__file__).resolve().parent / "jacobi"
    sys.path.insert(0, str(folder))
    runpy.run_path(str(folder / "bench.py"), run_name="__main__")
