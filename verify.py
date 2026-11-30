"""Reproduce the v21 checks with the reader's copy of the manuscript source."""

import argparse
import hashlib
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


SOURCE_NAME = "Jacobi_Mixed_PBF_2026-11-30_v21.tex"
SOURCE_SHA256 = "3c7cd634a17a53e9ac23689b5c76d182b8d829e6e70f7ca9b1f3f315e30a8c83"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manuscript", type=Path, help="path to the v21 TeX source")
    parser.add_argument("--results", type=Path, help="new directory for the individual suite logs")
    args = parser.parse_args()
    if sys.version_info < (3, 9):
        parser.error("The full suite requires Python 3.9 or later.")
    try:
        source = args.manuscript.read_bytes()
    except OSError as error:
        parser.error(str(error))
    digest = hashlib.sha256(source).hexdigest()
    if digest != SOURCE_SHA256:
        parser.error(f"Manuscript SHA-256 mismatch. Expected {SOURCE_SHA256}, got {digest}.")
    if args.results is not None and args.results.exists():
        parser.error("Choose a new directory for --results.")

    with tempfile.TemporaryDirectory(prefix="jacobi_v21_") as temporary:
        work = Path(temporary)
        research = work / "research"
        shutil.copytree(Path(__file__).resolve().parent / "research", research)
        (work / SOURCE_NAME).write_bytes(source)
        (research / "manuscript_under_test.tex").write_bytes(source)
        run = subprocess.run([sys.executable, "-B", str(research / "run_checks.py")], cwd=work)
        logs = research / "results"
        if args.results is not None and logs.is_dir():
            shutil.copytree(logs, args.results)
        if run.returncode:
            return run.returncode
        count = len(list(logs.glob("*.txt")))
        if count != 32:
            sys.exit(f"Expected 32 suite logs, found {count}.")
        print("All 32 verification suites passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
