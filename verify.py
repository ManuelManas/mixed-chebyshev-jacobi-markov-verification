"""Run the complete set of reproducible checks. No network or third-party modules."""
import argparse
import os
from pathlib import Path
import subprocess
import sys

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manuscript", type=Path, help="optionally compare against the full paper TeX instead of bundled examples")
    args = parser.parse_args()
    if sys.version_info < (3, 9) or not __debug__:
        parser.error("Use Python 3.9 or later with assertions enabled.")
    env = os.environ.copy()
    env.pop("JACOBI_PAPER_SOURCE", None)
    if args.manuscript:
        if not args.manuscript.is_file():
            parser.error("The requested TeX file does not exist.")
        env["JACOBI_PAPER_SOURCE"] = str(args.manuscript.resolve())
    root = Path(__file__).resolve().parent
    subprocess.run([sys.executable, "-B", "research/run_checks.py"], cwd=root, env=env, check=True)

if __name__ == "__main__":
    main()
