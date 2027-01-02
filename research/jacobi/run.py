"""Run the Jacobi checks from any directory, using only Python 3.9+.

Use --verbose for the individual outputs and --time for a new auxiliary bidiagonal run.
The default verifies archived measurements and recomputes their mathematical
results. It does not update the files or compare elapsed times across systems.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import subprocess
import sys


HERE = Path(__file__).resolve().parent

# Start the longer independent checks first. Each runs in a fresh interpreter.
CHECKS = (
    "test_signs", "local_rows", "finite_band", "audit_rows", "audit_positivity",
    "check_regions", "check_exact_region", "check_connection", "check_eventual",
    "shifted_minors", "boundedness", "acotacion_independiente", "check_binomial",
    "check_lima_polynomials", "audit_returns", "check_benchmark",
)


def run(name):
    command = [sys.executable, "-B", "-E", "-S", "-X", "utf8", str(HERE / (name + ".py"))]
    if name in ("local_rows", "finite_band"):
        command.append("--check")
    result = subprocess.run(command, cwd=HERE, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, encoding="utf-8", errors="replace")
    if result.returncode:
        raise RuntimeError(f"{name} exited with status {result.returncode}\n{result.stdout}")
    return result.stdout


def main():
    if not __debug__ or sys.version_info < (3, 9):
        raise SystemExit("Use Python 3.9 or later with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verbose", action="store_true", help="show outputs of the individual checks")
    parser.add_argument("--time", action="store_true", help="repeat the auxiliary bidiagonal experiment after the checks")
    args = parser.parse_args()
    failures = []
    print(f"Running {len(CHECKS)} checks of Jacobi systems.", flush=True)
    with ThreadPoolExecutor(max_workers=3) as pool:
        tasks = {pool.submit(run, name): name for name in CHECKS}
        for task in as_completed(tasks):
            name = tasks[task]
            try:
                result = task.result()
            except Exception as error:
                failures.append(name)
                print("FAIL", name, error, flush=True)
            else:
                print("PASS", name, flush=True)
                if args.verbose:
                    print(result.rstrip(), flush=True)
    if failures:
        raise SystemExit("Failed checks: " + ", ".join(failures))
    print(f"All {len(CHECKS)} Jacobi checks passed.", flush=True)
    if args.time:
        print("Repeating the auxiliary bidiagonal experiment. The archived table remains unchanged.", flush=True)
        print(run("bench"), end="", flush=True)


if __name__ == "__main__":
    main()
