"""Run all reproducibility checks offline. Use Python 3.9+ without -O."""
import argparse
import csv
import hashlib
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
RESEARCH = ROOT / "research"


def integrity():
    files = (ROOT / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines()
    for line in files:
        expected, name = line.split("  ", 1)
        path = ROOT / name
        if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise SystemExit("Missing or modified file: " + name)
    print("File checksums agree for all", len(files), "listed files.", flush=True)


def run(path, verbose, *args):
    print("Running", path.name, flush=True)
    command = [sys.executable, "-B", "-E", "-S", "-X", "utf8", str(path), *args]
    p = subprocess.run(command, cwd=path.parent, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, encoding="utf-8")
    if p.returncode:
        raise SystemExit(p.stdout or "Check failed in " + path.name)
    if verbose:
        print(p.stdout.strip())
    return p.stdout


def data(dir_name, name):
    return (RESEARCH / dir_name / name).read_text(encoding="utf-8").strip()


def main():
    if not __debug__ or sys.version_info < (3, 9):
        raise SystemExit("Use Python 3.9 or later with assertions enabled.")
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--verbose", action="store_true", help="print individual check logs")
    args.add_argument("--skip-digests", action="store_true",
                      help="run only the mathematical checks after local edits")
    opts = args.parse_args()
    if not opts.skip_digests:
        integrity()
    text = run(RESEARCH / "jacobi/run.py", True, *(["--verbose"] if opts.verbose else []))
    assert text.count("PASS ") == 16
    log = run(RESEARCH / "binomial/shifted_binomial.py", True)
    assert "All 28 polynomial certificates and 420 shifted determinants verified." in log
    run(RESEARCH / "comparison/compare.py", True)
    log = run(RESEARCH / "perturbation/check_shifts.py", opts.verbose)
    assert log.count("epsilon =") == 6
    print("The 24 initial diagonal entries of each upper factor passed in six cases.")
    log = run(RESEARCH / "pineiro/check_pineiro.py", opts.verbose)
    assert log.strip() == data("pineiro", "checks.txt")
    print("Arbitrary orders, zeros, parity and integer intervals passed.")
    log = run(RESEARCH / "dual/prueba_dual.py", opts.verbose)
    assert "458 sistemas 5796 filas 36445 entradas" in log
    print("Upper triangular elimination verified 36,445 entries in 5,796 rows.")
    log = run(RESEARCH / "dual/casos.py", opts.verbose)
    assert log.strip() == data("dual", "casos.txt")
    for item in ("orden_beta", "mellin"):
        log = run(RESEARCH / "moments" / (item + ".py"), opts.verbose)
        assert log.strip() == data("moments", item + ".txt")
    with tempfile.TemporaryDirectory() as temp:
        temp = Path(temp)
        for file in ("ejemplo_33.py", "orden_beta.py"):
            shutil.copyfile(RESEARCH / "moments" / file, temp / file)
        run(temp / "ejemplo_33.py", opts.verbose)
        def rows(path):
            with path.open(encoding="utf-8", newline="") as stream:
                return list(csv.reader(stream))
        csv_name = "permutaciones_33.csv"
        actual = rows(temp / csv_name)
        assert actual == rows(RESEARCH / "moments" / csv_name)
        assert len(actual) == 37
    run(ROOT / "tables/generate.py", True)
    run(ROOT / "tables/pdf_data.py", True)
    print("All checks passed, including Table 1 and the shifted binomial determinants. No timing run was required.")


if __name__ == "__main__":
    main()
