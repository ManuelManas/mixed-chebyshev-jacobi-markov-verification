"""Recompute the nine certificate rows and compare with the accompanying TeX."""

import re
import subprocess
import sys
from pathlib import Path


def main():
    research = Path(__file__).resolve().parent
    files = sorted(research.parent.glob("tables/Tables.tex"))
    if len(sys.argv) > 2 or (len(sys.argv) == 1 and len(files) != 1):
        sys.exit("Usage: python3 check_certificate_tables.py [Tables.tex]")
    manuscript = Path(sys.argv[1]) if len(sys.argv) == 2 else files[0]
    reference = manuscript.read_text(encoding="utf-8")
    table_section = reference.split(r"\label{app:JP-p3-polynomial}", 1)[1]
    table_section = table_section.split(r"\subsection{", 1)[0]
    table_row = re.compile(r"^\s*H_[^\n]*?&(\d+)&(\d+)&(\d+)(?:\\\\)?\s*$", re.M)
    printed = [tuple(map(int, row)) for row in table_row.findall(table_section)]
    if len(printed) != 9:
        sys.exit(f"Expected nine certificate rows in the table source, found {len(printed)}")

    program = research / "positividad_certificados.py"
    result = subprocess.run([sys.executable, "-B", str(program)], check=True,
                            capture_output=True, text=True)
    calculated = []
    for row in result.stdout.splitlines():
        label, count, minimum, value = row.split()
        calculated.append((int(count), int(minimum), int(value)))
    if len(calculated) != len(printed):
        sys.exit("The number of independently calculated and printed rows differs.")
    print("row  nonzero coefficients  minimum  E")
    for index, (expected, observed) in enumerate(zip(printed, calculated), 1):
        if expected != observed or observed[1] <= 0:
            sys.exit(f"Row {index}: manuscript {expected}, computed {observed}")
        print(f"{index:3d}  {observed[0]:20d}  {observed[1]:7d}  {observed[2]}")
    print("All nine printed rows agree with the exact sparse expansions.")


if __name__ == "__main__":
    main()
