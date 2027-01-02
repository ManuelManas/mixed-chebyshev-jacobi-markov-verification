"""Build the inputs for Tables.tex from the checked CSV files, without third-party packages."""
from collections import Counter
import csv
from fractions import Fraction
from itertools import permutations
from pathlib import Path
from math import lcm
from statistics import median
import json
import argparse

BASE = Path(__file__).resolve().parent

def read(name):
    with (BASE / name).open(encoding="utf-8", newline="") as handle:
        return list(csv.reader(handle))[1:]

def frac(entry):
    number = Fraction(entry)
    if number.denominator == 1:
        return str(number.numerator)
    return ("-" if number < 0 else "") + r"\tfrac{%d}{%d}" % (abs(number.numerator), number.denominator)

def table(name, rows):
    return r"\newcommand{\%s}{" % name + "%\n" + "".join(
        " & ".join(r"\(%s\)" % cell for cell in row) + r" \\" + "\n"
        for row in rows) + "}\n"

def dataset():
    text = [r"% Generated from the CSV tables by pdf_data.py." + "\n"]
    text.append(table("ParityRows", [[frac(v) for v in x[:5]] for x in read("parity.csv")]))
    data = read("example_3_8.csv")
    def mark(p, t):
        if Fraction(t) > 0 and Fraction(p) > 0:
            return r"\textcolor{greenink}{\mathbf{B}}"
        if Fraction(p) > 0 and Fraction(t) < 0:
            return r"\textcolor{blue}{\mathbf{P}}"
        assert Fraction(t) < 0 and Fraction(p) < 0
        return r"\textcolor{muted}{\text{--}}"
    codes = ["".join(u) for u in permutations("123")]
    matrix = {(x[0],x[1]): mark(x[7],x[8]) for x in data}
    assert len(data) == len(matrix) == 36
    assert Counter(matrix.values()) == {mark(1,1):4, mark(1,-1):12, mark(-1,-1):20}
    assert all(len(x[-1].split()) == int(x[2]) for x in data)
    original, = [x for x in data if x[:2] == ["123", "123"]]
    minima = [frac(v) for v in original[-1].split()]
    assert len(minima) == 5
    text.append(r"\newcommand{\OrderMinima}{" + r",\ ".join(minima) + "}\n")
    text.append(table("Orders", [[a] + [matrix[a,b] for b in codes] for a in codes]))
    text.append(table("Boundary", [[frac(c) for c in x] for x in read("example_3_9.csv")]))
    text.append(table("Exterior", [[x[0],x[1]+r",\ldots,"+x[2], x[3]] for x in read("example_3_6.csv")]))
    factors = {(x[0],x[1]):frac(x[2]) for x in read("factors.csv")}
    for label, code in (("Reverse","kappa_minus_1_reversed"),("First","U_1[2,2]"),
                        ("Second","U_2[2,2]"),("Lower","kappa_minus_1"),
                        ("UpperOne","kappa_plus_1"),("UpperTwo","kappa_plus_2"),
                        ("CornerOne","E_1"),("CornerTwo","E_2"),("CornerThree","E_3"),
                        ("CornerFour","E_4"),("NegativeMinor","C_minor_rows_123_cols_012"),
                        ("RelatedMinor","K_minor_rows_012_cols_123"),("Later","U_2[3,3]")):
        v, = [v for (k,c),v in factors.items() if c == code]
        text.append(r"\newcommand{\val%s}{%s}" % (label,v) + "\n")
    text.append(table("Terms", [[r"\mathrm{"+x[0]+"}"]+x[1:] for x in read("proposition_6_2.csv")]))
    coefficients = read("../research/jacobi/regions.csv")
    counts = Counter((s, r) for region, s, r, *_ in coefficients if region == "A")
    text.append(table("Residues", [[frac(str(Fraction(s, 6)))] +
                [counts[str(s), str(r)] for r in range(3, 9)] for s in (0, -3)]))
    first = [int(c) for region, s, r, j, u, t, c in coefficients
             if (region, s, r, j, t) == ("I", "0", "0", "2", "0")]
    assert first == [2808, 5220, 3204, 648]
    text.append(table("FirstPolynomial", [first]))
    text.append(table("DirectTimes", [row[:2] + [frac(row[2])] + row[3:]
                 for row in read("table_1.csv")]))
    recorded = read("../research/comparison/benchmark.csv")
    bounds = []
    calls = 0
    for q in (1, 2, 3):
        degree = (3 + q) * (4 + q) // 2
        period = lcm(3, q)
        upper = 3 + period * (degree + 1)
        cases = [v for v in recorded if int(v[0]) == q]
        assert all(int(v[5]) == min(upper, int(v[4])) for v in cases)
        count = sum(len(t) for v in cases for t in json.loads(v[-1]))
        calls += count
        bounds.append([q, period, degree, upper, len(cases), count])
    assert len(recorded) == 46 and calls == 620
    text.append(table("SampleBounds", bounds))
    chosen, = [v for v in recorded if v[:3] == ["2", "1000", "0"]]
    direct, interval = map(median, json.loads(chosen[-1]))
    ratio = f"{direct / interval:.1f}"
    assert ratio == "21.7"
    text.append(r"\newcommand{\TimeRatio}{" + ratio + "}\n")
    return "".join(text)

if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("--write",action="store_true",help="replace table_data.tex")
    target=BASE/"table_data.tex"
    value=dataset()
    if cmd.parse_args().write:
        target.write_text(value,encoding="utf-8")
    elif target.read_text(encoding="utf-8") != value:
        raise SystemExit("Data mismatch in table_data.tex")
    print("All typeset values match the CSV tables.")
