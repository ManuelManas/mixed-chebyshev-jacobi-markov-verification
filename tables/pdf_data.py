"""Build the inputs for Tables.tex from the checked CSV files, without third-party packages."""
from collections import Counter
import csv
from fractions import Fraction
from itertools import permutations
from pathlib import Path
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
    data = read("../research/moments/permutaciones_33.csv")
    alpha = ("3/4", "-1/2", "5/4")
    beta = ("5/4", "3/2", "0")
    def key(values, field):
        return "".join(str(values.index(v) + 1) for v in field.split())
    def mark(p, t):
        if Fraction(t) > 0 and Fraction(p) > 0:
            return r"\textcolor{greenink}{\mathbf{B}}"
        if Fraction(p) > 0 and Fraction(t) < 0:
            return r"\textcolor{blue}{\mathbf{P}}"
        assert Fraction(t) < 0 and Fraction(p) < 0
        return r"\textcolor{muted}{\text{--}}"
    codes = ["".join(u) for u in permutations("123")]
    matrix = {(key(alpha,x[0]), key(beta,x[1])): mark(x[4],x[5]) for x in data}
    assert sorted(Counter(matrix.values()).values()) == [4,12,20]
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
    text.append(table("Timings", [["10^{"+x[0].split("^")[1]+"}"]+
                [c if c != "NA" else r"\text{---}" for c in x[1:]] for x in read("table_1.csv")]))
    text.append(table("DirectTimes", [row[:2] + [frac(row[2])] + row[3:]
                 for row in read("table_2.csv")]))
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
