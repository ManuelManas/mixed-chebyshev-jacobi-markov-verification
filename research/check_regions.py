"""Reconstruct Table 3 and compare its entries with Tables.tex.

Run python3 -B research/check_regions.py [tables/Tables.tex].
The --table option prints the regenerated rows for the LaTeX source.
Python 3.9+ with only the standard library and local_rows.py.
"""
from fractions import Fraction as Q
from math import prod
from pathlib import Path
import sys

import local_rows as lr


def regions():
    # r is N in I, and the representative of N modulo 6 in A and B.
    for sigma in (0, -3):
        for r in range(3):
            yield "I", sigma, r, lambda u, t, r=r: (r, 1 + u)
    for sigma in (0, -3):
        for r in range(3, 9):
            yield "A", sigma, r, lambda u, t, r=r: (r + 6*t, 1 + 2*t + u)
    for r in range(3, 6):
        yield "B", -3, r, lambda u, t, r=r: (r + 6*(1 + u), 2*(1 + u))


def cleared(n, H, sigma):
    # Use direct rational rows. Form all common denominators independently.
    a, b = (0, Q(1, 2)), (H, 2*H)
    x = (H + Q(1, 3), H + Q(2, 3), Q(sigma, 6))
    first, values = lr.row(a, b, x, n)
    w = min(3, n) + 2
    assert first == max(n - 3, 0) and len(values) == w + 1
    assert sum(values) == 1
    multiplier = prod(
        6 * (1 + x[j % 3] + j//3 + b[(j+d) % 2] + (j+d)//2)
        for d in range(1, w+1)
        for j in range(first, first+w-d+1)
    )
    assert multiplier > 0
    scaled = [v*multiplier for v in values]
    assert all(v.denominator == 1 for v in scaled)
    if n >= 3:
        assert (scaled[0] < 0) == (sigma == -3 and n == 3*H+5)
        assert scaled[0] != 0
    return tuple(map(int, scaled[int(n >= 3):]))


def coefficients(values):
    out = []
    while values:
        out.append(values[0])
        values = [b-a for a, b in zip(values, values[1:])]
    return out


def check_region(code, sigma, r, region):
    polynomials = lr._family_polynomials(region, sigma)
    w = len(polynomials) - 1
    D = w*(w+1)//2
    selected = polynomials[int(code != "I"):]
    width = D+1 if code == "A" else 1
    grid = [[cleared(*region(u, t), sigma) for t in range(width)]
            for u in range(D+1)]
    assert len(selected) == len(grid[0][0])
    mono, newton, constants = [], [], []
    for k, f in enumerate(selected):
        assert f[0, 0] > 0
        constants.append(f[0, 0])
        for (i, j), c in f.items():
            assert i+j <= D and j < width and c >= 0
            if c:
                mono.append(c)
        # Equality on the tensor grid proves equality of the polynomials.
        by_u = []
        for u, values in enumerate(grid):
            for t, vector in enumerate(values):
                assert sum(v*u**i*t**j for (i, j), v in f.items()) == vector[k]
            by_u.append(coefficients([v[k] for v in values]))
        for j, differences in enumerate(zip(*by_u)):
            for i, c in enumerate(coefficients(differences)):
                assert c >= 0 and (i+j <= D or c == 0)
                if c:
                    newton.append(c)
    assert len(mono) == len(newton)
    return code, sigma, r, D, len(selected), len(mono), min(constants)


def render(result):
    code, *numbers = result
    return r"\mathrm{" + code + "}&" + "&".join(map(str, numbers)) + r"\\"


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    args = sys.argv[1:]
    rows = [check_region(*case) for case in regions()]
    if args == ["--table"]:
        for row in rows:
            print(render(row))
        return
    if len(args) > 1:
        sys.exit(__doc__)
    if args:
        path = Path(args[0])
    else:
        root = Path(__file__).resolve().parent.parent
        paths = list(root.glob("tables/Tables.tex"))
        if len(paths) != 1:
            sys.exit("Specify the TeX file containing Table 3")
        path = paths[0]
    source = path.read_text(encoding="utf-8")
    start, stop = "% BEGIN REGION COUNTS", "% END REGION COUNTS"
    if source.count(start) != 1 or source.count(stop) != 1:
        raise ValueError("Missing or repeated table boundaries")
    table = source.split(start, 1)[1].split(stop, 1)[0].strip()
    if [line.strip() for line in table.splitlines()] != [render(row) for row in rows]:
        raise ValueError("Table 3 disagrees with the exact expansions")
    for group in ("I", "A", "B"):
        data = [row for row in rows if row[0] == group]
        print(group, sum(v[4] for v in data), "polynomials,", sum(v[5] for v in data),
              "positive coefficients in each basis")
    assert len(rows) == 21
    assert sum(v[4] for v in rows) == 99 and sum(v[5] for v in rows) == 8536
    print("All 21 rows of Table 3 verified. In both bases: 99 positive constants,",
          "8536 positive coefficients, none negative.")


if __name__ == "__main__":
    main()
