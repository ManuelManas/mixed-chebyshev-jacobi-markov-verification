"""Verify the complete coefficient table and the certificate for late failure.

Compare 99 exact polynomial expansions with the distributed CSV and with
the rational rows evaluated on a grid. Check the coefficient signs in the
monomial and Newton bases. No input files other than regions.csv.
"""
import csv
from fractions import Fraction as Q
from math import prod
from pathlib import Path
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


def monomials():
    """Expand the entries whose positivity is proved by coefficients."""
    count = terms = 0
    for code, sigma, r, region in regions():
        n, _ = region(0, 0)
        polys = lr._family_polynomials(region, sigma)
        for k, poly in enumerate(polys):
            if k == 0 and code != 'I':
                continue  # The outer subdiagonal has a separate sign proof.
            offset = k - min(3, n)
            count += 1
            if poly.get((0, 0), 0) <= 0:
                raise ValueError((code, sigma, r, offset, 'constant'))
            for (i, j), c in sorted(poly.items()):
                if c < 0:
                    raise ValueError((code, sigma, r, offset, i, j, c))
                if c:
                    terms += 1
                    yield code, sigma, r, offset, i, j, c
    if (count, terms) != (99, 8536):
        raise ValueError((count, terms))


def main():
    rows = [check_region(*case) for case in regions()]
    assert len(rows) == 21
    expected = {"I": (24, 180), "A": (60, 8116), "B": (15, 240)}
    for group, totals in expected.items():
        data = [v for v in rows if v[0] == group]
        assert (sum(v[4] for v in data), sum(v[5] for v in data)) == totals
        if group == "A":
            for sigma in (0, -3):
                assert [v[5] for v in data if v[1] == sigma] == [678, 676, 675, 678, 676, 675]
        print(group, totals[0], "polynomials,", totals[1], "positive coefficients per basis.")
    table = Path(__file__).with_name("regions.csv")
    with table.open(encoding="utf-8", newline="") as file:
        reader = csv.reader(file)
        assert next(reader) == "region sigma r column_offset u t coefficient".split()
        for i, record in enumerate(monomials(), 2):
            assert next(reader, None) == list(map(str, record)), ("regions.csv", i)
        assert next(reader, None) is None
    print("All 8536 coefficients verified. Each polynomial has a positive constant term.")


if __name__ == "__main__":
    main()
