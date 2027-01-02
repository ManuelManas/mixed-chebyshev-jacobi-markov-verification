"""Check eventual Jacobi band signs directly from rational step-line moments.

The recurrence is reconstructed without bidiagonal factors, using the
unit lower factor L of the moment matrix. The sample covers three full
cycles starting at the claimed cutoff in every case.
"""

from collections import Counter
from fractions import Fraction as F
from math import floor, prod


def reconstruct(a, b, alpha, rows):
    """Solve L T = shift_q(L) and L h = 1, with q extra rows for the shift."""
    p, q = len(alpha), len(a)
    size = rows + q
    # Divide each column by its positive, unshifted common Gamma quotient.
    moments = [[] for _ in range(size)]
    for column in range(size):
        v, i = divmod(column, p)
        value = F(1)
        for degree in range(v + (size - 1) // q + 1):
            s = 1 + alpha[i] + degree
            if degree >= v:
                start = q * (degree - v)
                for j in range(min(q, size - start)):
                    moments[start + j].append(value / (s + b[j]))
            value *= prod((s + x) / (s + y) for x, y in zip(a, b))

    lower = []
    for i, row in enumerate(moments):
        factors = []
        for k in range(i):
            multiplier = row[k] / moments[k][k]
            factors.append(multiplier)
            for j in range(k + 1, size):
                row[j] -= multiplier * moments[k][j]
        assert row[i] != 0, (a, b, alpha, i)
        lower.append(factors + [F(1)])

    h = []
    for row in lower:
        h.append(1 - sum(x * y for x, y in zip(row, h)))
    transition = []
    for i in range(rows):
        row = lower[i + q].copy()
        for k in range(i):
            for j, entry in enumerate(transition[k]):
                row[j] -= lower[i][k] * entry
        assert all(x == 0 for x in row[:max(0, i - p)])
        assert row[-1] == 1
        assert sum(x * y for x, y in zip(row, h)) == h[i]
        transition.append(row)
    return transition, h


def check(a, b, alpha, counts):
    a, b, alpha = [tuple(map(F, values)) for values in (a, b, alpha)]
    p, q = len(alpha), len(a)
    assert q == len(b) and q >= 2
    assert tuple(sorted(set(a))) == a and tuple(sorted(set(b))) == b
    assert all(x <= y for x, y in zip(a, b))
    assert a[0] > -1 and min(alpha) + a[0] > -1
    assert len({x % 1 for x in alpha}) == p
    assert all((x - y).denominator != 1 for x in a for y in b if x > y)

    K = max(0, floor(a[-1] - b[0]))
    M = floor(max(alpha) - min(alpha))
    cutoff = max(p * (M + 1), p + q * K - 1)
    totals = [sum(max(0, floor(x - y)) for x in a) for y in b]
    signs = [(-1) ** total for total in totals]
    T, h = reconstruct(a, b, alpha, cutoff + 3 * q)

    # Check every prefix parity at the endpoint, not just its eventual value.
    for n, value in enumerate(h):
        v, j = divmod(n, q)
        crossings = sum(x > b[j] + t for t in range(1, v + 1) for x in a)
        assert value * (-1) ** crossings > 0, (a, b, alpha, n, value)

    tail_positive = True
    for i in range(cutoff, len(T)):
        for j in range(i - p, i + q + 1):
            predicted = signs[i % q] * signs[j % q]
            assert T[i][j] * predicted > 0, (a, b, alpha, i, j, T[i][j])
            counts["band entries"] += 1
        tail_positive &= min(T[i][i - p:]) > 0
    assert tail_positive == (min(signs) > 0)
    if not tail_positive:
        # A parity change forces a negative entry on the (q-1)st superdiagonal.
        for start in range(cutoff, len(T), q):
            assert any(T[i][i + q - 1] < 0 for i in range(start, start + q))
        counts["cases with negative tail entries"] += 1
    if set(a).intersection(b):
        counts["cases with cancellations"] += 1
    counts["cases"] += 1
    counts["tail rows"] += len(T) - cutoff
    return cutoff, totals, T, h


def main():
    counts = Counter()
    cutoff, totals, T, _ = check(
        (0, "31/20", "8/5"), ("1/2", 2, 3), ("-1/6", "1/6"), counts
    )
    assert cutoff == 4 and totals == [2, 0, 0]
    head = [min(T[i][max(0, i - 2):]) for i in range(cutoff)]
    assert head == [F(10439, 54740), F(281853, 10701670),
                    F(1127412, 1049707925), F(6209811, 682000000000)]
    print("Exterior example: the four initial row minima agree exactly.")

    # Two odd layers give an even total but an inadmissible initial sign.
    cutoff, totals, T, h = check((0, "5/2"), ("1/5", 3), (0,), counts)
    assert cutoff == 4 and totals == [2, 0]
    assert h[2] == F(-39, 176) and T[1][2] == F(-547, 650)
    print("Even totals with odd layers: h[2] = -39/176, T[1,2] = -547/650.")

    # Cancellation across different labels, internal parity changes, and K=0.
    check((0, "1/2", "8/5"), ("1/2", 2, 3), (0, "1/3"), counts)
    check((0, 1, "7/5", 3), ("3/5", "11/10", "7/5", "19/5"),
          ("1/7", "-1/5", "4/3"), counts)
    check((0, "1/4", "1/2"), (0, "1/4", "1/2"), ("2/3", 0), counts)
    check((0, "2/5"), ("1/5", 1), ("5/2", "1/3", 0, "3/5"), counts)

    for q in range(2, 6):
        for gap in (1, 2, 3):
            a = [F(0)] + [gap + F(j, 13) for j in range(2, q + 1)]
            b = [F(1, 11)] + [a[j] + F((j + gap) % 2, 23) for j in range(1, q)]
            for alpha in ((0,), ("1/4", 0), ("1/3", "-1/7", "6/5")):
                check(a, b, alpha, counts)
    for name, count in counts.items():
        print(f"{name}: {count}")


if __name__ == "__main__":
    main()
