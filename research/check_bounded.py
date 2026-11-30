"""Finite rational checks of the canonical Jacobi boundedness theorem. Python 3.9+."""

from fractions import Fraction as Q
from math import prod


def fractions(values):
    return tuple(Q(value) for value in values.split())


def extend(values, index):
    """Zero-based list, extended by one on each full cycle."""
    turn, position = divmod(index, len(values))
    return turn + values[position]


def moment_subdiagonals(a, b, alpha, size):
    """Subdiagonal of the unit lower factor of the ordinary moment matrix."""
    # Divide each column by its zeroth moment; this preserves the lower factor.
    z = [1 + extend(alpha, i) for i in range(size)]
    rows = []
    for row in range(size):
        cycle, j = divmod(row, len(b))
        rows.append([
            (x + b[0]) / (x + b[j] + cycle) *
            prod((x + u + t) / (x + v + t)
                 for u, v in zip(a, b) for t in range(cycle))
            for x in z
        ])
    subdiagonal = []
    for k in range(size - 1):
        pivot = rows[k][k]
        subdiagonal.append(rows[k + 1][k] / pivot)
        for i in range(k + 1, size):
            multiplier = rows[i][k] / pivot
            for j in range(k + 1, size):
                rows[i][j] -= multiplier * rows[k][j]
    return subdiagonal


def normalizer(a, b, alpha, n, k):
    cycle, j = divmod(n, len(b))
    numerator = prod(u - b[j] - t for u in a for t in range(1, cycle + 1))
    numerator *= prod(v - b[j] for v in b[:j])
    denominator = prod(extend(alpha, k + t) + b[j] + cycle + 1
                       for t in range(n + 1))
    return -Q(numerator, denominator)


def lower_step(a, b, alpha, n, k):
    """Subdiagonal entry (n+1,n) of the kth lower bidiagonal, k=1,...,p."""
    x = extend(alpha, k + n)
    return (-normalizer(a, b, alpha, n + 1, k - 1) / normalizer(a, b, alpha, n, k)
            * (x - alpha[k - 1]) / (x + 1 + extend(b, n)))


def newton_stay(a, b, alpha, s, height):
    """Diagonal of V_s, from the ratio of four Newton solid minors."""
    n = s - 1
    pole = extend(b, n + height)
    next_pole = extend(b, n + height + 1)
    z = 1 + extend(alpha, height)
    first = (z + extend(a, n)) / (z + next_pole)
    nodes = prod((1 + extend(alpha, i) + pole) / (1 + extend(alpha, i) + next_pole)
                 for i in range(height))
    zeros = prod((next_pole - extend(a, n + i + 1)) / (pole - extend(a, n + i))
                 for i in range(height))
    return first * nodes * zeros


def connection_diagonal(a, b, i):
    j = i % len(b)
    return prod((b[j] - b[t]) / (b[j] - a[t]) for t in range(j))


def paths(a, b, alpha, n):
    q = len(b)
    lower = [lower_step(a, b, alpha, n, k) for k in range(1, len(alpha) + 1)]
    scale = Q(connection_diagonal(a, b, n + 1), connection_diagonal(a, b, n + q))
    upper = [scale * newton_stay(a, b, alpha, s, n + 1 + q - s)
             for s in range(1, q + 1)]
    return lower + upper


def check(name, a, b, alpha, bounded, last=18):
    a, b, alpha = map(fractions, (a, b, alpha))
    q = len(b)
    gaps = [extend(b, j + 1) - b[j] for j in range(q)]
    assert (all(gap == Q(1, q) for gap in gaps)) == bounded
    crossing = [sum(max(0, (u - v) // 1) for u in a) for v in b]
    sub = moment_subdiagonals(a, b, alpha, last + q + 2)
    negative_terms = 0
    for n in range(last + 1):
        # LT = shift_q L: the two entries in the last two available columns give
        # T[n,n+q]=1 and T[n+1,n+q]=L[n+q+1,n+q]-L[n+1,n].
        direct = sub[n + q] - sub[n]
        terms = paths(a, b, alpha, n)
        assert direct == sum(terms), (name, n, direct, sum(terms))
        if n >= 3 * q:
            sign = (-1) ** (crossing[n % q] + crossing[(n + 1) % q])
            assert all(sign * term > 0 for term in terms), (name, n, terms)
            assert abs(direct) == sum(map(abs, terms))
            negative_terms += sum(term < 0 for term in terms)
    # Compare two larger sample points in each residue using the exact path
    # formulas; the limiting exponent itself requires the analytic proof.
    relative_errors = []
    for j, gap in enumerate(gaps):
        n1, n2 = 48 * q + j, 96 * q + j
        value1, value2 = (sum(paths(a, b, alpha, n)) for n in (n1, n2))
        target = (n2 / n1) ** float(q * gap - 1)
        relative_errors.append(abs(float(value2 / value1) / target - 1))
    worst = max(relative_errors)
    assert worst < 0.10, (name, worst)
    print(f"{name}: {last + 1} exact entries, {negative_terms} negative tail terms, "
          f"max relative error of two-scale ratios {worst:.4f}.")


if __name__ == "__main__":
    check("q=2, reversed labels, complete cancellation",
          "0 1/2", "0 1/2", "3/4 0", True)
    check("q=2, row closure fails",
          "0 5/4", "1/8 3/2", "2/3 0", False)
    check("q=3, row closure fails with a common Gamma parameter",
          "0 1/4 3/2", "1/4 5/8 13/8", "5/7 0 1/5", False)
    check("q=3, growing wrap-around gap",
          "0 1/8 1/4", "1/4 3/8 1/2", "4/5 1/6", False)
    check("q=3, equal gaps, alpha span above one",
          "0 1/6 3/4", "1/6 1/2 5/6", "6/5 0 1/3", True)
