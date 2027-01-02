"""Piñeiro weights x^(alpha_i+beta_j) with both lists in the supplied order.

Use row(alpha, beta, n) for row n of P and decide(alpha, beta) for sign
tests of P and T on the infinite band. All coordinates start at zero.
Only Python 3.9+ and its standard library are required.
"""

from argparse import ArgumentParser
from dataclasses import dataclass
from fractions import Fraction
from math import lcm, prod
from typing import Optional, Tuple


Position = Tuple[int, int]


@dataclass(frozen=True)
class Decision:
    """Locations refer to P. The zero set is common to P and T."""

    cutoff: int
    samples: int
    inversions: Tuple[int, ...]
    first_negative_p: Optional[Position]
    first_zero: Optional[Position]

    @property
    def parity_ok(self):
        return all(i % 2 == 0 for i in self.inversions)

    @property
    def p_stochastic(self):
        return self.first_negative_p is None

    @property
    def p_strict(self):
        return self.p_stochastic and self.first_zero is None

    @property
    def t_nonnegative(self):
        return self.parity_ok and self.p_stochastic

    @property
    def t_strict(self):
        return self.parity_ok and self.p_strict


def _exponents(seq):
    if isinstance(seq, (str, bytes)):
        raise TypeError("Pass a list or tuple of exponents")
    out = []
    for value in seq:
        if isinstance(value, bool) or not isinstance(value, (int, str, Fraction)):
            raise TypeError("Use integers, rational strings or fractions.Fraction")
        out.append(Fraction(value))
    if not out:
        raise ValueError("Both lists must be nonempty")
    if len({x % 1 for x in out}) != len(out):
        raise ValueError("Exponents in the same list must differ by nonintegers")
    return out


def _integer_data(alpha, beta):
    a, b = _exponents(alpha), _exponents(beta)
    if min(a) + min(b) <= -1:
        raise ValueError("All alpha_i + beta_j must exceed -1")
    scale = lcm(*(v.denominator for v in a + b))
    return (tuple(int(scale * v) for v in a),
            tuple(int(scale * v) for v in b), scale)


def _cutoff(a, b, scale):
    """Least cutoff >= p ensuring positive multipliers in every later row.

    With one-based j and d, the last index k in the j-th residue class
    with xi[k] <= gamma_(d) is q*floor(gamma_(d) - beta_j) + j - 1.
    A residue class contributes only if beta_j <= gamma_(d).
    For the column roots, the last index k with zeta[k] <= max(alpha)
    contributes p+k+1, or zero when no such index exists.
    """
    p, q = len(a), len(b)
    largest = max(a)
    c_alpha = max((p * ((largest - x) // scale) + i
                   for i, x in enumerate(a, 1) if largest - x >= scale),
                  default=0)
    gamma = sorted(b + tuple(-x for x in a))
    m_gamma = max((q * ((root - x) // scale) + j - d
                   for d, root in enumerate(gamma, 1)
                   for j, x in enumerate(b, 1) if x <= root), default=0)
    return max(p, c_alpha, p + m_gamma)


def _coefficients(a, b, scale, n):
    """Integer numerators and their positive common denominator, unreduced.

    All nodes and roots are in units of 1/scale. At each step the denominator
    is multiplied by every branching denominator at that step, even for sites
    having zero mass. This keeps the numerators polynomial on each progression.
    """
    p, q = len(a), len(b)
    m = max(0, n - p)
    # Only the polynomial factors are reordered. The pole sequence xi
    # and the inversion counts use the original order of b.
    roots = sorted(a[:min(p, n)] + tuple(-v for v in b))
    nums, denominator = [1], 1
    for step, root in enumerate(roots):
        d = len(roots) - step
        pairs = []
        for j in range(m, m + step + 1):
            zeta = scale * (1 + j // p) + a[j % p]
            xi = scale * ((j + d) // q) + b[(j + d) % q]
            pairs.append((zeta - root, xi + root))
        stage = prod(left + right for left, right in pairs)
        nxt = [0] * (len(nums) + 1)
        for k, (left, right) in enumerate(pairs):
            factor = nums[k] * (stage // (left + right))
            nxt[k] += factor * left
            nxt[k + 1] += factor * right
        nums = nxt
        denominator *= stage
    return nums, denominator


def row(alpha, beta, n):
    """First column in the band and exact entries of row n of P."""
    if type(n) is not int or n < 0:
        raise ValueError("A row number must be a nonnegative integer")
    a, b, scale = _integer_data(alpha, beta)
    nums, den = _coefficients(a, b, scale, n)
    return max(0, n - len(a)), tuple(Fraction(v, den) for v in nums)


def _newton(samples):
    """Forward differences at zero in the basis binom(t,k)."""
    coeff = []
    while samples:
        coeff.append(samples[0])
        samples = [v - u for u, v in zip(samples, samples[1:])]
    while len(coeff) > 1 and coeff[-1] == 0:
        coeff.pop()
    return coeff


def _eval(coeff, t):
    total, choose = coeff[0], 1
    for j in range(1, min(len(coeff), t + 1)):
        choose = choose * (t - j + 1) // j
        total += coeff[j] * choose
    return total


def _sign(x):
    return (x > 0) - (x < 0)


def _runs(samples, length):
    """Maximal half-open integer intervals of constant sign on [0,length).

    The samples start at 0. If fewer than length are given, their count
    must exceed the degree bound. Differences reduce the grid by one.
    """
    coeff = _newton(samples)
    degree = len(coeff) - 1
    blocks = [(0, length - degree, _sign(coeff[-1]))]
    for k in range(degree - 1, -1, -1):
        current = coeff[k:]
        merged = []

        def push(start, stop, sign):
            if start >= stop:
                return
            if merged and merged[-1][2] == sign:
                start = merged.pop()[0]
            merged.append((start, stop, sign))

        for start, stop, direction in blocks:
            # Differences on [start,stop) control values through stop.
            # The previous block already accounted for their shared endpoint.
            first, end = start + int(start > 0), stop + 1
            initial = _sign(_eval(current, first))
            if direction == 0 or initial == _sign(_eval(current, end - 1)):
                push(first, end, initial)
                continue
            # Find the first t where direction * f(t) >= 0.
            lo, hi = first, end
            while lo < hi:
                mid = (lo + hi) // 2
                if direction * _eval(current, mid) < 0:
                    lo = mid + 1
                else:
                    hi = mid
            push(first, lo, -direction)
            if lo < end and _eval(current, lo) == 0:
                push(lo, lo + 1, 0)
                lo += 1
            push(lo, end, direction)
        blocks = merged
    return blocks


def decide(alpha, beta):
    """Classify P and T without scanning to the cutoff. See Decision fields."""
    a, b, scale = _integer_data(alpha, beta)
    p, q = len(a), len(b)
    inversions = tuple(sum(y > x for y in b[:j]) for j, x in enumerate(b))
    cutoff = _cutoff(a, b, scale)
    period = lcm(p, q)
    degree = (p + q) * (p + q + 1) // 2
    witnesses = {}

    def record(sign, n, j):
        if sign <= 0:
            pos = (n, j)
            if sign not in witnesses or pos < witnesses[sign]:
                witnesses[sign] = pos

    # Shortened rows at the boundary have different polynomial degrees.
    count = p
    for n in range(count):
        nums, _ = _coefficients(a, b, scale, n)
        for j, v in enumerate(nums):
            record(_sign(v), n, j)
    for base in range(p, min(cutoff, p + period)):
        length = 1 + (cutoff - 1 - base) // period
        size = min(length, degree + 1)
        samples = [_coefficients(a, b, scale, base + period * t)[0]
                   for t in range(size)]
        count += size
        for offset, values in enumerate(zip(*samples)):
            for left, _, sign in _runs(values, length):
                n = base + period * left
                record(sign, n, n - p + offset)
    return Decision(cutoff, count, inversions, witnesses.get(-1), witnesses.get(0))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--alpha", required=True, help="column exponents, e.g. 3/2,0,25/13")
    parser.add_argument("--beta", required=True, help="row exponents, e.g. 1/2,2/3,0")
    parser.add_argument("--row", type=int, help="also print the specified row of P")
    args = parser.parse_args()
    alpha = args.alpha.split(",")
    beta = args.beta.split(",")
    try:
        if args.row is not None:
            start, entries = row(alpha, beta, args.row)
            print("Row of P:", args.row, "first column:", start)
            print(*entries)
        test = decide(alpha, beta)
    except (ValueError, TypeError, ZeroDivisionError) as exc:
        parser.error(str(exc))
    print("Cutoff:", test.cutoff, "sampled rows in decision:", test.samples)
    print("Inversion counts:", test.inversions, "all even:", test.parity_ok)
    print("First negative in P:", test.first_negative_p, "first zero in the band:", test.first_zero)
    print("P stochastic:", test.p_stochastic, "P strictly positive in band:", test.p_strict)
    print("T nonnegative:", test.t_nonnegative, "T strictly positive in band:", test.t_strict)


if __name__ == "__main__":
    main()
