"""Exact local rows and a finite sign test for mixed Jacobi systems.

Python 3.9 or later, standard library only. Indices start at zero.
Parameters are integers, fractions or rational strings. In the notation
of the paper, q = len(a) = len(b), p = len(alpha).

    data = ((0, "3/2", "11/6"), (0, 2, "5/2"), ("1/2", 0))
    first, entries = row(*data, 0)
    cutoff, samples, witnesses = decide(*data)

This example gives first = 0, entries = (3/7, 23/42, 0, 1/42) and
witnesses = {0: (0, 2)}. Both functions refer to P = H^{-1} T H.
A row can have signed entries. The absence of key -1 in witnesses
certifies a Markov chain. An empty dictionary certifies strict
positivity at every active position of the infinite band.

For q >= 2 the row lists increase strictly, a[0] > -1, a[i] <= b[i]
and a[i]-b[j] is never a positive integer. For q = 1 the effective
exponents are alpha[i]+a[0] and gamma = b[0]-a[0] > -1. In both
cases alpha[i]+a[0] > -1 and the exponents are distinct modulo 1.

Only the optional --check needs finite_band.py and test_signs.py
from the accompanying verification package. Run without -O.
"""

import argparse
from fractions import Fraction as Q
from math import floor, lcm, prod


def _rational(v):
    if not isinstance(v, (int, Q, str)) or isinstance(v, bool):
        raise TypeError("Use integers, Fraction objects or rational strings")
    return Q(v)


def _parameters(a, b, alpha):
    a, b, x = (tuple(map(_rational, seq)) for seq in (a, b, alpha))
    if not x or not a or len(b) != len(a):
        raise ValueError("Require p >= 1 and two lists of the same length q >= 1")
    if min(x) + a[0] <= -1:
        raise ValueError("An effective column exponent is at most -1")
    if len({v % 1 for v in x}) != len(x):
        raise ValueError("Column exponents coincide modulo 1")
    if len(a) == 1:
        if b[0] - a[0] <= -1:
            raise ValueError("The Jacobi exponent gamma must exceed -1")
    else:
        if any(u >= v for seq in (a, b) for u, v in zip(seq, seq[1:])):
            raise ValueError("The row lists must be strictly increasing")
        if a[0] <= -1 or any(u > v for u, v in zip(a, b)):
            raise ValueError("Require a[0] > -1 and a[i] <= b[i]")
        if any((u-v).denominator == 1 for u in a for v in b if u > v):
            raise ValueError("A positive integer difference breaks normality")
    return a, b, x


def _expand(a, b, x, n, clear=False):
    """Expand the local polynomial. Optionally clear every stage denominator."""
    p, q = len(x), len(a)
    m = max(0, n-p)
    roots = x[:min(n, p)] + tuple(-v for v in reversed(a))
    mass = [Q(1)]
    scale = Q(1)
    for k, c in enumerate(roots):
        d = len(roots)-k
        out = [Q(0)] * (k+2)
        for t, v in enumerate(mass):
            j = m+t
            z = 1 + x[j % p] + j//p
            pole = b[(j+d) % q] + (j+d)//q
            den = z + pole
            # s-c = u*(s+pole) + (1-u)*(s-z).
            # Each branch removes one endpoint of the remaining interval.
            u = (z-c)/den
            left = v*u
            out[t] += left
            out[t+1] += v-left
            if clear:
                scale *= den
        mass = out
    return tuple(v*scale for v in mass) if clear else tuple(mass)


def row(a, b, alpha, n):
    """Return (first column, active entries of P in row n), without a prefix."""
    if type(n) is not int or n < 0:
        raise ValueError("A row index must be a nonnegative integer")
    a, b, x = _parameters(a, b, alpha)
    return max(0, n-len(x)), _expand(a, b, x, n)


def _newton(samples):
    """Integer Newton coefficients of a positive multiple of a polynomial."""
    factor = lcm(*(v.denominator for v in samples))
    values = [int(factor*v) for v in samples]
    c = []
    while values:
        c.append(values[0])
        values = [b-a for a, b in zip(values, values[1:])]
    while len(c) > 1 and not c[-1]:
        c.pop()
    return c


def _value(c, t):
    """Evaluate sum_i c[i] binom(t,i) exactly at a nonnegative integer."""
    total, choose = c[0], 1
    for i in range(1, min(len(c), t+1)):
        choose = choose*(t-i+1)//i
        total += c[i]*choose
    return total


def _sign(v):
    return (v > 0) - (v < 0)


def _lift(c, differences):
    """Recover signs of f from constant-sign blocks of its forward difference."""
    blocks = []

    def push(i, j, s):
        if i > j:
            return
        if blocks and blocks[-1][2] == s:
            blocks[-1] = (blocks[-1][0], j, s)
        else:
            blocks.append((i, j, s))

    for a, b, s in differences:
        # f is monotone on [a,b+1]. A shared endpoint is recorded just once.
        left, right = (a+1 if a else 0), b+1
        left_sign = _sign(_value(c, left))
        if not s or left_sign == _sign(_value(c, right)):
            push(left, right, left_sign)
            continue
        # s*f is strictly increasing here. Locate its first nonnegative value.
        lo, hi = left, right
        while lo < hi:
            mid = (lo+hi)//2
            if s*_value(c, mid) < 0:
                lo = mid+1
            else:
                hi = mid
        push(left, lo-1, -s)
        if _value(c, lo) == 0:
            push(lo, lo, 0)
            lo += 1
        push(lo, right, s)
    return blocks


def _intervals(c, last):
    """Maximal inclusive constant-sign blocks on the integers from 0 to last."""
    if last < 0:
        return []
    k = min(len(c)-1, last)
    blocks = [(0, last-k, _sign(c[k]))]
    # Dropping the first Newton coefficient takes one forward difference.
    for i in range(k-1, -1, -1):
        blocks = _lift(c[i:], blocks)
    return blocks


def decide(a, b, alpha):
    """Return (cutoff, number of sampled rows, witnesses for P).

    A key of -1 or 0 records the lexicographically first active (row, column)
    of that sign. Missing keys mean the corresponding sign never occurs.
    The sample count excludes polynomial evaluations during bisection.
    """
    a, b, x = _parameters(a, b, alpha)
    p, q = len(x), len(a)
    w, period = p+q, lcm(p, q)
    degree = w*(w+1)//2
    K = max(0, floor(a[-1]-b[0]))
    M = floor(max(x)-min(x))
    cutoff = max(p*(M+1), p+q*K-1)
    witnesses = {}

    def record(n, j, sign):
        if sign <= 0:
            witnesses[sign] = min(witnesses.get(sign, (n, j)), (n, j))

    for n in range(p):
        for j, v in enumerate(_expand(a, b, x, n)):
            record(n, j, _sign(v))
    count = p
    for start in range(p, min(cutoff, p+period)):
        last = (cutoff-1-start)//period
        # Fixing a residue makes all site numerators and denominators affine.
        # Clearing all 1+...+w factors gives the degree bound used here.
        # Shorter progressions are sampled at all their integer arguments.
        samples = [_expand(a, b, x, start+period*t, clear=True)
                   for t in range(min(degree, last)+1)]
        count += len(samples)
        for k, column in enumerate(zip(*samples)):
            for left, _, s in _intervals(_newton(column), last):
                n = start+period*left
                record(n, n-p+k, s)
    return cutoff, count, witnesses


def _family(H, shift):
    """Two endpoint tests with p = 3, q = 2 and a positive integer H."""
    return ((Q(0), Q(1, 2)), (Q(H), Q(2*H)),
            (H+Q(1, 3), H+Q(2, 3), Q(shift)))


def _sixfold_pairs(n, H, sigma):
    """Integer stage numerators for the two families, sigma = 6*alpha[2]."""
    x = (6*H+2, 6*H+4, sigma)
    roots = x[:min(3, n)] + (-3, 0)
    m = max(0, n-3)
    for k, c in enumerate(roots):
        d = len(roots)-k
        pairs = []
        for j in range(m, m+k+1):
            z = 6+x[j % 3]+6*(j//3)
            pole = 6*(H*(1+(j+d) % 2)+(j+d)//2)
            pairs.append((z-c, pole+c))
        yield pairs


def _multiply(poly, affine):
    """Multiply a polynomial in Z[h,t] by a constant plus h and t terms."""
    out = {}
    for (i, j), v in poly.items():
        for key, u in zip(((i, j), (i+1, j), (i, j+1)), affine):
            if u and v:
                out[key] = out.get(key, 0) + u*v
    return out


def _family_polynomials(region, sigma):
    """Expand all cleared entries on one region in the monomial basis."""
    # n is fixed modulo 6. Every sixfold numerator is affine in h and t,
    # hence determined exactly by its values at (0,0), (1,0) and (0,1).
    stages = [_sixfold_pairs(*region(h, t), sigma)
              for h, t in ((0, 0), (1, 0), (0, 1))]
    mass = [{(0, 0): 1}]
    for positions in zip(*stages):
        pairs = [[(a, b-a, c-a) for a, b, c in zip(*site)]
                 for site in zip(*positions)]
        out = [{} for _ in range(len(mass)+1)]
        for k, pair in enumerate(pairs):
            # Clear the denominator at every other site of this stage.
            temp = mass[k]
            for j, (left, right) in enumerate(pairs):
                if j != k:
                    den = tuple(u+v for u, v in zip(left, right))
                    temp = _multiply(temp, den)
            for step, affine in enumerate(pair):
                target = out[k+step]
                for key, v in _multiply(temp, affine).items():
                    target[key] = target.get(key, 0) + v
        mass = out
    return mass


def _certificate():
    """Verify all non-extreme entries needed in the two infinite families."""
    polynomials = positive = 0

    def check(region, sigma):
        nonlocal polynomials, positive
        mass = _family_polynomials(region, sigma)
        degree = len(mass)*(len(mass)-1)//2
        # The lowest diagonal for n >= 3 has a separate two-factor sign test.
        skip = int(region(0, 0)[0] >= 3)
        for coeff in mass[skip:]:
            assert coeff[0, 0] > 0
            assert all(i+j <= degree and v >= 0 for (i, j), v in coeff.items() if v)
            positive += sum(v > 0 for v in coeff.values())
            polynomials += 1
        # Check the indexing and the scale at another point in this region.
        n, H = region(2, 3)
        values = _expand(*_family(H, Q(sigma, 6)), n, clear=True)
        for coeff, v in zip(mass, values):
            assert sum(u*2**i*3**j for (i, j), u in coeff.items()) == 6**degree*v

    for sigma in (0, -3):
        for n in range(3):
            check(lambda h, t: (n, 1+h), sigma)
        for r in range(3, 9):
            # For n = r + 6t, the first region covers H >= 2t+1.
            check(lambda h, t: (r+6*t, 1+2*t+h), sigma)
            # At H = 2t only these cases can precede the cutoff.
            if r <= 5 and sigma < 0:
                check(lambda h, t: (r+6*(1+h), 2*(1+h)), sigma)
    assert (polynomials, positive) == (99, 8536)
    print("Family certificate:", polynomials, "polynomials,", positive,
          "positive monomial coefficients, none negative.")


def _check_intervals():
    from itertools import product
    from math import comb
    from random import Random

    def compare(c, last):
        blocks = _intervals(c, last)
        actual = [(i, s) for a, b, s in blocks for i in range(a, b+1)]
        expected = [(i, _sign(sum(v*comb(i, j) for j, v in enumerate(c))))
                    for i in range(last+1)]
        assert actual == expected
        assert all(u[-1] != v[-1] for u, v in zip(blocks, blocks[1:]))

    exhaustive = 0
    for length in range(1, 7):
        for c in product(range(-2, 3), repeat=length):
            compare(c, 20)
            exhaustive += 1
    rng = Random(2755)
    for k in range(1200):
        c = [rng.randint(-1000, 1000) for _ in range(rng.randrange(1, 13))]
        if k % 3 == 0:
            roots = [rng.randrange(70) for _ in range(6)]
            c = _newton([Q(prod(i-r for r in roots)) for i in range(7)])
        compare(c, rng.randrange(101))
    print("Integer sign blocks:", exhaustive, "exhaustive and 1200 seeded tests.")


def _check_mixed():
    """Compare with the previous algorithm and fraction-free moment elimination."""
    import finite_band
    import test_signs

    cases = entries = chains = 0
    for raw in finite_band._cases():
        a, b, x = data = _parameters(*raw)
        p, q = len(x), len(a)
        N, count, found = decide(*data)
        old, _, strict, weak = finite_band.decide(*data)
        assert old == N and strict == (not found) and weak == (-1 not in found)
        assert count <= p + lcm(p, q)*(1+(p+q)*(p+q+1)//2)
        n = N+3*q
        T, h = test_signs.recurrence(*data, n)
        baseline = list(finite_band.transition_rows(*data, n)) if weak else None
        expected = {}
        for i in range(n):
            first, values = row(*data, i)
            assert first == max(0, i-p) and len(values) == i+q+1-first
            assert values == tuple(T[i][j]*h[j]/h[i] for j in range(first, i+q+1))
            assert sum(values) == 1
            if weak:
                assert (first, values) == baseline[i]
            if i >= N:
                assert min(values) > 0
            for j, y in enumerate(values, first):
                if y <= 0:
                    expected.setdefault(_sign(y), (i, j))
            entries += len(values)
        assert expected == found
        cases += 1
        chains += int(weak)
    assert (cases, entries, chains) == (94, 8082, 10)
    print("Mixed systems:", cases, "systems,", entries,
          "exact entries,", chains, "Markov chains.")


def _beta_reference(x, gamma, n):
    """Dense q=1 reference from beta moments normalized by column.

    Here x contains effective exponents. Elimination on [M | I] gives
    C = L^{-1}. Solve T C = C Lambda_1 and take h = C 1.
    """
    p = len(x)
    u = [x[j % p]+j//p for j in range(n+1)]
    M = [[Q(1)]*(n+1)]
    for i in range(1, n+1):
        M.append([v*(z+i)/(z+i+gamma+1) for v, z in zip(M[-1], u)])
    C = [[Q(i == j) for j in range(i+1)] for i in range(n+1)]
    for i in range(n):
        for r in range(i+1, n+1):
            y = M[r][i]/M[i][i]
            for j in range(i, n+1):
                M[r][j] -= y*M[i][j]
            for j in range(i+1):
                C[r][j] -= y*C[i][j]
    h = [sum(v) for v in C]
    assert min(h) > 0
    for i in range(n):
        T = [Q(0)] + C[i]
        for j in range(i+1, -1, -1):
            for k in range(j):
                T[k] -= T[j]*C[j][k]
        first = max(0, i-p)
        assert not any(T[:first])
        yield first, tuple(T[j]*h[j]/h[i] for j in range(first, i+2))


def _check_one_weight():
    cases = entries = 0
    # Include a near resonance and vanishing zeta[0]+b[0] in the first case.
    exponents = [("-1/2",), ("-3/4", "1/3"), ("11/6", "1/3", "0"),
                 ("5/6", "-1/4", "2/5", "1/2"),
                 (Q(1, 2), Q(3, 2)+Q(1, 2**40), Q(1, 4))]
    for raw in exponents:
        x = tuple(map(Q, raw))
        for gamma in (Q(-1)+Q(1, 2**36), Q(-1, 2), Q(0), Q(1, 3), Q(2)):
            N, _, found = decide((0,), (gamma,), x)
            expected = {}
            for i, answer in enumerate(_beta_reference(x, gamma, N+4)):
                assert row((0,), (gamma,), x, i) == answer
                assert row((-2,), (gamma-2,), [v+2 for v in x], i) == answer
                m, values = answer
                assert sum(values) == 1 and (i < N or min(values) > 0)
                for j, y in enumerate(values, m):
                    if y <= 0:
                        expected.setdefault(_sign(y), (i, j))
                entries += len(values)
            assert expected == found
            cases += 1
    print("One row weight:", cases, "systems,", entries, "beta-moment entries.")


def _check_boundaries():
    a, b, x = _parameters((0, "3/2", "11/6"), (0, 2, "5/2"), ("1/2", 0))
    assert decide(a, b, x) == (4, 4, {0: (0, 2)})
    assert row(a, b, x, 0) == (0, (Q(3, 7), Q(23, 42), 0, Q(1, 42)))
    for delta in (-Q(1, 2**60), Q(1, 2**60)):
        found = decide(a[:2]+(a[2]+delta,), b, x)[2]
        assert found == ({} if delta < 0 else {-1: (0, 2)})
    for data in [((0, 1), (0, 2), (0,)), ((0, "1/2"), (0, 1), (0, 1)),
                 ((0,), (-1,), (0,)), ((0,), (0,), (-1,))]:
        for fun, args in ((decide, data), (row, data+(0,))):
            try:
                fun(*args)
            except ValueError:
                continue
            raise AssertionError("Invalid input accepted")
    print("Boundary zeros, both neighboring signs and domain exclusions verified.")


def _check_extreme():
    for H in (1, 2, 3, 4, 5, 6, 100, 1000, 10**6, 10**18, 10**60):
        for shift in (0, -Q(1, 2)):
            data = _family(H, shift)
            N, count, found = decide(*data)
            assert N == 3*(H+1+(shift < 0)) and count == min(N, 99)
            assert found == ({} if shift == 0 else {-1: (N-1, N-4)})
            for i in (0, N-2, N-1, N, 2*N):
                m, values = row(*data, i)
                assert sum(values) == 1
                for j, y in enumerate(values, m):
                    assert _sign(y) == (-1 if (i, j) == found.get(-1) else 1)
    print("Extreme families: 99 samples for both shifts at H = 100, 1000, "
          "10^6, 10^18 and 10^60.")


def _main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="run exact checks")
    if parser.parse_args().check:
        if not __debug__:
            raise RuntimeError("Run without -O")
        _check_mixed()
        _check_one_weight()
        _check_boundaries()
        _check_intervals()
        _certificate()
        _check_extreme()
    else:
        data = ((0, "3/2", "11/6"), (0, 2, "5/2"), ("1/2", 0))
        first, values = row(*data, 0)
        print("First column:", first, "entries:", *values)
        print("Cutoff, samples and witnesses:", decide(*data))


if __name__ == "__main__":
    _main()
