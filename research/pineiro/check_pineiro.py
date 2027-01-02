"""Independent exact checks for pineiro.py. Run with python3 -B check_pineiro.py."""

from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
from math import floor, lcm, prod
from random import Random
from unittest.mock import patch

if __package__:
    from . import pineiro as model
else:
    import pineiro as model


def _reference(alpha, beta, count):
    """Recover T by expanding x B_n in monic forms obtained by elimination.

    No formula for h, no local branching and no interpolation are used here.
    """
    p, q = len(alpha), len(beta)
    size = count + q
    xi = [Q(beta[i % q]) + i // q for i in range(size)]
    zeta = [Q(alpha[i % p]) + 1 + i // p for i in range(size)]
    moments = [[1 / (u + v) for v in zeta] for u in xi]
    forms = [[Q(j == i) for j in range(i + 1)] for i in range(size)]
    for k in range(size):
        pivot = moments[k][k]
        assert pivot
        for i in range(k + 1, size):
            factor = moments[i][k] / pivot
            for j in range(k + 1, size):
                moments[i][j] -= factor * moments[k][j]
            for j in range(k + 1):
                forms[i][j] -= factor * forms[k][j]
    h = [sum(v) for v in forms]
    assert all(h)
    for n in range(count):
        # The coefficient of x^xi_j moves to position j+q on multiplication by x.
        values = [Q(0)] * q + forms[n]
        for j in range(n + q, -1, -1):
            for i in range(j):
                values[i] -= values[j] * forms[j][i]
        m = max(0, n - p)
        assert not any(values[:m]) and values[m] and values[-1] == 1
        t = tuple(values[m:])
        normalized = tuple(v * h[j] / h[n] for j, v in enumerate(t, m))
        assert sum(normalized) == 1
        yield h[n], t, normalized


def _cutoffs(a, b):
    """Direct enumeration for modest spans. Preserve the supplied node order."""
    p, q = len(a), len(b)
    A = floor(max(a) - min(a))
    B = floor(max(b) - min(b))
    zeta = [1 + a[k % p] + k // p for k in range(p*A)]
    xi = [b[k % q] + k // q for k in range(q*(B+1))]
    ca = max((p+k+1 for k, z in enumerate(zeta) if z <= max(a)), default=0)
    cb = max(k-d+1 for d, v in enumerate(sorted(b), 1)
             for k, x in enumerate(xi) if x <= v)
    gamma = sorted(b + tuple(-v for v in a))
    mg = max([0] + [k-d+1 for d, v in enumerate(gamma, 1)
                    for k, x in enumerate(xi) if x <= v])
    assert mg <= cb
    first = max(p, ca, p+mg)
    second = p + max(p*A, cb)
    third = p + max(p*A, q*(B+1)-1)
    assert 0 <= first <= second <= third
    if list(b) == sorted(b):
        assert second <= max(p*(A+1), p+q*B-1)
    return first, second, third


def _expand(a, b, n, roots):
    """Rational branching in a specified order, without the integer algorithm."""
    p, q = len(a), len(b)
    start = max(0, n-p)
    assert len(roots) == min(n, p) + q
    values, positive = [Q(1)], True
    for step, root in enumerate(roots):
        d = len(roots) - step
        out = [Q(0)] * (len(values) + 1)
        for i, weight in enumerate(values):
            j = start + i
            z, x = 1 + a[j % p] + j // p, b[(j+d) % q] + (j+d) // q
            assert z+x > 0
            left = Q(z-root) / (z+x)
            positive &= 0 < left < 1
            out[i] += weight*left
            out[i+1] += weight*(1-left)
        values = out
    return tuple(values), positive


def _compare(a, b):
    p, q = len(a), len(b)
    result = model.decide(a, b)
    counts = tuple(sum(y > x for y in b[:j]) for j, x in enumerate(b))
    assert result.inversions == counts
    new, intermediate, original = _cutoffs(a, b)
    assert result.cutoff == new
    # Keep the entire earlier test range, including the additional row minima.
    last = original + q + 1
    first_zero = first_negative = None
    t_min = p_min = 1
    entries = 0
    for n, (h, t, normalized) in enumerate(_reference(a, b, last)):
        m, observed = model.row(a, b, n)
        assert m == max(0, n - p) and observed == normalized
        columns = a[:min(p, n)]
        descending = tuple(-x for x in sorted(b, reverse=True))
        for roots, bound in ((columns + tuple(-x for x in reversed(b)), original),
                             (columns + descending, intermediate),
                             (sorted(columns + descending), new)):
            other, positive = _expand(a, b, n, roots)
            assert other == normalized and (n < bound or positive)
        if n == new - 1 and n >= p:
            assert not positive
        if n < q:
            assert (h > 0) == (counts[n] % 2 == 0)
        if n >= result.cutoff:
            assert min(observed) > 0
        for j, value in enumerate(normalized, m):
            if value == 0 and first_zero is None:
                first_zero = n, j
            if value < 0 and first_negative is None:
                first_negative = n, j
        t_min = min(t_min, min(t))
        p_min = min(p_min, min(normalized))
        entries += len(t)
    assert (result.first_zero, result.first_negative_p) == (first_zero, first_negative)
    assert (result.t_strict, result.t_nonnegative) == (t_min > 0, t_min >= 0)
    assert (result.p_strict, result.p_stochastic) == (p_min > 0, p_min >= 0)
    return last, entries


def _systems():
    alpha = (Q(3, 4), Q(-1, 2), Q(5, 4))
    beta = (Q(5, 4), Q(3, 2), Q(0))
    counts, bounds = Counter(), Counter()
    grid = list(product(permutations(alpha), permutations(beta)))
    for a, b in grid:
        s = model.decide(a, b)
        bounds[s.cutoff] += 1
        assert s.samples == s.cutoff == 4 + a.index(Q(-1, 2))
        counts[s.p_strict, s.t_strict] += 1
    assert counts == {(True, True): 4, (True, False): 12, (False, False): 20}
    assert bounds == {4: 12, 5: 12, 6: 12}
    rng = Random(260901)
    for p, q in product(range(1, 5), repeat=2):
        for den in (7, 37, 2**40 + 7):
            def exponents(size, base):
                v = [base] + [base + Q(i, den) + rng.randrange(3)
                              for i in rng.sample(range(1, den), size - 1)]
                rng.shuffle(v)
                return tuple(v)
            grid.append((exponents(p, Q(-7, 4)), exponents(q, Q(3, 4) + Q(1, den))))
    grid.extend([((Q(0),), (Q(1, 2), 0, Q(1, 4))),
                 ((0, Q(1, 2)), (0, Q(-1, 2))),
                 ((Q(1, 3), Q(2, 3)), (0,)),
                 ((Q(5, 2),), (Q(-13, 4),))])
    grid.extend(((Q(3, 2), 0, t), (Q(1, 2), Q(2, 3), 0))
                for t in (Q(19, 10), Q(25, 13), Q(39, 20)))
    rows = entries = 0
    for a, b in grid:
        n, m = _compare(a, b)
        rows += n
        entries += m
    print("Cauchy elimination:", len(grid), "systems,", rows, "rows,", entries, "entries.")
    print("Three root orders agree with elimination on every tested row.")
    print("36 orders: 4 both positive, 12 only P positive, 20 both with negatives.")
    print("Sample counts over these orders: 12 each at 4, 5 and 6 rows.")


def _examples():
    a, b = (0,), ("1/2", 0, "1/4")
    r = model.decide(a, b)
    assert r.cutoff == r.samples == 2 and r.inversions == (0, 1, 1)
    assert sum(r.inversions) % 2 == 0 and not r.parity_ok
    assert r.p_stochastic and r.p_strict and not r.t_nonnegative
    rows = list(_reference(a, b, 3))
    assert rows[1][0] == -Q(1, 2) and rows[0][1][1] == -Q(16, 35)
    assert [min(x[2]) for x in rows] == [Q(1, 21), Q(1, 320), Q(4, 1547)]
    print("Parity: P positive in the band, T[0,1] = -16/35, inversions (0,1,1).")
    a = (Q(3, 4), Q(-1, 2), Q(5, 4))
    b = (Q(5, 4), Q(3, 2), Q(0))
    r = model.decide(a, b)
    assert r.cutoff == r.samples == 5 and r.t_strict
    assert _cutoffs(a, b) == (5, 7, 8)
    assert [min(model.row(a, b, n)[1]) for n in range(8)] == [
        Q(3, 88), Q(650, 20349), Q(28, 32175), Q(496, 42075),
        Q(7, 1980), Q(1144, 1092063), Q(19448, 1047375), Q(99, 152950)]
    print("Example 3.8: 5 samples, 7 with sorted beta roots last, 8 by spans. Rows 0 to 7 checked.")
    b = ("1/2", "2/3", 0)
    t0 = Q(25, 13)
    eps = Q(1, 2**120)
    for t in (Q(19, 10), t0 - eps, t0, t0 + eps, Q(39, 20)):
        a = ("3/2", 0, t)
        r = model.decide(a, b)
        assert r.cutoff == r.samples == 5 and r.inversions == (0, 0, 2)
        assert r.t_nonnegative == (t <= t0) and r.t_strict == (t < t0)
        assert r.first_zero == ((3, 1) if t == t0 else None)
        assert r.first_negative_p == ((3, 1) if t > t0 else None)
        for n in range(6):
            start, values = model.row(a, b, n)
            for j, value in enumerate(values, start):
                if (n, j) == (3, 1):
                    assert value == (25 - 13 * t) / 280
                else:
                    assert value > 0
    print("Boundary: t = 19/10, 25/13 and 39/20 and both offsets of 2^-120 verified.")


def _positive(data, n, roots):
    """Test both multipliers at every site using scaled integers, n >= p."""
    a, b, scale = data
    p, q = len(a), len(b)
    assert n >= p and len(roots) == p+q
    for step, c in enumerate(roots):
        d = len(roots)-step
        for j in range(n-p, n-p+step+1):
            z = (1 + j//p) * scale + a[j % p]
            x = ((j+d)//q) * scale + b[(j+d) % q]
            if not -x < c < z:
                return False
    return True


def _joint_order():
    # Fractional parts are distinct. Independent shifts preserve them and
    # include ties between beta and -alpha, as well as negative mixed sums.
    cases = reduced = ordered = 0
    for q in range(1, 5):
        for levels in product(range(3), repeat=q):
            if min(levels):
                continue
            v = tuple(k + Q(j, q+1) for j, k in enumerate(levels))
            for b in permutations(v):
                for a in ((-Q(1, 2),), (-Q(3, 4), -Q(1, 2), Q(1, 3))):
                    data = model._integer_data(a, b)
                    roots = sorted(data[0] + tuple(-x for x in data[1]))
                    new, middle, old = _cutoffs(a, b)
                    assert model._cutoff(*data) == new
                    assert all(_positive(data, n, roots) for n in range(new, old+1))
                    if new > len(a):
                        assert not _positive(data, new-1, roots)
                    cases += 1
                    reduced += new < middle
                    ordered += b == tuple(sorted(b))
    print("Joint order:", cases, "systems,", ordered, "with increasing beta,",
          reduced, "strict improvements over sorting beta roots last.")

    # Check every permutation at the last obstructed row. Test an
    # alpha obstruction, a beta obstruction and a tie with -alpha.
    tried = 0
    for a, b in [((Q(3, 4), -Q(1, 2), Q(5, 4)), (Q(5, 4), Q(3, 2), 0)),
                 ((Q(0), Q(1, 3)), (Q(7, 3), Q(1, 2), 0)),
                 ((Q(0),), (Q(1, 2), 0, Q(1, 4)))]:
        data = model._integer_data(a, b)
        roots = data[0] + tuple(-x for x in data[1])
        n = model._cutoff(*data)-1
        assert n >= len(a)
        for order in set(permutations(roots)):
            assert not _positive(data, n, order)
            tried += 1
    print("All", tried, "distinct root orders fail to make every multiplier",
          "positive one row before the cutoff in three examples.")


def _intervals():
    # Test full and interpolated grids. Include identically zero sequences,
    # nonintegral roots, repeated roots, and consecutive or endpoint zeros.
    for values in product((-1, 0, 1), repeat=6):
        runs = model._runs(values, len(values))
        assert tuple(s for a, b, s in runs for _ in range(a, b)) == values
    rng = Random(82388)
    for _ in range(150):
        roots = [rng.randrange(-5, 607) for _ in range(rng.randrange(1, 12))]
        roots += [roots[0], 0, 2, 600]
        values = [prod(2 * i - x for x in roots) for i in range(301)]
        runs = model._runs(values[:len(roots) + 1], 301)
        assert runs[0][0] == 0 and runs[-1][1] == 301
        assert all(j == k and s != t for (_, j, s), (k, _, t) in zip(runs, runs[1:]))
        for i, j, s in runs:
            assert i < j and all((v > 0) - (v < 0) == s for v in values[i:j])
    h = 10**80
    samples = [(i - h)**2 * (i - 2*h) for i in range(4)]
    assert model._runs(samples, 3*h) == [
        (0, h, -1), (h, h+1, 0), (h+1, 2*h, -1), (2*h, 2*h+1, 0), (2*h+1, 3*h, 1)]
    print("Signs: 729 short grids, 150 polynomial grids and roots at 10^80 and 2*10^80.")


def _rectangular():
    # The first cutoff is set by the beta span, the second by the alpha span.
    # Check every interpolated row also on the part beyond the sampling grid.
    total = 0
    for a, b in [(("1/3", 0), ("119/2", "242/3", 0)),
                 (("1101/10", "25/3", 0), ("1/2", 0))]:
        data = model._integer_data(a, b)
        p, q = len(a), len(b)
        r = model.decide(a, b)
        assert lcm(p, q) == 6 and p + q == 5 and r.samples == p + 6*16
        hits = {-1: [], 0: []}
        for base in range(p + 6):
            if base < p:
                indices = [base]
            else:
                indices = range(base, r.cutoff, 6)
                samples = [model._coefficients(*data, n)[0] for n in indices[:16]]
                polynomials = [model._newton(seq) for seq in zip(*samples)]
            for step, n in enumerate(indices):
                start, exact = model.row(a, b, n)
                if base >= p and step >= 16:
                    nums = [model._eval(c, step) for c in polynomials]
                    den = sum(nums)
                    assert den > 0 and exact == tuple(Q(x, den) for x in nums)
                    total += 1
                for j, v in enumerate(exact, start):
                    if v <= 0:
                        hits[-1 if v else 0].append((n, j))
        assert min(hits[-1], default=None) == r.first_negative_p
        assert min(hits[0], default=None) == r.first_zero
    print("Rectangular bands: 6 residue classes,", total, "rows beyond interpolation samples.")


def _stress():
    # For n=3k+3, m=n-3. At s=zeta_m and s=zeta_{m+1} the row identity,
    # divided by the first basis polynomial, reads P[n,m] plus at most one
    # more term. Equating the two values sets P[n,m+1] to zero. Solving this
    # linear equation for the last column exponent gives t below.
    b = (Q(1, 2), Q(2, 3), Q(0))
    for k in (0, 50, 10**18, 10**40):
        m, n = 3*k, 3*k + 3
        u = k + Q(3, 2)
        def weight(s):
            return ((s-u) * s * prod(s+v for v in b) /
                    prod(s + j//3 + b[j % 3] for j in range(m+1, m+7)))
        z0, z1 = k + 1 + u, k + 1
        left, right = weight(z0), weight(z1)
        t = (z0*left - z1*right) / (left - right)
        if k == 0:
            assert t == Q(25, 13)
        a = (u, 0, t)
        # Instrument the actual expansion calls to exclude a hidden prefix scan.
        with patch.object(model, "_coefficients", wraps=model._coefficients) as expand:
            r = model.decide(a, b)
        p, q = len(a), len(b)
        bound = p + lcm(p, q) * (1 + (p + q)*(p + q + 1)//2)
        assert expand.call_count == r.samples == min(bound, r.cutoff)
        assert max(c.args[-1] for c in expand.call_args_list) < bound
        assert r.cutoff == (6*k+8 if k else 5)
        assert r.first_zero == (n, m + 1) and r.parity_ok
        assert r.first_negative_p == ((3, 0) if k else None)
        assert model.row(a, b, n)[1][1] == 0
        assert min(model.row(a, b, r.cutoff)[1]) > 0
        if k == 50:
            zeros = []
            for i in range(r.cutoff):
                start, vals = model.row(a, b, i)
                zeros.extend((i, j) for j, x in enumerate(vals, start) if x == 0)
            assert zeros == [(n, m + 1)]
        print("Stress: k =", k, "cutoff =", r.cutoff,
              "samples =", r.samples, "first zero =", r.first_zero)


def _domain():
    for a, b in [((), (0,)), ((0,), ()), ((0, 1), (0,)), ((0,), (1, 1)),
                 ((0,), ("1/3", "-2/3")), (("-1/4",), ("-3/4",)),
                 ((-2,), ("1/2",)), ((0.1,), (0,)), ((False,), (0,))]:
        for func, args in [(model.row, (a, b, 0)), (model.decide, (a, b))]:
            try:
                func(*args)
            except (TypeError, ValueError):
                continue
            raise AssertionError("Invalid input accepted")
    for n in (-1, 0.1, True):
        try:
            model.row([0], [0], n)
        except ValueError:
            continue
        raise AssertionError("Invalid row index accepted")
    print("Domain: 9 rejected parameter pairs and 3 rejected row indices.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled")
    _domain()
    _examples()
    _systems()
    _joint_order()
    _intervals()
    _rectangular()
    _stress()
    print("All checks passed.")
