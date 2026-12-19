"""Finite exact test for the Jacobi recurrence of Theorem 4.29.

Python 3.9+, standard library. Run 'python3 -B finite_band.py' for examples.
With 'python3 -B finite_band.py --check', test_signs.py must be on the
import path. Only that optional cross-check uses a second file.

The inputs a, b and x are the two row lists and the labelled column
exponents alpha, given as integers, fractions or rational strings.
active_rows yields pairs (first column, contiguous active entries).
decide returns (cutoff, periodic signs, strictly positive, nonnegative)
for the entire infinite structural band, using (91) for the tail.

Let n be the number of rows requested, d = n+q, w = p+q. For n >= p
the parameter checks and initial products cost O(p^2+q^2) operations.
The cyclic products and all bidiagonal entries cost O(d*w) more.
Each of n rows takes at most w bidiagonal actions of width at most w+1.
The total is O(d*w+n*w^2) arithmetic operations and O(d*w) stored
rationals, linear in n at fixed bandwidth. This is not a bit bound.
The independent dense elimination in --check is outside this count.
"""
import argparse
from fractions import Fraction as Q
from math import floor, prod


def _parameters(a, b, x):
    a, b, x = (tuple(map(Q, seq)) for seq in (a, b, x))
    q, p = len(a), len(x)
    if p < 1 or q < 2 or len(b) != q:
        raise ValueError("Require p >= 1 and two row lists of length q >= 2")
    if a[0] <= -1 or a[0] + min(x) <= -1:
        raise ValueError("Integrability condition fails")
    if any(u >= v for seq in (a, b) for u, v in zip(seq, seq[1:])):
        raise ValueError("The row lists must be strictly increasing")
    if any(u > v for u, v in zip(a, b)):
        raise ValueError("Require a_h <= b_h")
    if any((u-v).denominator == 1 for i, u in enumerate(x) for v in x[:i]):
        raise ValueError("Column exponents coincide modulo integers")
    if any((u-v).denominator == 1 for u in a for v in b if u > v):
        raise ValueError("A positive integer difference a_h-b_j breaks normality")
    return a, b, x


def _tail(a, b, x):
    q, p = len(a), len(x)
    K = max(0, floor(a[-1]-b[0]))
    M = floor(max(x)-min(x))
    start = max(p*(M+1), p+q*K-1)
    eps = tuple((-1)**sum(max(0, floor(u-v)) for u in a) for v in b)
    return start, eps


def _factors(a, b, x, n):
    q, p = len(a), len(x)
    d = n+q
    # A starts at index 1. B, zeta and the periodic diagonal start at 0.
    A = [None] + [a[i % q]+i//q for i in range(d)]
    B = [b[i % q]+i//q for i in range(d)]
    z = [1+x[i % p]+i//p for i in range(d+p)]
    diag = [prod(((b[j]-b[h])/(b[j]-a[h]) for h in range(j)), start=Q(1))
            for j in range(q)]

    # Y[m,0] = F_m / prod_{t=0}^m (z_t+B_m), with F_0=1.
    # A_{h+q}=A_h+1, B_{m+q}=B_m+1 and z_{t+p}=z_t+1 cancel the
    # long products. The quotient below also holds when m < p.
    Y = [prod((B[m]-A[h] for h in range(1, m+1)), start=Q(1))
         / prod(z[t]+B[m] for t in range(m+1)) for m in range(q)]
    for m in range(n):
        Y.append(Y[m] * prod(B[m]+1-A[h] for h in range(1, q+1))
                 * prod(z[t]+B[m] for t in range(p))
                 / prod(z[t]+B[m] for t in range(m+1, m+p+q+1)))

    # For (56), sliding the denominator window from k to k+1 costs
    # a single quotient. Formula (57) then gives the fall in L_k.
    L = [[Q(0)]*n for _ in range(p)]
    for m in range(n):
        g = [(-1)**(m+1)*diag[m % q]*Y[m]]
        for k in range(p):
            g.append(g[k]*(z[k]+B[m])/(z[m+k+1]+B[m]))
        if m:
            for k in range(1, p+1):
                L[k-1][m] = (-g[k-1]/previous[k]
                             * (z[k+m-1]-z[k-1])/(z[k+m-1]+B[m-1]))
        previous = g

    # Y[m,s] = prod_{h=s+1}^m(B_m-A_h)/prod_{t=0}^{m-s}(z_t+B_m).
    # The factors B_m-A_s are nonzero by ordinary normality for s<=m.
    # The shortened product form of (72) also gives v_s(0) correctly.
    V = [[] for _ in range(q)]
    for m in range(d):
        y = [Y[m]]
        for s in range(1, min(m, q)+1):
            i = m-s
            y.append(y[-1]*(z[i+1]+B[m])/(B[m]-A[s]))
            V[s-1].append((z[i]+A[s])/(z[i]+B[m-1])*y[s]/previous[s-1])
        previous = y
    return L, diag, V


def active_rows(a, b, x, n):
    """Generate the first n rows of T in compact form, with exact signs."""
    a, b, x = _parameters(a, b, x)
    if not isinstance(n, int) or n < 0:
        raise ValueError("The number of rows must be a nonnegative integer")
    if not n:
        return
    L, diag, V = _factors(a, b, x, n)
    q = len(a)
    for i in range(n):
        # Row action of L_1 ... L_p D_0 V_q ... V_1 D_0^{-1}.
        first, row = i, [Q(1)]
        for lower in L:
            shift = int(first > 0)
            out = [Q(0)]*shift + row
            for j, entry in enumerate(row):
                if first+j > 0:
                    out[j+shift-1] += entry*lower[first+j]
            row, first = out, first-shift
        row = [value*diag[(first+j) % q] for j, value in enumerate(row)]
        for upper in reversed(V):
            out = [Q(0)] + row
            for j, entry in enumerate(row):
                out[j] += entry*upper[first+j]
            row = out
        yield first, tuple(value/diag[(first+j) % q] for j, value in enumerate(row))


def decide(a, b, x):
    """Decide both strict and weak positivity on all active positions."""
    a, b, x = _parameters(a, b, x)
    start, eps = _tail(a, b, x)
    if -1 in eps:  # eps[-1]=1, so a change of sign is unavoidable.
        return start, eps, False, False
    smallest = min(min(row) for _, row in active_rows(a, b, x, start))
    return start, eps, smallest > 0, smallest >= 0


EXAMPLES = (
    ((0, "1/2"), (0, "1/2"), ("3/2", 0)),
    ((0, "4/3", "5/3"), (0, "4/3", "5/3"), (0,)),
    ((0, "5/2"), ("1/5", 3), (0,)),
    ((0, "31/20", "8/5"), ("1/2", 2, 3), ("-1/6", "1/6")),
)


def examples():
    for data, (n, i, j, expected) in zip(
            EXAMPLES, ((4, 3, 1, Q(-9, 7000)), (3, 0, 2, Q(-154, 135)),
                       (4, 3, 2, Q(-363, 5915)), (4, 3, 3, None))):
        start, eps, strict, weak = decide(*data)
        assert start == n and strict == weak == (expected is None)
        rows = list(active_rows(*data, n))
        if expected is not None:
            first, row = rows[i]
            assert row[j-first] == expected
            print(f"N*={n}, eps={eps}, T[{i},{j}]={expected}")
        else:
            minima = [min(row) for _, row in rows]
            assert minima == [Q(10439, 54740), Q(281853, 10701670),
                              Q(1127412, 1049707925), Q(6209811, 682000000000)]
            print(f"N*={n}, eps={eps}, head minima:", *minima)


def _cases():
    yield from EXAMPLES
    yield (0, "1/2", "8/5"), ("1/2", 2, 3), (0, "1/3")
    yield (0, 1, "7/5", 3), ("3/5", "11/10", "7/5", "19/5"), ("1/7", "-1/5", "4/3")
    yield (0, "1/4", "1/2"), (0, "1/4", "1/2"), ("2/3", 0)
    yield (0, "2/5"), ("1/5", 1), ("5/2", "1/3", 0, "3/5")
    for q in range(2, 6):
        for gap in (1, 2, 3):
            a = [Q(0)] + [gap+Q(j, 13) for j in range(2, q+1)]
            b = [Q(1, 11)] + [a[j]+Q((j+gap) % 2, 23) for j in range(1, q)]
            for x in ((0,), ("1/4", 0), ("1/3", "-1/7", "6/5")):
                yield a, b, x
    for p in (1, 2, 3, 4):
        for k in (1, 2, 3):
            yield (0, 2*k+Q(1, 2)), (Q(1, 5), 2*k+1), tuple(Q(i, p) for i in range(p))
    for sign in (-1, 1):
        for k in (1, 2, 3):
            for m in (4, 16, 48):
                delta = Q(sign, 2**m)
                yield (0, k+delta), (0, k+1), (0, Q(2, 7))
                yield (0, Q(1, 2)), (0, 1), (k+delta, 0)


def cross_check():
    """Compare every active value to independent fraction-free elimination."""
    from test_signs import recurrence
    cases = head = tail = 0
    for data in _cases():
        a, b, x = _parameters(*data)
        p, q = len(x), len(a)
        start, eps, strict, weak = decide(a, b, x)
        n = start+3*q
        T, h = recurrence(a, b, x, n)
        rows = list(active_rows(a, b, x, n))
        assert rows[:start] == list(active_rows(a, b, x, start))
        assert len(rows) == n
        for i, (first, row) in enumerate(rows):
            assert first == max(0, i-p) and first+len(row) == i+q+1
            assert row == tuple(T[i][first:i+q+1]), (data, i)
            if i < start:
                head += len(row)
            else:
                tail += len(row)
                assert all(t*eps[i % q]*eps[j % q] > 0
                           for j, t in enumerate(row, first))
        low = min(min(t[max(0, i-p):i+q+1]) for i, t in enumerate(T))
        assert (strict, weak) == (low > 0, low >= 0)
        if data == EXAMPLES[1]:
            assert min(h) > 0
        if data == EXAMPLES[2]:
            assert h[2] == Q(-39, 176)
        cases += 1
    print(f"Dense cross-check passed: {cases} systems, {head+tail} exact entries "
          f"({head} in the head, {tail} from the cutoff).")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare with test_signs.py")
    args = parser.parse_args()
    examples()
    if args.check:
        cross_check()
