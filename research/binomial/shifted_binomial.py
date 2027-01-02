"""Verify the signs of shifted moment determinants in the binomial family.

Python 3.9 or later, standard library only. Coefficients are in ascending
order. Use --details to print the verified polynomial certificates.
"""
import argparse
import csv
from pathlib import Path
from fractions import Fraction as Q
from math import comb, factorial, gcd, lcm, prod


def trim(p):
    while len(p) > 1 and not p[-1]:
        p.pop()
    return p


def add(p, q, sign=1):
    out = list(p) + [0] * max(0, len(q)-len(p))
    for k, c in enumerate(q):
        out[k] += sign*c
    return trim(out)


def multiply(p, q):
    out = [0]*(len(p)+len(q)-1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i+j] += a*b
    return trim(out)


def shift(p, m):
    """Coefficients of p(X+m)."""
    return [sum(p[j]*comb(j, i)*m**(j-i) for j in range(i, len(p)))
            for i in range(len(p))]


def value(p, n):
    a = 0
    for b in reversed(p):
        a = a*n + b
    return a


def rising(x, n):
    return prod((x+i for i in range(n)), start=Q(1))


def column(r, j):
    """Interpolate a polynomial of degree below r using the first r Cauchy rows."""
    data = [Q(0) if n < j else
            rising(1+Q(j+1, r), n) / (factorial(j)*factorial(n-j))
            for n in range(r)]
    p, falling = [0], [1]
    row = data
    for k in range(r):
        p = add(p, [row[0]*t/factorial(k) for t in falling])
        falling = multiply(falling, [-k, 1])
        row = [y-x for x, y in zip(row, row[1:])]
    assert [value(p, n) for n in range(r)] == data
    return p


def polynomial_minor(columns, s):
    """Expand along the last row and reuse previously computed minors."""
    entries = [[shift(columns[j], i) for j in range(s)] for i in range(s)]
    minors = {0: [1]}
    for mask in range(1, 1 << s):
        selected = [j for j in range(s) if (mask >> j) & 1]
        i = len(selected)-1
        p = [0]
        for k, j in enumerate(selected):
            p = add(p, multiply(minors[mask ^ (1 << j)], entries[i][j]),
                    (-1)**(i+k))
        minors[mask] = p
    return minors[(1 << s)-1]


def primitive(p):
    """Write p=aP with a positive rational a and a primitive integer polynomial P."""
    den = lcm(*(x.denominator for x in p))
    nums = [int(x*den) for x in p]
    g = gcd(*nums)
    assert g > 0
    return Q(g, den), [k//g for k in nums]


def certificate(p):
    """Find the first shift with strictly uniform coefficient signs."""
    sign = 1 if p[-1] > 0 else -1

    def valid(m):
        return all(sign*x > 0 for x in shift(p, m))

    lo, hi = -1, 0
    while not valid(hi):
        lo, hi = hi, 2*hi+1
    while hi-lo > 1:
        mid = (hi+lo)//2
        if valid(mid):
            hi = mid
        else:
            lo = mid
    m = hi
    coeffs = shift(p, m)
    assert all(sign*x > 0 for x in coeffs)
    # Check each integer below m directly. The translation covers all N >= m.
    finite = [value(p, n) for n in range(m)]
    zeros = [i for i, y in enumerate(finite) if y == 0]
    changes = []
    previous = None
    for n, y in enumerate(finite + [coeffs[0]]):
        symbol = '+' if y > 0 else '-' if y < 0 else '0'
        if previous != symbol:
            changes.append((n, symbol))
            previous = symbol
    return m, coeffs, zeros, changes


def h(r, n):
    u, j = divmod(n, r)
    b = Q(j+1, r)
    return (prod(b-Q(t+1, r) for t in range(j))
            *prod(rising(1+b-Q(k+1, r+1), u) for k in range(r))
            /rising(1+Q(n+1, r), n))


def raw_moments(r, size):
    """Divide each moment column by its common positive factor R(z)."""
    a = [Q(j+1, r+1) for j in range(r)]
    b = [Q(j+1, r) for j in range(r)]
    result = []
    factor = [Q(1)]*size
    for n in range(size+r):
        level, j = divmod(n, r)
        if level and not j:
            for k in range(size):
                z = k+level
                factor[k] *= prod((z+x)/(z+y) for x, y in zip(a, b))
        result.append([factor[k]/(k+1+level+b[j]) for k in range(size)])
    return result


def direct(matrix, s, n):
    """Compute a rational determinant by elimination with row interchanges."""
    a = [row[:n] for row in matrix[s:s+n]]
    det = Q(1)
    for k in range(n):
        if not a[k][k]:
            idx = next((i for i in range(k+1, n) if a[i][k]), None)
            if idx is None:
                return Q(0)
            a[k], a[idx] = a[idx], a[k]
            det = -det
        det *= a[k][k]
        for i in range(k+1, n):
            c = a[i][k]/a[k][k]
            for j in range(k+1, n):
                a[i][j] -= c*a[k][j]
    return det


def check(r, signs, coefficients, details, last=14):
    columns = [column(r, j) for j in range(r)]
    moments = raw_moments(r, last)
    ordinary = [direct(moments, 0, n) for n in range(last+1)]
    assert all(x > 0 for x in ordinary)
    harmonic = [h(r, n) for n in range(last+r)]
    assert all(x > 0 for x in harmonic)
    for s in range(1, r+1):
        a, p = primitive(polynomial_minor(columns, s))
        assert len(p)-1 <= s*(r-s)
        assert p[0] > 0
        m, shifted, zeros, changes = certificate(p)
        intervals = ' '.join(f'{n}={symbol}' for n, symbol in changes)
        record = [r, s, len(p)-1, m, zeros, intervals]
        signs.append(list(map(str, record)))
        for k, (c, d) in enumerate(zip(p, shifted)):
            fields = [r, s, k, m, a.numerator, a.denominator, c, d]
            coefficients.append(list(map(str, fields)))
        details.extend([' '.join(signs[-1]), f'  positive factor = {a}',
                        f'  P(X) = {p}', f'  P(X+M) = {shifted}'])
        for n in range(last+1):
            factor = prod(harmonic[k]*r**k for k in range(n, n+s))
            assert direct(moments, s, n) == ordinary[n]*factor*a*value(p, n), (r, s, n)
        assert zeros == ([9] if (r, s) == (3, 1) else []), (r, s, zeros)
        if (r, s) == (3, 1):
            assert [a*x for x in p] == [Q(1), Q(7, 18), -Q(1, 18)]


def records():
    signs = [['r', 's', 'degree', 'M', 'integer_zeros', 'signs_from_index']]
    coefficients = [['r', 's', 'k', 'M', 'factor_numerator', 'factor_denominator',
                     'P_coefficient', 'translated_coefficient']]
    details = [' '.join(signs[0])]
    for rank in range(1, 8):
        check(rank, signs, coefficients, details)
    details.append('All 28 polynomial certificates and 420 shifted determinants verified.')
    return signs, coefficients, details


def verify():
    directory = Path(__file__).resolve().parent
    signs, coefficients, details = records()
    for name, rows in [('signs.csv', signs), ('coefficients.csv', coefficients)]:
        with (directory / name).open(encoding='utf-8', newline='') as stream:
            if list(csv.reader(stream)) != rows:
                raise SystemExit(f'Computed values differ from {name}.')
    if (directory / 'details.txt').read_text(encoding='utf-8').splitlines() != details:
        raise SystemExit('Computed values differ from details.txt.')
    return details


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run Python without -O or -OO to enable all checks.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--details', action='store_true')
    args = parser.parse_args()
    lines = verify()
    print(*lines if args.details else lines[-1:], sep='\n')
