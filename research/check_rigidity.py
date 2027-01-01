"""Exact checks for the Jacobi--Toeplitz rigidity theorem.

Run python3 check_rigidity.py beside local_rows.py, using Python 3.9+
without -O. Finite tests complement the proof for all states.
"""
from fractions import Fraction as Q
from math import comb

from local_rows import row


def centered(q, roots, omega, tilt):
    """Expand omega times the symbol factors before applying the tilt."""
    coeff = [Q(omega)]
    for beta in roots:
        coeff = [a + beta*b for a, b in zip(coeff + [0], [0] + coeff)]
    z = Q(tilt)
    endpoint = sum(c*z**(j-q) for j, c in enumerate(coeff))
    pi = {q-j: c*z**(j-q)/endpoint for j, c in enumerate(coeff)}
    assert sum(pi.values()) == 1 and min(pi.values()) > 0
    assert sum(k*v for k, v in pi.items()) == 0
    return endpoint, pi


def binomial(p, q, beta=Q(1), omega=Q(1)):
    w = p+q
    endpoint, pi = centered(q, [beta]*w, omega, Q(q, p)/beta)
    assert endpoint == omega*beta**q*Q(w**w, p**p*q**q)
    assert all(pi[j-p] == Q(comb(w, j)*p**j*q**(w-j), w**w)
               for j in range(w+1))
    return pi


def transform(pi, i, h):
    first = max(0, i+min(pi))
    values = tuple(pi[j-i]*h(j)/h(i) for j in range(first, i+max(pi)+1))
    assert sum(values) == 1 and min(values) > 0
    return first, values


def factors(r, i):
    """Apply V and then r copies of U to a point mass."""
    down = Q(r*i, (r+1)*(i+1))
    v = [down, 1-down]
    for _ in range(r):
        v = [(r*a+b)/(r+1) for a, b in zip(v+[Q(0)], [Q(0)]+v)]
    return max(0, i-1), tuple(v if i else v[1:])


def common(r):
    d = r+1
    pi = binomial(1, r)
    dual = binomial(r, 1)
    assert all(dual[-k] == v for k, v in pi.items())
    for beta, omega in [(Q(5, 3), Q(11, 7)), (Q(2, 9), Q(3, 5))]:
        assert binomial(1, r, beta, omega) == pi
    shifts = [Q(0), Q(7, 3), -1-Q(1, d)+Q(1, 2**40)]
    if r == 1:
        shifts.append(Q(-3))  # The one-weight domain uses mixed exponents.
    count = 0
    for i in list(range(24)) + [10**18+j for j in range(r)]:
        expected = transform(pi, i, lambda j: j+1)
        assert factors(r, i) == expected
        for c in shifts:
            a = tuple(Q(k, d)+c for k in range(1, d))
            b = tuple(Q(k, r)+c for k in range(1, d))
            assert row(a, b, (-c,), i) == expected
            count += 1
    return count


def controls():
    """Equal first rows or equal holding probabilities need not suffice."""
    # The arcsine chain and the common semicircle chain have the same row 0.
    # A two-weight perturbation preserves only the holding probability.
    for r, data in [(1, ((0,), (Q(-1, 2),), (Q(-1, 2),))),
                    (2, ((Q(2, 5), Q(2, 3)), (Q(5, 8), 1), (0,)))]:
        pi = binomial(1, r)
        a = row(*data, 0)
        b = transform(pi, 0, lambda j: j+1)
        assert a[1][0] == b[1][0] and (a == b) == (r == 1)
        assert row(*data, 1) != transform(pi, 1, lambda j: j+1)
    _, unequal = centered(1, (Q(2), Q(1, 2)), Q(7, 3), 1)
    assert unequal[0] == Q(5, 9) != binomial(1, 1)[0]


def boundary():
    """Test the affine continuation forced by an eventually rational ratio."""
    for p in range(1, 8):
        for q in range(1, 8):
            pi = binomial(p, q)
            # Affine slope one, value c at zero, zero on the negative axis.
            def defect(i, c):
                return i+c-sum(v*(i+k+c) for k, v in pi.items() if i+k >= 0)
            for c in (Q(1), Q(3, 2), Q(17, 7)):
                assert defect(p-1, c) == pi[-p]*(c-1)
            if p > 1:
                assert defect(p-2, Q(1)) == -pi[-p]
            else:
                assert all(defect(i, Q(1)) == 0 for i in range(12))
    # For (p,q)=(2,1) the recurrence has the additional root -1/8.
    # The two boundary zeros fix its coefficient and the affine intercept.
    pi = binomial(2, 1)

    def h(i):
        return i+Q(10, 9)+Q(-1, 8)**i/72

    assert h(-1) == h(-2) == 0
    for i in range(64):
        assert i+1 <= h(i) <= i+2
        assert h(i) == sum(v*h(i+k) for k, v in pi.items())
        assert h(i+1)/h(i) != (i+1+Q(10, 9))/(i+Q(10, 9))
    # This Jacobi--Pineiro example even matches the entire row at zero.
    jp = ((0,), (Q(7, 8),), (Q(1, 2), Q(2, 3)))
    assert row(*jp, 0) == transform(pi, 0, h)
    assert row(*jp, 1) != transform(pi, 1, h)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    rows = sum(common(r) for r in range(1, 13))
    print("Common chain: r=1..12,", rows, "exact shifted Jacobi rows,",
          "three symbol scales, transposition and stochastic factors.")
    controls()
    print("Distinct chains: arcsine, two-weight perturbation and unequal roots.")
    boundary()
    print("Boundary: 49 bandwidth pairs, exact (2,1) harmonic function",
          "and Jacobi-Pineiro comparison.")
