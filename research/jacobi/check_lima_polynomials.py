"""Check the monic type-II polynomials in the binomial specialization using rational arithmetic.

The Jacobi construction uses the step-line moment functionals and polynomial
elimination. The independent target uses the constant recurrence (8.25) of
H. Lima. The parameters shifted by c are tested through the Mellin formula
with alpha=-c. All indexing starts at zero except the labels of row weights.
"""

from fractions import Fraction
from math import comb, prod


def jacobi_weights(rank, last, shift):
    """Moments of the effective weights x^alpha w_j with m_1(0)=1."""
    upper = [Fraction(k, rank + 1) + shift for k in range(1, rank + 1)]
    lower = [Fraction(k, rank) + shift for k in range(1, rank + 1)]
    s0 = 1 - shift
    weights = []
    for bj in lower:
        moments = [(s0 + lower[0]) / (s0 + bj)]
        for n in range(last):
            s = s0 + n
            quotient = (s + bj) / (s + 1 + bj)
            quotient *= prod((s + a) / (s + b) for a, b in zip(upper, lower))
            moments.append(moments[-1] * quotient)
        weights.append(moments)
    return weights


def monic_jacobi(weights, last):
    """Successive elimination against the ordered moment rows, in x powers."""
    rank = len(weights)
    polynomials = []
    pivots = []
    for n in range(last + 1):
        coefficients = [Fraction(0)] * n + [Fraction(1)]
        for i, basis in enumerate(polynomials):
            shift, label = divmod(i, rank)
            functional = weights[label]
            pairing = sum(c * functional[k + shift] for k, c in enumerate(coefficients))
            multiplier = pairing / pivots[i]
            for k, b in enumerate(basis):
                coefficients[k] -= multiplier * b
        shift, label = divmod(n, rank)
        pivot = sum(c * weights[label][k + shift] for k, c in enumerate(coefficients))
        assert pivot != 0, (rank, n)
        pivots.append(pivot)
        polynomials.append(coefficients)
    return polynomials


def monic_lima(rank, last):
    """Generate the monic polynomials on [0,1] from Lima's constant recurrence."""
    scale = Fraction(rank**rank, (rank + 1)**(rank + 1))
    band = [comb(rank + 1, k + 1) * scale**(k + 1) for k in range(rank + 1)]
    polys = [[Fraction(1)]]
    for n in range(last):
        next_poly = [Fraction(0)] + polys[n]
        for k in range(min(n, rank) + 1):
            for degree, coefficient in enumerate(polys[n-k]):
                next_poly[degree] -= band[k] * coefficient
        polys.append(next_poly)
    return polys


def check_moment_quotient(rank, moments):
    """Reduced linear factors of the normalized first-weight moment quotient."""
    numerator = [1 + Fraction(k, rank + 1) for k in range(1, rank + 1)]
    denominator = [2 + Fraction(1, rank)] + [1 + Fraction(k, rank) for k in range(2, rank + 1)]
    assert set(numerator).isdisjoint(denominator)
    for n in range(len(moments)-1):
        formula = prod(n + a for a in numerator) / prod(n + b for b in denominator)
        assert moments[n + 1] / moments[n] == formula
    if rank == 1:
        assert numerator == [Fraction(3, 2)] and denominator == [Fraction(3)]
    else:
        assert len(numerator) == len(denominator) == rank and rank > 1


def recover_from_returns(rank, moments):
    """Recover both monic polynomials solely from u_0 through u_(2r)."""
    matrix = []
    for n in range(2*rank):
        x = Fraction(n+1)
        ratio = moments[n+1]/moments[n]
        powers = [x**k for k in range(rank)]
        matrix.append(powers + [-ratio*v for v in powers] + [(ratio-1)*x**rank])
    # Unknowns are the coefficients below the leading terms of the two monic
    # polynomials. A pivot in every column verifies uniqueness for this rank.
    for i in range(2*rank):
        pivot = next(j for j in range(i, 2*rank) if matrix[j][i])
        matrix[i], matrix[pivot] = matrix[pivot], matrix[i]
        matrix[i] = [v / matrix[i][i] for v in matrix[i]]
        for j in range(2*rank):
            if j != i:
                matrix[j] = [v - matrix[j][i]*b for v,b in zip(matrix[j],matrix[i])]
    solution = [row[-1] for row in matrix]
    for coeffs, roots in (
            (solution[:rank], [-Fraction(k,rank+1) for k in range(1,rank+1)]),
            (solution[rank:], [-1-Fraction(1,rank)]+[-Fraction(k,rank) for k in range(2,rank+1)])):
        assert all(x**rank+sum(v*x**k for k,v in enumerate(coeffs)) == 0 for x in roots)


def main():
    count = 0
    coefficient_count = 0
    for rank in range(1, 8):
        last = 2 * rank + 4
        expected = monic_lima(rank, last)
        for shift in (Fraction(0), Fraction(2, 7)):
            weights = jacobi_weights(rank, last + last // rank, shift)
            actual = monic_jacobi(weights, last)
            for n, (left, right) in enumerate(zip(actual, expected)):
                assert left == right, (rank, shift, n)
                # Independently form the terminating hypergeometric polynomial.
                series = [Fraction(1)]
                for k in range(n):
                    value = series[-1] * Fraction(k-n, k+1)
                    value *= prod((k+1+Fraction(n+j, rank)) /
                                  (k+1+Fraction(j, rank+1)) for j in range(1,rank+1))
                    series.append(value)
                assert [v/series[-1] for v in series] == left
                count += 1
                coefficient_count += n + 1
            check_moment_quotient(rank, weights[0])
            recover_from_returns(rank, weights[0][:2*rank+1])
        print(f"r={rank}, n=0..{last}, c=0,2/7: monic coefficients agree; moment quotient degree {rank}/{rank}.")
    print(f"{count} exact polynomial comparisons; {coefficient_count} rational coefficients, including the leading terms.")


if __name__ == "__main__":
    main()
