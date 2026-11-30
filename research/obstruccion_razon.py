"""Certify a degree bound for an exact ratio of successive excursion moments.

Run with Python 3 (standard library). Each determinant is computed modulo
1,000,000,007. A nonzero residue proves nonsingularity over the rationals
and over the complex numbers.
"""

from math import comb


def half_line_returns(parameters, pole_order, steps):
    coefficients = [1]
    for beta in parameters:
        updated = coefficients + [0]
        for i, coefficient in enumerate(coefficients):
            updated[i + 1] += beta * coefficient
        coefficients = updated

    # Symbol coefficient of z^d is the weight of the jump -d.
    jumps = [(pole_order - i, c) for i, c in enumerate(coefficients)]
    last = {0: 1}
    moments = [1]
    for _ in range(steps):
        following = {}
        for height, count in last.items():
            for increment, weight in jumps:
                target = height + increment
                if target >= 0:
                    following[target] = following.get(target, 0) + count * weight
        moments.append(following[0])
        last = following
    return moments


def ratio_matrix(moments, degree, start=0):
    size = 2 * (degree + 1)
    rows = []
    for n in range(start, start + size):
        powers = [n**k for k in range(degree + 1)]
        rows.append([moments[n] * power for power in powers] +
                    [-moments[n + 1] * power for power in powers])
    return rows


def determinant_mod(matrix, prime):
    size = len(matrix)
    entries = [[x % prime for x in row] for row in matrix]
    determinant = 1
    for col in range(size):
        pivot = next((i for i in range(col, size) if entries[i][col]), None)
        if pivot is None:
            return 0
        if pivot != col:
            entries[col], entries[pivot] = entries[pivot], entries[col]
            determinant = -determinant
        diagonal = entries[col][col]
        determinant = determinant * diagonal % prime
        inverse = pow(diagonal, -1, prime)
        for i in range(col + 1, size):
            multiplier = entries[i][col] * inverse % prime
            for j in range(col, size):
                entries[i][j] = (entries[i][j] - multiplier * entries[col][j]) % prime
    return determinant


def exact_determinant(matrix):
    """Fraction-free elimination, used for the smaller same-band certificates."""
    data = [row.copy() for row in matrix]
    sign, previous = 1, 1
    for k in range(len(data) - 1):
        j = next((i for i in range(k, len(data)) if data[i][k]), None)
        if j is None:
            return 0
        if j != k:
            data[k], data[j] = data[j], data[k]
            sign *= -1
        pivot = data[k][k]
        for i in range(k + 1, len(data)):
            for j in range(k + 1, len(data)):
                numerator = pivot * data[i][j] - data[i][k] * data[k][j]
                result, remainder = divmod(numerator, previous)
                assert remainder == 0
                data[i][j] = result
        previous = pivot
    return sign * data[-1][-1]


def main():
    degree = 12
    size = 2 * (degree + 1)
    prime = 1_000_000_007
    # Positive control: scalar binomial moments form the shifted Catalan family.
    control = half_line_returns((1, 1), 1, size)
    assert control == [comb(2 * (n + 1), n) // (n + 1) for n in range(size + 1)]
    assert determinant_mod(ratio_matrix(control, degree), prime) == 0

    for p, q, beta in [(1, 1, (1, 4)), (1, 2, (1, 2, 5)), (2, 2, (1,) * 4)]:
        assert p + q == len(beta)
        moments = half_line_returns(beta, q, size)
        determinant = determinant_mod(ratio_matrix(moments, degree), prime)
        same_band = exact_determinant(ratio_matrix(moments, q))
        print(f"(p,q)=({p},{q}), beta={beta}, u[0:4]={moments[:4]}, "
              f"det mod {prime} = {determinant}, degree-{q} det = {same_band}")
        assert determinant and same_band


if __name__ == "__main__":
    main()
