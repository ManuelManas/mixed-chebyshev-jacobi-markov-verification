"""Reproduce las dos lecturas del criterio de cuatro pesos y comprueba la recurrencia por momentos beta."""
from fractions import Fraction as F
from math import prod


alpha = (F(3, 10), F(-9, 10), F(7, 10), F(-4, 5))
gamma = F(-1, 5)


def rising(x, n):
    return prod((x + i for i in range(n)), start=F(1))


def extended_alpha(i):
    cycle, offset = divmod(i - 1, 4)
    return cycle + alpha[offset]


def difference(n, j, cancel_after_specializing=False):
    cycle, offset = divmod(n, 4)
    nodes = [extended_alpha(i) for i in range(offset + 1, offset + 6 - j)]
    result = F(0)
    for z in nodes:
        numerator = (z + cycle) * prod(z + cycle - h for h in alpha)
        denominator = rising(z + gamma + 5 * cycle + offset - j, j + 2)
        if denominator:
            value = numerator / denominator
        else:
            assert (n, j, z) == (3, 2, alpha[3]) and numerator == 0
            # At a generic parameter the numerator at this node vanishes identically.
            value = F(0)
            if cancel_after_specializing:
                # At gamma=-1/5, cancel (z-alpha[3]) as polynomials in z first.
                value = z * prod(z - h for h in alpha[:3]) / rising(z - alpha[3] + 1, 3)
        result += value / prod(z - other for other in nodes if other != z)
    return result


def normalized_beta_moment(exponent, k):
    return rising(exponent + 1, k) / rising(exponent + gamma + 2, k)


def monic_polynomial(n):
    # Row k of the orthogonality system has exponent alpha[k mod 4] + floor(k/4).
    matrix = []
    for k in range(n):
        exponent = extended_alpha(k + 1)
        row = [normalized_beta_moment(exponent, i) for i in range(n)]
        matrix.append(row + [-normalized_beta_moment(exponent, n)])
    for k in range(n):
        pivot = matrix[k][k]
        assert pivot
        matrix[k] = [value / pivot for value in matrix[k]]
        for i in range(n):
            if i != k:
                multiplier = matrix[i][k]
                matrix[i] = [a - multiplier * b for a, b in zip(matrix[i], matrix[k])]
    return [row[-1] for row in matrix] + [F(1)]


def main():
    ordered = sorted(alpha)
    assert gamma > -1 and min(alpha) > -1
    assert all((y - x).denominator > 1 for x in ordered for y in ordered if x < y)
    assert ordered == [F(-9, 10), F(-4, 5), F(3, 10), F(7, 10)]
    # The first simplex has m=1, u2=1/10, u3=1/5, u4=3/5.
    assert max(alpha[1:]) < alpha[0] + 1
    for n in range(3, 8):
        for j in (2, 3):
            if n <= j:
                continue
            value = difference(n, j)
            assert value > 0
            print(f"Delta({n},{j}), continuidad en los parametros = {value}")
    assert difference(3, 2) == F(292167800, 29251707849)
    specialized = difference(3, 2, cancel_after_specializing=True)
    assert specialized == F(-3835577, 2321564115)
    print(f"Delta(3,2), cancelacion en z tras especializar = {specialized}")

    # Expand x P3 in the independent basis P0,...,P4 by descending leading terms.
    basis = [monic_polynomial(i) for i in range(5)]
    remainder = [F(0)] + basis[3]
    coefficients = {}
    for i in reversed(range(5)):
        coefficients[i] = remainder[i]
        for j in range(i + 1):
            remainder[j] -= coefficients[i] * basis[i][j]
    assert all(x == 0 for x in remainder)
    assert coefficients[1] == F(327227936, 184022648849)
    print(f"b_3^(2), por ortogonalidad beta = {coefficients[1]}")


if __name__ == "__main__":
    main()
