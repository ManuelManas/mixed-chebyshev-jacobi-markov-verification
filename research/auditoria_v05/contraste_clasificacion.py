"""Contraste racional de la región BTP del teorema 5.15 y del ejemplo 5.37.

Se obtiene T directamente de los momentos: se calcula el factor L unitario
y se resuelve L T = Lambda_q L. Se evalúan todos los menores iniciales de T
permitidos por la banda hasta el orden 7. En el ejemplo 5.37 se calculan los
cuatro determinantes de momentos que definen la entrada de U_2.
"""
from fractions import Fraction as F
from itertools import permutations
from math import prod

from controles_v14 import solve_lower, unit_lower


def determinant(rows):
    """Eliminación gaussiana racional con intercambio de filas."""
    matrix = [row[:] for row in rows]
    sign = 1
    for j in range(len(matrix)):
        pivot_row = next((i for i in range(j, len(matrix)) if matrix[i][j]), None)
        if pivot_row is None:
            return F(0)
        if pivot_row != j:
            matrix[j], matrix[pivot_row] = matrix[pivot_row], matrix[j]
            sign *= -1
        for i in range(j + 1, len(matrix)):
            multiplier = matrix[i][j] / matrix[j][j]
            for h in range(j + 1, len(matrix)):
                matrix[i][h] -= multiplier * matrix[j][h]
    return sign * prod((matrix[j][j] for j in range(len(matrix))), start=F(1))


def moment_lower(a, b, alpha, size):
    # Dividir la columna de nodo z por R(z)>0 deja L sin cambios.
    p, q = len(alpha), len(a)
    nodes = [alpha[j % p] + j // p + 1 for j in range(size)]
    matrix = []
    for i in range(size):
        cycle, row = divmod(i, q)
        values = []
        for z in nodes:
            value = 1 / (z + cycle + b[row])
            for left, right in zip(a, b):
                for h in range(cycle):
                    value *= (z + left + h) / (z + right + h)
            values.append(value)
        matrix.append(values)
    return unit_lower(matrix)


def initial_minor_check(a, b, alpha, max_order):
    p, q = len(alpha), len(a)
    # La fila r+n-1 y la columna s+n-1 deben quedar en el bloque de T.
    size = max_order + max(p, q)
    lower = moment_lower(a, b, alpha, size + q)
    leading = [row[:size] for row in lower[:size]]
    shifted = [row[:size] for row in lower[q:]]
    recurrence = solve_lower(leading, shifted)
    shifts = [(0, s) for s in range(q + 1)] + [(r, 0) for r in range(1, p + 1)]
    count = 0
    all_positive = True
    for n in range(1, max_order + 1):
        for r, s in shifts:
            block = [row[s:s + n] for row in recurrence[r:r + n]]
            if determinant(block) <= 0:
                all_positive = False
            count += 1
    return all_positive, count


def check_classification():
    row_pairs = (
        ((0,), (0,)),
        ((0, F(1, 4)), (F(1, 10), F(3, 8))),
        ((0, F(1, 3), F(5, 6)), (F(1, 10), F(3, 4), F(4, 3))),
        ((0, F(1, 3), F(11, 6)), (F(1, 10), F(3, 4), F(13, 6))),
        ((0, F(2, 5), F(4, 3)), (F(2, 5), F(4, 3), 2)),
    )
    alpha_lists = (
        (F(0),),
        (F(1, 7), F(-1, 8)),
        (F(1, 7), F(-1, 8), F(1, 4)),
        (F(1, 7), F(-1, 8), F(3, 2)),
    )
    inside = outside = minors = 0
    for a, b in row_pairs:
        for labels in alpha_lists:
            for alpha in permutations(labels):
                # Comprobar que cada caso está en el dominio ordinario del enunciado.
                assert all(left <= right for left, right in zip(a, b))
                assert a[0] > -1 and min(alpha) + a[0] > -1
                assert all(F(x - y).denominator > 1 for x in alpha for y in alpha if x != y)
                assert all(x <= y or F(x - y).denominator > 1 for x in a for y in b)
                expected = a[-1] < b[0] + 1 and max(alpha) - min(alpha) < 1
                observed, count = initial_minor_check(a, b, alpha, 7)
                assert expected == observed, (a, b, alpha, expected, observed)
                inside += int(expected)
                outside += int(not expected)
                minors += count

    assert (inside, outside, minors) == (36, 39, 3220)
    print(f"Teorema 5.15: {inside + outside} casos, {minors} menores iniciales de órdenes 1 a 7.")
    print(f"Dentro de la región: {inside} casos con todos los menores examinados positivos.")
    print(f"Fuera de la región: {outside} casos con al menos un menor examinado no positivo.")


def check_counterexample():
    a = (F(0), F(1, 10), F(6, 5), F(7, 5), F(8, 5))
    b = tuple(value + 1 for value in a)

    def shifted_moment_minor(shift, n):
        rows = []
        for row_index in range(shift, shift + n):
            cycle, row = divmod(row_index, len(a))
            values = []
            for col in range(n):
                z = F(col + 1 + cycle)  # p=1, alpha_1=0.
                # Gamma(z+a_h)/Gamma(z+a_h+1)=1/(z+a_h).
                values.append(1 / ((z + b[row]) * prod(z + value for value in a)))
            rows.append(values)
        return determinant(rows)

    numerator = shifted_moment_minor(1, 3) * shifted_moment_minor(2, 4)
    denominator = shifted_moment_minor(1, 4) * shifted_moment_minor(2, 3)
    assert denominator != 0
    actual = numerator / denominator
    assert actual == F(-104719, 19859375), actual
    print(f"Ejemplo 5.37: los cuatro menores de momentos dan (U_2)[3,3] = {actual}.")


if __name__ == "__main__":
    check_classification()
    check_counterexample()
