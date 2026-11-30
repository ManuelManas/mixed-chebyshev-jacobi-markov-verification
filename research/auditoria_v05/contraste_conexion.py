#!/usr/bin/env python3
"""Finite exact check of Proposition 5.4, Jacobi manuscript v18.

Uses only the Python 3 standard library. For every admissible pair of
increasing lists of a given length, compare the prefix criterion with
the signs of all structurally permitted minors of the connection matrix.
Check each row of the connection formula at three additional rational nodes.
"""

from fractions import Fraction
from itertools import combinations
from math import gcd, prod


def determinant(rows):
    """Bareiss elimination over the integers, with row pivoting for zero pivots."""
    matrix = [list(row) for row in rows]
    previous_pivot = 1
    sign = 1

    for col in range(len(matrix) - 1):
        pivot_row = next(
            (row for row in range(col, len(matrix)) if matrix[row][col]), None
        )
        if pivot_row is None:
            return 0
        if pivot_row != col:
            matrix[col], matrix[pivot_row] = matrix[pivot_row], matrix[col]
            sign *= -1

        pivot = matrix[col][col]
        for row in range(col + 1, len(matrix)):
            for end in range(col + 1, len(matrix)):
                numerator = matrix[row][end] * pivot - matrix[row][col] * matrix[col][end]
                value, remainder = divmod(numerator, previous_pivot)
                if remainder:
                    raise ArithmeticError("Bareiss division was not exact")
                matrix[row][end] = value
        previous_pivot = pivot

    return sign * matrix[-1][-1]


def connection_row(a, b, n):
    """Use the connection formula, simplifying the diagonal before evaluation."""
    row = []
    for k in range(len(a)):
        if k > n:
            value = Fraction(0)
        else:
            value = Fraction(
                prod(b[n] - b[i] for i in range(k)),
                prod(b[n] - a[i] for i in range(k)),
            )
            if k < n:
                value *= Fraction(b[k] - a[k], b[n] - a[k])
        row.append(value)
    return row


def connection_matrix(a, b):
    """Check the change of basis independently and positively scale each row to integers."""
    matrix = []
    for n in range(len(a)):
        row = connection_row(a, b, n)
        for node in (11, 17, 23):
            newton_values = [Fraction(1)]
            for k in range(len(a) - 1):
                quotient = Fraction(node + a[k], node + b[k + 1])
                newton_values.append(newton_values[-1] * quotient)
            check = sum(c * g for c, g in zip(row, newton_values))
            if check != Fraction(node + b[0], node + b[n]):
                raise ValueError(f"Connection fails for {a=}, {b=}, {n=}, {node=}")

        scale = 1
        for value in row:
            scale = scale * value.denominator // gcd(scale, value.denominator)
        matrix.append([int(value * scale) for value in row])
    return matrix


def prefix_criterion(a, b):
    remaining_a = list(a)
    remaining_b = list(b)
    while remaining_b and remaining_b[0] in remaining_a:
        remaining_a.remove(remaining_b.pop(0))
    return len(remaining_a) < 2 or remaining_a[-2] < remaining_b[0]


def minor_positions(q):
    """Enumerate exactly the nonempty minors allowed by the lower triangular pattern."""
    allowed = []
    for order in range(1, q + 1):
        index_sets = list(combinations(range(q), order))
        for rows in index_sets:
            for cols in index_sets:
                if all(i >= j for i, j in zip(rows, cols)):
                    allowed.append((rows, cols))
    return allowed


def main():
    print("Comprobación exacta de la proposición 5.4, manuscrito Jacobi v18.")
    print("Listas crecientes en {0,...,6}, con a_h <= b_h. Un par ordenado de listas por matriz.")
    print("Todos los menores no vacíos permitidos por el patrón triangular, incluidos sus ceros.")
    print("Cada fila se contrasta además con la base de Newton en los tres nodos 11, 17 y 23.")
    print("q   matrices   matrices TN   menores examinados   evaluaciones de filas")
    totals = [0, 0, 0, 0]

    for q in range(1, 6):
        lists = list(combinations(range(7), q))
        allowed = minor_positions(q)
        matrix_count = tn_count = minor_count = 0
        for a in lists:
            for b in lists:
                if any(left > right for left, right in zip(a, b)):
                    continue
                matrix = connection_matrix(a, b)
                is_tn = True
                for rows, cols in allowed:
                    block = [[matrix[i][j] for j in cols] for i in rows]
                    if determinant(block) < 0:
                        is_tn = False
                    minor_count += 1

                if is_tn != prefix_criterion(a, b):
                    raise ValueError(f"Prefix criterion fails for {a=}, {b=}, {is_tn=}")
                matrix_count += 1
                tn_count += int(is_tn)

        values = (matrix_count, tn_count, minor_count, 3 * q * matrix_count)
        totals = [total + value for total, value in zip(totals, values)]
        print(f"{q:<3} {values[0]:>8} {values[1]:>12} {values[2]:>20} {values[3]:>22}")

    print(
        f"Total: {totals[0]} matrices para otros tantos pares de listas, {totals[1]} TN, "
        f"{totals[2]} menores examinados y {totals[3]} evaluaciones de filas."
    )
    print("El criterio coincidió con los signos de los menores en toda la malla finita.")


if __name__ == "__main__":
    main()
