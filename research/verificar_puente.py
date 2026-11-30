#!/usr/bin/env python3
"""Comprobación exacta del puente binomial Toeplitz--Jacobi para (p,q)=(1,q).

Ejecutar con Python 3 y su biblioteca estándar. La matriz de Jacobi se
construye a partir de los momentos de los pesos de Jacobi usando eliminación
de Gauss. La segunda matriz se construye a partir de los saltos binomiales
del paseo centrado y de su función armónica h(i)=i+1. Los índices son de
salida por filas y de llegada por columnas. Todos los cálculos son racionales.
"""

from fractions import Fraction as F
from math import comb, factorial


def rising(x, n):
    value = 1
    for k in range(n):
        value *= x + k
    return value


def jacobi_moments(q, size):
    """M[qu+d,n] con la constante común elegida para dar M[0,0]=1."""
    largest_moment = size - 1 + (size - 1) // q
    first = [F(1)]
    for n in range(largest_moment):
        # Cociente de los momentos para el primer peso, de su transformada Mellin.
        ratio = F(q * n + q + 1, q * n + 2 * q + 1)
        for k in range(1, q + 1):
            ratio *= (n + 1 + F(k, q + 1)) / (n + 1 + F(k, q))
        first.append(first[-1] * ratio)
    matrix = []
    for i in range(size):
        u, d = divmod(i, q)
        matrix.append([
            first[n] * F(q * n + q + 1, q * n + q + d + 1)
            for n in range(u, u + size)
        ])
    return matrix


def unit_lower_factor(matrix):
    upper = [row.copy() for row in matrix]
    size = len(matrix)
    lower = [[F(int(i == j)) for j in range(size)] for i in range(size)]
    for k in range(size):
        assert upper[k][k] > 0, (size, k, upper[k][k])
        for i in range(k + 1, size):
            factor = upper[i][k] / upper[k][k]
            lower[i][k] = factor
            for j in range(k, size):
                upper[i][j] -= factor * upper[k][j]
    return lower


def jacobi_chain(q, rows):
    # Las q filas adicionales contienen todos los destinos de las filas ensayadas.
    size = rows + q
    lower = unit_lower_factor(jacobi_moments(q, size))
    # h=L^{-1}1 porque las q densidades tienen el mismo coeficiente en x=1.
    endpoint = []
    for i in range(size):
        endpoint.append(1 - sum(lower[i][k] * endpoint[k] for k in range(i)))
    assert all(value > 0 for value in endpoint)
    recurrence = []
    for i in range(rows):
        # L T = Lambda_q L fija cada fila completa por sustitución progresiva.
        recurrence.append([
            lower[i + q][j] - sum(lower[i][k] * recurrence[k][j] for k in range(i))
            for j in range(size)
        ])
    return [
        [value * endpoint[j] / endpoint[i] for j, value in enumerate(row)]
        for i, row in enumerate(recurrence)
    ]


def toeplitz_transition(q, i, j):
    offset = j - i + 1
    if offset < 0 or offset > q + 1:
        return F(0)
    edge = F((q + 1) ** (q + 1), q**q)
    centered_weight = F(q) ** (i - j) * comb(q + 1, offset) / edge
    return F(j + 1, i + 1) * centered_weight


def check_matrices():
    total = 0
    for q in range(1, 8):
        rows = 2 * q + 3
        chain = jacobi_chain(q, rows)
        for i, row in enumerate(chain):
            assert sum(row) == 1, (q, i)
            for j, value in enumerate(row):
                expected = toeplitz_transition(q, i, j)
                assert value == expected, (q, i, j, value, expected)
                total += 1
        print(f"q={q}: {rows} filas completas, filas 0 a {rows - 1}, incluida la frontera.")
    print(f"{total} entradas idénticas tras normalizar en el extremo.")


def arrival_ratio(q, state, n):
    """(T^n)[state,0]/(T^n)[0,0] por inversión de Lagrange."""
    return F((state + 1) * rising(n - state + 1, state), rising(q * n + q + 2, state))


def weight_ratio(q, row, n):
    return F(q * n + q + 1, q * n + q + row + 1)


def check_weight_basis():
    total = 0
    for q in range(1, 11):
        for d in range(q):
            # Interpolar en n=0,...,d. La matriz es triangular porque
            # un camino desde el estado s necesita al menos s pasos para llegar a 0.
            coefficients = []
            for n in range(d + 1):
                partial = sum(c * arrival_ratio(q, s, n) for s, c in enumerate(coefficients))
                coefficients.append((weight_ratio(q, d, n) - partial) / arrival_ratio(q, n, n))
            diagonal = F(factorial(d), (d + 1) * rising(1 + F(d + 1, q), d))
            assert coefficients[d] == diagonal
            for n in range(d + 1, d + 14):
                value = sum(c * arrival_ratio(q, s, n) for s, c in enumerate(coefficients))
                assert value == weight_ratio(q, d, n), (q, d, n)
                total += 1
    print(f"{total} identidades de momentos verificadas fuera de los nodos de interpolación.")


if __name__ == "__main__":
    check_matrices()
    check_weight_basis()
