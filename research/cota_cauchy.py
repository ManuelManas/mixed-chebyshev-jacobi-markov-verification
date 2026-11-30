"""Comprobación independiente del teorema 5.41 de Jacobi, v18, pp. 40-41.

Tomando p=q=2, a=b=(0,3/2), alpha=(0,1/2), todos los factores Gamma se
cancelan. M[i,j]=1/(B[i]+z[j]), con B[2v]=v, B[2v+1]=v+3/2 y z[j]=1+j/2.
Las abscisas de cada familia son distintas y las sumas son positivas.
La fórmula de Cauchy garantiza normalidad ordinaria en todos los órdenes.

Para M=L U, L unitaria, sus primeros subdiagonales S(n)=L[n+1,n] valen
  prod(h<n, (B[n+1]-B[h])/(B[n]-B[h])) *
  prod(t<=n, (B[n]+z[t])/(B[n+1]+z[t])).
Esto divide dos determinantes de Cauchy. Al separar índices pares e impares,
los productos telescópicos dan las dos funciones racionales de v que siguen.
La identidad LT=shift_2(L) implica T[n+1,n+2]=S(n+2)-S(n).

La comprobación calcula también T a partir de la eliminación de los momentos
y de una resolución triangular, sin usar las fórmulas explícitas para S o T.
Se necesita Python 3.9 o posterior y su biblioteca estándar.
"""

from fractions import Fraction
from math import prod


def pole(n, b2=Fraction(3, 2)):
    cycle, parity = divmod(n, 2)
    return cycle + b2 * parity


def node(n, p=2):
    return 1 + Fraction(n, p)


# Cada par (a,b) representa el factor a*v+b. En cada rama, S es el
# producto de sus factores de arriba dividido por el producto de los de abajo.
EVEN = (
    [(-2, 1), (2, 1), (2, 2), (2, 3), (2, 3), (2, 4)],
    [(0, 3), (4, 3), (4, 4), (4, 5)],
)
ODD = (
    [(4, 4)],
    [(2, 1), (2, 4)],
)


def polynomial_at(factors, v):
    return prod(a * v + b for a, b in factors)


def subdiagonal(n):
    v, parity = divmod(n, 2)
    top, bottom = (EVEN, ODD)[parity]
    return Fraction(polynomial_at(top, v), polynomial_at(bottom, v))


def cauchy_minor_ratio(n, p=2, b2=Fraction(3, 2)):
    b, next_b = pole(n, b2), pole(n + 1, b2)
    row_factors = ((next_b - pole(h, b2)) / (b - pole(h, b2)) for h in range(n))
    node_factors = ((b + node(t, p)) / (next_b + node(t, p)) for t in range(n + 1))
    return prod(row_factors) * prod(node_factors)


def lower_moment_factor(size, p=2, b2=Fraction(3, 2)):
    upper = [[1 / (pole(i, b2) + node(j, p)) for j in range(size)] for i in range(size)]
    lower = [[Fraction(i == j) for j in range(size)] for i in range(size)]
    for j in range(size):
        for i in range(j + 1, size):
            lower[i][j] = upper[i][j] / upper[j][j]
            for h in range(j + 1, size):
                upper[i][h] -= lower[i][j] * upper[j][h]
    return lower


def canonical_column(lower, column, last_row):
    solution = []
    for i in range(last_row + 1):
        known = sum(lower[i][k] * solution[k] for k in range(i))
        solution.append(lower[i + 2][column] - known)
    return solution


def leading_term(factors):
    degree = sum(a != 0 for a, b in factors)
    coefficient = prod((a if a else b) for a, b in factors)
    return degree, coefficient


def limiting_entry(parity):
    top, bottom = (EVEN, ODD)[parity]
    top_degree, top_coefficient = leading_term(top)
    bottom_degree, bottom_coefficient = leading_term(bottom)
    degree = top_degree - bottom_degree
    coefficient = Fraction(top_coefficient, bottom_coefficient)
    # Para R(v) racional, con R(v)~c*v^d y d distinto de cero,
    # R(v+1)-R(v)~d*c*v^(d-1), por la expansión de Laurent en infinito.
    # En la variable n=2v+paridad el coeficiente se divide por 2^(d-1).
    return degree - 1, degree * coefficient / Fraction(2)**(degree - 1)


def rectangle(size, b2):
    """Para p=1, q=2, S(2v+e)=R(v) K(v), con R racional y
    K(v)=prod_{t=0}^{2v+e}(v+a+t)/(v+a+t+delta). Aquí a=1+e*b2.
    Las razones Gamma, o la suma de logaritmos, dan K(v)→3^(-delta).
    La razón exacta K(v+1)/K(v) agrupada abajo tiene coeficiente de 1/v
    delta-3*delta/3=0. Si R(v)~C*v^d, se sigue que
    T[2v+e+1,2v+e+2]~d*C*3^(-delta)*v^(d-1).
    """
    lower = lower_moment_factor(size, p=1, b2=b2)
    for parity in (0, 1):
        a = 1 + parity * b2
        delta = pole(parity + 1, b2) - pole(parity, b2)
        if b2 == Fraction(1, 2):
            # B[n]=n/2; la parte de Vandermonde de Cauchy es n+1.
            top, bottom = [(2, parity + 1)], [(0, 1)]
        elif parity == 0:
            top, bottom = [(-2, 1), (2, 1), (2, 3)], [(0, 3)]
        else:
            top, bottom = [(2, 2)], [(2, 1), (2, 3)]

        def nodes_product(v):
            return prod((v + a + t) / (v + a + t + delta)
                        for t in range(2 * v + parity + 1))

        def multiplier(v):
            return Fraction(polynomial_at(top, v), polynomial_at(bottom, v)) * nodes_product(v)

        for n in range(parity, size - 3, 2):
            v = n // 2
            ratio = (v + a + delta) / (v + a)
            for k in (1, 2, 3):
                tail = 3 * v + a + parity + k
                ratio *= tail / (tail + delta)
            assert ratio == nodes_product(v + 1) / nodes_product(v)
            assert multiplier(v) == cauchy_minor_ratio(n, 1, b2) == lower[n + 1][n]
            assert canonical_column(lower, n + 2, n + 1)[-1] == multiplier(v + 1) - multiplier(v)
        top_degree, top_coefficient = leading_term(top)
        bottom_degree, bottom_coefficient = leading_term(bottom)
        degree = top_degree - bottom_degree
        limit = degree * Fraction(top_coefficient, bottom_coefficient) / Fraction(2)**(degree - 1)
        expected = (0, 2) if b2 == Fraction(1, 2) else ((2, -2) if parity == 0 else (-2, -2))
        assert (degree - 1, limit) == expected
        print(f"p=1, q=2, b2={b2}, paridad={parity}: "
              f"T[n+1,n+2]/n^({degree-1}) tiende a ({limit})*3^({-delta}).")


def main():
    size = 30
    lower = lower_moment_factor(size)
    for n in range(size - 1):
        assert lower[n + 1][n] == cauchy_minor_ratio(n) == subdiagonal(n)
    for n in range(size - 3):
        direct = canonical_column(lower, n + 2, n + 1)[-1]
        assert direct == subdiagonal(n + 2) - subdiagonal(n)
    print("Cauchy y eliminación coinciden exactamente en 29 multiplicadores y 27 entradas de T.")
    for n in (0, 1, 2, 3):
        print(f"n={n}: T[n+1,n+2]={subdiagonal(n+2)-subdiagonal(n)}")
    assert limiting_entry(0) == (2, Fraction(-1, 4))
    assert limiting_entry(1) == (-2, -4)
    print("n par: T[n+1,n+2]/n² tiende a -1/4.")
    print("n impar: n² T[n+1,n+2] tiende a -4.")
    for b2 in (Fraction(3, 2), Fraction(1, 2)):
        rectangle(size, b2)


if __name__ == "__main__":
    main()
