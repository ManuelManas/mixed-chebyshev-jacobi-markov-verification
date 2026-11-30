"""Verificar el menor inicial I^+_{2,N} por eliminación de los momentos de Jacobi."""
from fractions import Fraction as F
from functools import lru_cache
from math import prod

A = [F(0), F(31,20), F(8,5)]
B = [F(1,2), F(2), F(3)]
Q = len(A)


@lru_cache(None)
def moment_factor(exponent, shift):
    if shift == 0:
        return F(1)
    point = exponent + shift
    return moment_factor(exponent, shift-1) * prod((point+a)/(point+b) for a,b in zip(A,B))


def moment(row, col, alpha):
    u, j = divmod(row,Q)
    v, i = divmod(col,len(alpha))
    return moment_factor(alpha[i], u+v)/(1+alpha[i]+u+v+B[j])


def leading_determinants(rows, alpha):
    """Devuelve todos los determinantes principales desde orden cero."""
    size = len(rows)
    matrix = [[moment(row,col,alpha) for col in range(size)] for row in rows]
    determinants = [F(1)]
    for k in range(size):
        pivot = matrix[k][k]
        assert pivot != 0
        determinants.append(determinants[-1]*pivot)
        for row in range(k+1,size):
            factor=matrix[row][k]/pivot
            for col in range(k+1,size):
                matrix[row][col] -= factor*matrix[k][col]
    return determinants


def calculate(alpha, order):
    """Identidad de menores iniciales superiores del manuscrito, con s=2."""
    size = order+2
    usual = leading_determinants(range(size),alpha)
    shifted = leading_determinants([0,1]+list(range(3,size+1)),alpha)
    return [shifted[n+2]/usual[n+2] for n in range(order+1)]


if __name__ == '__main__':
    cases = [((F(-1,6), F(1,6)), 50), ((F(0), F(1,3)), 52)]
    for alpha, expected_order in cases:
        minors = calculate(alpha, 55)
        assert all(value > 0 for value in minors[:expected_order])
        assert minors[expected_order] < 0
        print('alpha =', tuple(map(str,alpha)))
        print('Primer orden negativo en la familia de desplazamiento dos:', expected_order)
        print(f'I^+_(2,{expected_order}) =', minors[expected_order])
