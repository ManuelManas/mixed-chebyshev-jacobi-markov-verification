"""Contrastes racionales de (61) y del criterio de cuatro pesos, desde los momentos."""
from fractions import Fraction as F
from math import prod
from cuatro_pesos import alpha, gamma, monic_polynomial, difference, rising


def unit_lower(matrix):
    n = len(matrix)
    lower = [[F(i == j) for j in range(n)] for i in range(n)]
    upper = [row[:] for row in matrix]
    for j in range(n):
        assert upper[j][j] != 0
        for i in range(j + 1, n):
            lower[i][j] = upper[i][j] / upper[j][j]
            for k in range(j, n):
                upper[i][k] -= lower[i][j] * upper[j][k]
    return lower


def solve_lower(left, right):
    n = len(left)
    solution = [row[:] for row in right]
    for i in range(n):
        for j in range(n):
            solution[i][j] = (right[i][j] - sum(
                left[i][h] * solution[h][j] for h in range(i)
            )) / left[i][i]
    return solution


def cauchy_test():
    # p=1, q=2, alpha=0, a=b=(0,1/2). Multiplication by x shifts one column.
    n = 5
    def moments(shift):
        return [[1/(F(i, 2) + j + shift + 1) for j in range(n)] for i in range(n)]
    lower = solve_lower(unit_lower(moments(0)), unit_lower(moments(1)))
    assert all(lower[i][j] == 0 for i in range(n) for j in range(n) if i-j not in (0, 1))
    unit = [[F(i == j) for j in range(n)] for i in range(n)]
    inverse = solve_lower(lower, unit)
    signed = [[(-1)**(i+j) * inverse[i][j] for j in range(n)] for i in range(n)]
    def minor(col):
        return signed[2][0]*signed[3][col]-signed[2][col]*signed[3][0]
    assert minor(1) == minor(2) == 0
    ratios = [signed[i][0]/signed[i][1] for i in range(1,n)]
    assert all(r == F(2,15) for r in ratios)
    print("Jacobi p=1, q=2, a=b=(0,1/2), alpha=0")
    print("k=1: cociente inferior constante:", ratios[0])
    print("k=2,n=2: menores numerador y denominador:", minor(1), minor(2))


def four_weights():
    basis = [monic_polynomial(n) for n in range(9)]
    count = 0
    for n in range(8):
        xpn = [F(0)] + basis[n]
        coeff = {}
        for j in reversed(range(n+2)):
            coeff[j] = xpn[j]
            for h in range(j+1):
                xpn[h] -= coeff[j] * basis[j][h]
        assert all(x == 0 for x in xpn)
        assert all(val > 0 if j >= n-4 else val == 0 for j,val in coeff.items())
        count += sum(j >= n-4 for j in coeff)
        if n == 3:
            assert coeff[1] == F(327227936,184022648849)
            actual = coeff[1]
    # Formula regularizada: diferencia de primer orden de g en los dos nodos.
    def g(z):
        return z*prod(z-x for x in alpha[:3])/rising(z+gamma+1,4)
    x, y = alpha[0]+1, alpha[1]+1
    regular = (g(x)-g(y))/(x-y)
    assert regular == difference(3,2) == F(292167800,29251707849)
    wrong = difference(3,2,cancel_after_specializing=True)
    assert wrong == F(-3835577,2321564115)
    print("Cuatro pesos: filas 0..7. Entradas activas positivas por momentos:", count)
    print("Diferencia regularizada:", regular, "cancelacion en z:", wrong)
    print("Coeficiente efectivo b_3^(2):", actual)


def check_factor_symbols():
    # Uniform scalar Jacobi measure. Multiplication by x on its monic polynomials
    # has diagonal 1/2 and entry n^2/(4(4 n^2-1)) on subdiagonal n>=1.
    hilbert = [[F(1, i+j+1) for j in range(3)] for i in range(3)]
    t = [[F(1,2), F(1), F(0)], [F(1,12), F(1,2), F(1)], [F(0), F(1,15), F(1,2)]]
    moment_upper = solve_lower(unit_lower(hilbert), hilbert)
    t_upper = solve_lower(unit_lower(t), t)
    assert moment_upper[0][2] == F(1,3) and t_upper[0][2] == 0
    print("Jacobi uniforme: M=LU da U[0,2]=1/3; T=LDU da U[0,2]=0.")


if __name__ == "__main__":
    cauchy_test()
    four_weights()
    check_factor_symbols()
