"""Reconstrucciones exactas de la sección 6, con la biblioteca estándar."""
from fractions import Fraction as F


def solve(matrix, rhs):
    """Resolver un sistema por eliminación con pivote no nulo."""
    n = len(rhs)
    rows = [[F(x) for x in row] + [F(y)] for row, y in zip(matrix, rhs)]
    for j in range(n):
        pivot = next(i for i in range(j, n) if rows[i][j])
        rows[j], rows[pivot] = rows[pivot], rows[j]
        divisor = rows[j][j]
        rows[j] = [x / divisor for x in rows[j]]
        for i in range(n):
            if i != j:
                factor = rows[i][j]
                rows[i] = [x - factor*y for x, y in zip(rows[i], rows[j])]
    return [row[-1] for row in rows]


def reconstruct(moment, p, q, nrows):
    """Forma izquierda por ortogonalidad. Expansión monómica de xB_i por descenso."""
    basis = []
    for n in range(nrows + q):
        lhs = [[moment(i, j) for i in range(n)] for j in range(n)]
        basis.append(solve(lhs, [-moment(n, j) for j in range(n)]) + [F(1)])
    h = [sum(v) for v in basis]
    assert all(x > 0 for x in h)
    rows = []
    for n in range(nrows):
        residual = [F(0)] * q + basis[n]
        coefs = [F(0)] * len(residual)
        for j in reversed(range(len(residual))):
            coefs[j] = residual[j]
            for k, c in enumerate(basis[j]):
                residual[k] -= coefs[j]*c
        assert not any(residual)
        assert not any(coefs[:max(0, n-p)])
        row = [x*h[j]/h[n] for j, x in enumerate(coefs)]
        assert sum(row) == 1 and min(row) >= 0
        rows.append(row)
    return rows, h


def jacobi32(i, j):
    u, row = divmod(i, 2)
    v, col = divmod(j, 3)
    s = 1 + u + v + F(col-1, 3)
    return 1 / (s*(s+F(1,3))*(s + (1 if row == 0 else F(4,3))))


def poch(x, n):
    result = F(1)
    for i in range(n):
        result *= x+i
    return result


def returns(rows, steps):
    distribution = {0: F(1)}
    out = []
    for _ in range(steps):
        new = {}
        for i, weight in distribution.items():
            for j, prob in enumerate(rows[i]):
                if prob:
                    new[j] = new.get(j, 0) + weight*prob
        distribution = new
        out.append(distribution[0])
    return out


def scalar_moment(i, j):
    n = i+j
    return poch(F(3, 2), n) / poch(3, n)


def check():
    rows, h = reconstruct(jacobi32, 3, 2, 15)
    assert h[:6] == [1, F(1,6), F(5,12), F(7,165), F(90,1001), F(3,416)]
    stated = [
        '1/8 11/24 5/12',
        '1/24 29/120 61/132 14/55',
        '1/132 53/660 251/858 2021/5005 216/1001',
        '1/1584 1657/102960 909/8008 4622/15015 12555/32032 495/2912',
        '0 4/2925 2143/90090 54666/425425 24067/74256 149347/414960 1573/9690',
    ]
    assert rows[:5] == [[F(x) for x in line.split()] for line in stated]
    u = returns(rows, 8)
    assert u == [jacobi32(2*n, 0)/jacobi32(0, 0) for n in range(1, 9)]
    first = []
    for i, value in enumerate(u):
        first.append(value - sum(first[k]*u[i-1-k] for k in range(i)))
    assert first[:3] == [F(1,8), F(47,2112), F(1031,118272)]
    print('Jacobi (3,2): cinco filas, seis valores del vector armónico, ocho retornos y tres primeros retornos exactos.')

    scalar, _ = reconstruct(scalar_moment, 1, 1, 13)
    for n, row in enumerate(scalar):
        toeplitz = [F(0)]*(n+2)
        if n:
            toeplitz[n-1] = F(n, 4*(n+1))
        toeplitz[n] = F(1,2)
        toeplitz[n+1] = F(n+2, 4*(n+1))
        assert row == toeplitz
    print('Caso común: 13 filas completas del núcleo Jacobi coinciden con el núcleo de Chebyshev condicionado.')

if __name__ == '__main__':
    check()
