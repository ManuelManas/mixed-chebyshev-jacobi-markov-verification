"""Check delayed loss of positivity by exact elimination of shifted Mellin moments."""
from fractions import Fraction as Q
from itertools import product
from math import prod


def upper_pivots(epsilon, size):
    a = (0, 1 + epsilon, Q(3, 2))
    b = (1, Q(5, 3), Q(7, 3))
    matrix = [[] for _ in range(size + 3)]
    for k in range(size):
        x = Q(k + 1)
        g = Q(1)
        for n, row in enumerate(matrix):
            u, j = divmod(n, 3)
            if j == 0 and u:
                g *= prod(x + u - 1 + v for v in a) / prod(x + u - 1 + v for v in b)
            row.append(g / (x + u + b[j]))
    shifted = []
    for shift in range(4):
        rows = [row[:] for row in matrix[shift:shift+size]]
        pivots = []
        for k in range(size):
            pivot = rows[k][k]
            assert pivot != 0, (epsilon, shift, k)
            pivots.append(pivot)
            for i in range(k + 1, size):
                ratio = rows[i][k] / pivot
                for j in range(k + 1, size):
                    rows[i][j] -= ratio * rows[k][j]
        shifted.append(pivots)
    return [[shifted[s][n] / shifted[s-1][n] for n in range(size)] for s in (1, 2, 3)]


def connection_flag(epsilon):
    # Independently interpolate all three rational functions F_j / F_1 on positive nodes.
    a = (0, 1 + epsilon, Q(3, 2))
    b = (1, Q(5, 3), Q(7, 3))
    values = []
    for x in (Q(1), Q(2), Q(3)):
        g1 = (x + a[0]) / (x + b[1])
        g2 = g1 * (x + a[1]) / (x + b[2])
        values.append([Q(1), g1, g2] + [(x + b[0]) / (x + t) for t in b])
    for k in range(3):
        pivot = values[k][k]
        assert pivot
        values[k] = [v / pivot for v in values[k]]
        for i in range(3):
            if i != k:
                coef = values[i][k]
                values[i] = [u-coef*v for u,v in zip(values[i], values[k])]
    return values[0][4]*values[1][5]-values[0][5]*values[1][4]


if __name__ == '__main__':
    size = 27
    for e in (Q(0), Q(1,1024), Q(1,32), Q(1,4)):
        U = upper_pivots(e, size)
        f = connection_flag(e)
        assert f == -18*e/(35*(4-3*e))
        bad = sorted((n, s+1, str(U[s][n])) for s,n in product(range(3),range(size)) if U[s][n] < 0)
        print(f'epsilon = {e}; flag = {f}; {3*size-len(bad)}/{3*size} positive prescribed diagonals.')
        if bad:
            print('First negative row and factor, sign:', bad[0][:2], '-')
        if e <= Q(1,1024):
            assert not bad


def permutation_witness():
    alpha = (Q(1,3), Q(0))
    a = (Q(0), Q(5,4))
    b = (Q(1,8), Q(3,2))
    def moment(n, k):
        u, j = divmod(n, 2)
        v, i = divmod(k, 2)
        x = 1 + alpha[i] + v
        return (prod((x + t + h) / (x + t + l) for t in range(u)
                     for h, l in zip(a, b)) / (x + u + b[j]))
    def det3(nodes):
        rows=[[moment(i,k) for k in range(3)] for i in nodes]
        x,y,z = rows
        return x[0]*(y[1]*z[2]-y[2]*z[1])+x[1]*(y[2]*z[0]-y[0]*z[2])+x[2]*(y[0]*z[1]-y[1]*z[0])
    return det3([0,1,3])/det3([0,1,2])-moment(1,0)/moment(0,0)


if __name__ == '__main__':
    print('a = (0,5/4), b = (1/8,3/2), alpha = (1/3,0), T[1,2] =', permutation_witness())
