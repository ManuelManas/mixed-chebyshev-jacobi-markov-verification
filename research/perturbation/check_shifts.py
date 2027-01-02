"""Finite check of the perturbation following Example 4.26.

Here p=1, q=3 and alpha=0. Remove a common positive column factor
from the Mellin moments and perform rational elimination without pivoting.
The analytic argument in the article establishes the infinite assertion.
"""
from fractions import Fraction as Q
from math import prod

def upper_diagonals(epsilon, rows):
    a = (Q(0), 1+epsilon, Q(3,2))
    b = (Q(1), Q(5,3), Q(7,3))
    def moment(n, z):
        level, j = divmod(n, 3)
        return prod((z+u+x)/(z+u+y) for u in range(level)
                    for x, y in zip(a, b)) / (z+level+b[j])
    M = [[moment(n,k+1) for k in range(rows)] for n in range(rows+3)]
    def pivots(start):
        A = [row[:] for row in M[start:start+rows]]
        d = []
        for i in range(rows):
            pivot=A[i][i]
            assert pivot, (epsilon, start, i)
            d.append(pivot)
            for k in range(i+1,rows):
                c=A[k][i]/pivot
                for j in range(i+1,rows):
                    A[k][j]-=c*A[i][j]
        return d
    D=[pivots(s) for s in range(4)]
    if not epsilon:
        assert all(p>0 for row in D for p in row)
    def c(i,k):
        return ((b[k]-a[k])*prod(b[i]-b[h] for h in range(k))
                /prod(b[i]-a[h] for h in range(k+1)))
    minor=c(1,0)*c(2,1)-c(1,1)*c(2,0)
    assert minor == -18*epsilon/(35*(4-3*epsilon))
    return [[D[s][n]/D[s-1][n] for s in (1,2,3)] for n in range(rows)]

if __name__ == "__main__":
    for e, target in zip((Q(0), Q(1,3), Q(1,4), Q(1,5), Q(1,10), Q(1,20)),
                         (None, (3,1), (3,1), (4,1), (6,1), (8,1))):
        u=upper_diagonals(e,24)
        first=next(((n,j) for n,row in enumerate(u)
                    for j,v in enumerate(row,1) if v<0), None)
        assert first == target
        print("epsilon =", e, "first (row, factor) with negative diagonal in rows 0 to 23 =", first)
