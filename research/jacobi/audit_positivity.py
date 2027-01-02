"""Contrastes independientes de la matriz de conexión y los cocientes de menores, por aritmética exacta.
Python >= 3.9. No importa módulos del autor ni emplea sus verificadores.
"""
from fractions import Fraction as F
from itertools import combinations, permutations
from math import prod
from collections import Counter

def determinant(A):
    a = [list(row) for row in A]
    d = F(1)
    for i in range(len(a)):
        k = next((h for h in range(i, len(a)) if a[h][i]), None)
        if k is None:
            return 0
        if k != i:
            a[k], a[i] = a[i], a[k]
            d *= -1
        d *= a[i][i]
        for j in range(i+1, len(a)):
            if a[j][i]:
                t = F(a[j][i], a[i][i])
                for s in range(i+1, len(a)):
                    a[j][s] -= t*a[i][s]
    return d

def minor(M, I, J):
    return determinant([[M[i][j] for j in J] for i in I])

def classify():
    stats = Counter()
    for q in range(1, 6):
        grid = range(q+3)
        for a in combinations(grid, q):
            for b in combinations(grid, q):
                if any(x>y for x,y in zip(a,b)):
                    continue
                # Construir C directamente por evaluación e interpolación, sin la fórmula de sus entradas.
                cols = []
                for z in range(1, q+1):
                    g = [F(1, z+b[0])]
                    for j in range(1,q):
                        g.append(g[-1]*F(z+a[j-1],z+b[j]))
                    cols.append(g)
                T = determinant(cols)
                C = []
                for i in range(q):
                    v = [F(1,z+b[i]) for z in range(1,q+1)]
                    C.append([determinant([row[:j]+[val]+row[j+1:] for row,val in zip(cols,v)])/T
                              for j in range(q)])
                r = next((j for j,y in enumerate(b) if y not in a), q)
                aa = [x for x in a if x not in b[:r]]
                criterion = len(aa) < 2 or aa[-2] < b[r]
                is_tn = True
                for d in range(1,q+1):
                    for I in combinations(range(q), d):
                        for J in combinations(range(q), d):
                            if all(i>=j for i,j in zip(I,J)):
                                stats['minors']+=1
                                if minor(C,I,J) < 0:
                                    is_tn = False
                assert criterion == is_tn, (a,b,C)
                stats['pairs']+=1
                stats['TN' if is_tn else 'not_TN']+=1
                if any(x in b and y!=x for x,y in zip(a,b)):
                    stats['cross_cancellation']+=1
    print('Connection matrix:', dict(stats),flush=True)

def lower(M):
    A = [list(row) for row in M]
    n = len(A)
    L = [[F(int(i==j)) for j in range(n)] for i in range(n)]
    for i in range(n):
        assert A[i][i]
        for j in range(i+1,n):
            L[j][i]=A[j][i]/A[i][i]
            A[j][i:]=[x-L[j][i]*y for x,y in zip(A[j][i:],A[i][i:])]
    return L,A

def ratios():
    stats = Counter()
    for a,b in [((0,),(-F(1,2),)), ((0,1),(1,3)), ((0,1,2),(2,3,5)),
                ((0,F(3,2),F(7,4)),(1,F(5,2),F(11,4))),
                ((0,F(1,4),F(1,2),F(3,4)),)*2,
                ((0,F(1,10),F(6,5),F(7,5),F(8,5)),(1,F(11,10),F(11,5),F(12,5),F(13,5)))]:
        q = len(a)
        for p in (2,3,4):
            for alpha in permutations([F(i,p+1)-F(1,2) for i in range(p)]):
                z=lambda j: 1+alpha[j%p]+j//p
                B=lambda j: b[j%q]+j//q
                size=12
                # M_{i,j} dividido por M_{0,j}. La unidad inferior de la factorización no cambia.
                def moment(i,j):
                    u,h=divmod(i,q)
                    y=z(j)
                    if q==1:
                        return prod((y+a[0]+s)/(y+b[0]+1+s) for s in range(u)) * F(1)
                    return (y+b[0])/(y+u+b[h])*prod(
                        (y+x+s)/(y+d+s) for x,d in zip(a,b) for s in range(u))
                M=[[moment(i,j) for j in range(size+p)] for i in range(size)]
                calL,calU=lower([row[:size] for row in M])
                shifted,_=lower([row[p:] for row in M])
                # Q^- = Sigma (L_shift)^{-1} calL Sigma.
                Q=[row[:p] for row in calL]
                for i in range(size):
                    for j in range(p):
                        Q[i][j]-=sum(shifted[i][s]*Q[s][j] for s in range(i))
                Q=[[v*(-1)**(i+j) for j,v in enumerate(row)] for i,row in enumerate(Q)]
                for k in range(1,p):
                    x,y=z(k-1),z(k)
                    C=calU[k][k]/calU[k-1][k]
                    assert C*(y-x)>0
                    R=F(1)
                    old=None
                    for n in range(1,size-k+1):
                        t=z(n-1)+1
                        R *= (t-y)*(x+B(k+n-1))/((t-x)*(y+B(k+n-1)))
                        I=range(n,n+k)
                        actual=minor(Q,I,range(k))/minor(Q,I,list(range(k-1))+[k])
                        assert actual==C/(1-R)>0
                        assert old is None or old>actual
                        old=actual
                        stats['ascent' if y>x else 'descent']+=1
                stats['systems']+=1
    print('Lower ratios:',dict(stats), flush=True)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('No ejecute este programa con -O')
    ratios()
    classify()
