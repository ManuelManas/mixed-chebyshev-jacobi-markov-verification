"""Exact Gaussian elimination of the original Jacobi functionals.

Rows are reduced as mixed forms, in column order. This implementation does
not use a factor from the article or any module from its historical archive.
"""
from fractions import Fraction as F
from math import floor, prod


def data(*rows):
    return tuple(tuple(map(F,r.split())) for r in rows)


def echelon(params,N,shift=0):
    alpha,a,b=params
    p,q=len(alpha),len(a)
    basis=[]
    normalized=[]
    pivots=[]
    for n in range(N):
        u,j=divmod(n+shift,q)
        row=[]
        for k in range(N):
            v,i=divmod(k,p)
            s=alpha[i]+1
            term=F(1,s+u+v+b[j])
            for t in range(u+v):
                term*=prod(s+x+t for x in a)/prod(s+x+t for x in b)
            row.append(term)
        scalars=[F(0)]*n+[F(1)]
        for k in range(n):
            multiple=row[k]/pivots[k]
            for h in range(k+1):
                scalars[h]-=multiple*basis[k][h]
            for h in range(k,N):
                row[h]-=multiple*normalized[k][h]
        assert row[n]
        basis.append(scalars)
        normalized.append(row)
        pivots.append(row[n])
    return basis,pivots


def recurrence(params,last):
    p,q=len(params[0]),len(params[1])
    basis,_=echelon(params,last+q+1)
    rows=[]
    for n in range(last+1):
        residual=[F(0)]*q+basis[n]
        row=[F(0)]*len(residual)
        for k in range(len(residual)-1,-1,-1):
            row[k]=residual[k]
            for j,v in enumerate(basis[k]):
                residual[j]-=row[k]*v
        assert all(x==0 for x in residual)
        assert row[n+q]==1
        assert all(row[j]==0 for j in range(n-p))
        rows.append(row[max(0,n-p):])
    return rows


def check():
    first=data('-1/6 1/6','0 31/20 8/5','1/2 2 3')
    rows=recurrence(first,18)
    expected=list(map(F,('10439/54740','281853/10701670','1127412/1049707925','6209811/682000000000','275319/62968750','398470687252428/6342825267716027','865775223/259149027737600','16255547451/6334142412500','125484267863562/1173149644166885')))
    assert [min(row) for row in rows[:9]]==expected
    assert all(min(row)>0 for row in rows)
    for params,n,indices,expected in [
        (data('0 1/2','0 3/2 7/4','1 5/2 11/4'),2,(1,2),(-F(102,49),-F(1985,836))),
        (data('0','0 1/10 6/5 7/5 8/5','1 11/10 11/5 12/5 13/5'),3,(2,),(-F(104719,19859375),)),
    ]:
        for s,v in zip(indices,expected):
            assert echelon(params,n+1,s)[1][n]/echelon(params,n+1,s-1)[1][n]==v
    scenarios=[
        data('0','0 8/5','3/10 2'),
        data('1/2 0','0 4/5 11/5','1/3 1 3'),
        data('0','0 1/2 23/10','1/2 1 3'),
    ]
    for params in scenarios:
        alpha,a,b=params
        q=len(b)
        H=[sum(max(0,floor(z-x)) for z in a) for x in b]
        rows=recurrence(params,32)
        for n in range(20,32):
            expected_sign=(-1)**(H[n%q]+H[(n+1)%q])
            assert expected_sign*rows[n+1][-2]>0
    print('36 signs of the next-to-highest superdiagonal from exact moments, including odd crossings and a cancellation.')
    print('4 printed and 5 further row minima, all 19 rows by direct moments, and three negative Christoffel entries verified.')


if __name__=='__main__':
    check()
