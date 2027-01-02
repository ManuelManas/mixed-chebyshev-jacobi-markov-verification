"""Check signs of shifted moment determinants and the prescribed factors. Python 3, no dependencies."""
from fractions import Fraction as Q
from math import prod
from itertools import combinations
from collections import Counter


def determinant(table):
    a = [list(row) for row in table]
    d = Q(1)
    for k in range(len(a)):
        if not a[k][k]:
            i = next((i for i in range(k+1,len(a)) if a[i][k]), None)
            if i is None:
                return Q(0)
            d, a[k], a[i] = -d, a[i], a[k]
        d *= a[k][k]
        for i in range(k+1,len(a)):
            mult = a[i][k] / a[k][k]
            for h in range(k+1,len(a)):
                a[i][h] -= a[k][h] * mult
    return d


def check(a, b, alpha, counts):
    q, p = len(a), len(alpha)
    assert a[-1] < b[0]+1 and set(a).isdisjoint(b)
    assert all(x < y for x,y in zip(a,b))
    assert alpha[-1] < alpha[0]+1 and alpha[0]+a[0]>-1
    def B(i):
        return b[i%q]+i//q
    def A(i):
        return a[(i-1)%q]+(i-1)//q
    def node(i):
        return alpha[i%p]+i//p+1
    def phi(i,x):
        return prod(((x+A(h))/(x+B(h)) for h in range(1,i+1)),start=Q(1))
    def moment(i,x):
        u, j = divmod(i,q)
        return (x+b[0])/(x+u+b[j])*prod((x+k+aa)/(x+k+bb)
                                       for aa,bb in zip(a,b) for k in range(u))
    def c(i,k):
        return ((b[k]-a[k])*prod(b[i]-b[l] for l in range(k)) /
               prod(b[i]-a[l] for l in range(k+1)))
    def E(s):
        return (prod(b[j]-a[j] for j in range(q-s))
                *prod(b[i]-a[j] for i,j in combinations(range(q-s),2))
                *prod(b[j]-b[i] for i,j in combinations(range(s,q),2))
                /prod(b[i]-a[h] for i in range(s,q) for h in range(q-s)))
    def coef(z,s):
        out=[]
        for h in range(s):
            v=[]
            for j in range(q):
                v.append(((-a[j])**h*z[j]-sum(v[l]*phi(l,-a[j]) for l in range(j)))/phi(j,-a[j]))
            out.append(v)
        return out
    def minor(A,rows,cols):
        return determinant([[A[i][j] for j in cols] for i in rows])
    C = [[c(i,k) for k in range(q)] for i in range(q)]
    top=2*q+3
    G = [[phi(i,node(j)) for j in range(top)] for i in range(top+q)]
    M = [[moment(i,node(j)) for j in range(top)] for i in range(top+q)]
    for s in range(1,q):
        assert E(s)==minor(C,range(s,q),range(q-s))
        counts["corner minors"]+=1
        if E(s)<0:
            counts["negative corner minors"]+=1
        for n in range(q-s,top+1):
            z=[prod(-x-node(j) for j in range(n))/prod(B(k)-x for k in range(1,n+s)) for x in a]
            K=coef(z,s)
            val=Q(0)
            sigma=None
            for omit in combinations(range(q),s):
                rows=[i for i in range(n+s) if i not in omit]
                nn=minor(G,rows,range(n))
                assert nn>0
                sigma2=(-1)**sum(rows)*nn/minor(K,range(s),omit)
                assert sigma2 and (sigma==None or sigma2==sigma)
                counts["complementary minors"]+=1
                sigma=sigma2
                val+=nn*minor(C,range(s,q),[j for j in range(q) if j not in omit])
            assert sigma*(-1)**(n*(n-1)//2)>0
            if sigma<0:
                counts["negative scalar groups"]+=1
            val*=prod(c(i%q,i%q) for i in range(q,n+s))
            assert val==minor(M,range(s,n+s),range(n))
            counts["shifted moment determinants"]+=1
    if a[-2]<b[0]:
        for s in range(q+1):
            def ratio(n,s):
                return (minor(M,range(s,n+s),range(n))/minor(G,range(s,n+s),range(n))
                        / prod(c(i%q,i%q) for i in range(q,n+s)))
            for n in range(q,top):
                x = ratio(n,s)
                assert x>0
                if s==0:
                    assert x==determinant(C)
                elif s==q:
                    assert x==1
                if s>0:
                    def cross(H):
                        return ((minor(H,range(s-1,s+n-1),range(n))*minor(H,range(s,n+s+1),range(n+1)))/
                                (minor(H,range(s-1,s+n),range(n+1))*minor(H,range(s,n+s),range(n))))
                    now, prev=(n+s)%q,(n+s-1)%q
                    assert (cross(M)/cross(G)==c(now,now)/c(prev,prev)*ratio(n+1,s)*ratio(n,s-1)/x/ratio(n+1,s-1))
                    counts["cross ratios"]+=1


if __name__=="__main__":
    counts=Counter()
    cases=[
        ("0 1/2", "1/4 5/4", "0"),
        ("0 3/5 8/9", "1/5 2/3 5/3", "0 1/3"),
        ("0 1/6 1/2 4/5", "3/8 9/8 11/8 2", "-1/4 0 1/3"),
        ("0 1/7 2/7 4/7 6/7", "1/5 3/8 1 6/5 8/5", "1/11"),
        ("-1/4 0 1/8 3/4", "1/4 1/2 1 5/4", "0 2/9"),
        ("0 1/7 2/7 3/7 1", "1/2 2/3 5/6 3/2 5/3", "0 1/5 3/5 4/5")
    ]
    for case in cases:
        check(*(tuple(map(Q,L.split())) for L in case),counts)
    for what,n in counts.items():
        print(what,n)
