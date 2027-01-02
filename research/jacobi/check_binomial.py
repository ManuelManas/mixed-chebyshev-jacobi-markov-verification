"""Check binomial transition rows, the stochastic factors and the Vandermonde identity."""
from fractions import Fraction as F
from math import comb, prod
from local_rows import row
def fall(x,k):
    return prod(x-i for i in range(k))
def rise(x,k):
    return prod(x+i for i in range(k))

for q in range(1,11):
 d=q+1
 a=tuple(F(k,d) for k in range(1,q+1))
 b=tuple(F(k,q) for k in range(1,q+1))
 for n in list(range(5*q+1))+[10**9]:
    m,values=row(a,b,[0],n)
    assert all(v==F((n+k)*comb(d,k)*q**(d-k),(n+1)*d**d) for k,v in enumerate(values,m-n+1))
    # First take a downward or holding step V, then q upward or holding steps U.
    down=F(q*n,d*(n+1))
    probabilities={n:1-down}
    if n: probabilities[n-1]=down
    for _ in range(q):
        updated={}
        for i,v in probabilities.items():
            updated[i]=updated.get(i,0)+v*F(q,d)
            updated[i+1]=updated.get(i+1,0)+v*F(1,d)
        probabilities=updated
    assert min(probabilities)==m and tuple(probabilities[i] for i in sorted(probabilities))==values
    for j in range(d+1):
        y=F(5*j-3,7)
        X,Y=y-n,q*y+n+d
        assert rise(d*y,d)==sum(F((n+k)*comb(d,k),n+1)*fall(X,k)*fall(Y,d-k) for k in range(d+1))

print('Binomial transitions, stochastic factors and Vandermonde verified for q from 1 to 10.')
