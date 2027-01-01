"""Exact certificate for the mixed (2,3) boundary. Python 3.9+, stdlib.
Put t=(3+4*x)/(2+2*x), x>0. Divide each moment column by its first entry.
Multiply row i by (1+x)**(i//3). All entries are polynomials in x.
The transformed T[i,j] is multiplied by (1+x)**(1+i//3-j//3).
Polynomials below are tuples with increasing powers of x. No imports from
finite_band or the reference elimination in the paper.
"""
from functools import lru_cache, reduce
from itertools import zip_longest
from fractions import Fraction as Q
def sub(a,b):
    v=[s-t for s,t in zip_longest(a,b,fillvalue=0)]
    while len(v)>1 and v[-1]==0:
        v.pop()
    return tuple(v)
def mul(a,b):
    v=[Q(0)]*(len(a)+len(b)-1)
    for i,c in enumerate(a):
        for j,d in enumerate(b):
            v[i+j]+=c*d
    while len(v)>1 and v[-1]==0:
        v.pop()
    return tuple(v)
@lru_cache(None)
def mat(i,j):
    u,r=divmod(i,3)
    z=1+j//2+Q(1-j%2,2)
    v=(z/(z+u+(0,2,Q(5,2))[r]),)
    for l in range(u):
        s=z+l
        c=(s+Q(3,2))/((s+2)*(s+Q(5,2)))
        v=mul(v,(c*(s+Q(3,2)),c*(s+2)))
    return v
@lru_cache(None)
def det(rows):
    if not rows:return (Q(1),)
    j=len(rows)-1
    v=(0,)
    for k,i in enumerate(rows):
        value=mul(mat(i,j),det(rows[:k]+rows[k+1:]))
        v=sub(v, value if (k+j)%2 else mul((-1,),value))
    return v
def minor(i,j):
    return det(tuple(range(j))+(i,)) if i>=j else (0,)
def sign(f):
    return 1 if min(f)>0 else -1 if max(f)<0 else 0
D=[minor(i,i) for i in range(7)]
assert all(sign(f) in (-1,1) for f in D)
print("Leading minors, ascending coefficients:",D)
assert D[2]==(-Q(1,1764),)
assert minor(3,2)==(-Q(2,4410),Q(1,4410))
print("Det(0,1,2) and scaled Det(0,1,3):",D[2],minor(3,2))
# Solve Lhat That = shift(Lhat) without dividing polynomials.
# X[i,j] has denominator D[j] * D[0] * ... * D[i-1].
good=0
for j in range(7):
    X=[]
    for i in range(4):
        v=reduce(mul,D[:i],minor(i+3,j))
        for k in range(i):
            v=sub(v,reduce(mul,D[k+1:i],mul(minor(i,k),X[k])))
        X.append(v)
        den=reduce(mul,D[:i],D[j])
        if not i-2<=j<=i+3:
            assert v==(0,)
            continue
        if (i,j)==(0,2):
            assert mul(v,(5,))==mul(den,(4,-2))
        else:
            assert sign(v)*sign(den)==1
            good+=1
        e=1+i//3-j//3
        assert e>=0
        def at_two(f):
            return sum(c*2**k for k,c in enumerate(f))
        val=at_two(v)/(at_two(den)*3**e)
        print(i,j,"degrees",len(v)-1,len(den)-1,"signs",sign(v),sign(den),"T(11/6)",val)
assert good==20
print("PASS: T[0,2]=(22-12*t)/5. The other 20 initial entries are positive for 3/2<t<2.")
