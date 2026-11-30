"""Regenerate the nine multivariate integer certificates from the displayed factors.

Independent implementation. Sparse monomials are encoded with six five-bit
slots (each degree is at most 8). Homogenization is performed by Horner,
one variable at a time, not with the coefficient counting routine in v09.
"""
from collections import defaultdict
from math import prod

class Polynomial(dict):
    def __init__(self, value=0):
        super().__init__(value if isinstance(value,dict) else {0:value} if value else {})
    def __add__(self, value):
        other=Polynomial(value)
        coeff=defaultdict(int,self)
        for term,x in other.items():
            coeff[term]+=x
        return Polynomial({e:v for e,v in coeff.items() if v})
    __radd__=__add__
    def __neg__(self):
        return Polynomial({e:-v for e,v in self.items()})
    def __sub__(self,value):
        return self+-Polynomial(value)
    def __rsub__(self,value):
        return Polynomial(value)+-self
    def __mul__(self,value):
        other=Polynomial(value)
        coeff=defaultdict(int)
        for i,x in self.items():
            for j,y in other.items():
                coeff[i+j]+=x*y
        return Polynomial({e:v for e,v in coeff.items() if v})
    __rmul__=__mul__


def rising(x,n):
    return prod((x+i for i in range(n)),start=Polynomial(1))


def homogenize(poly,axis,degree):
    step=1<<(5*axis)
    symbol=Polynomial({step:1})
    pieces=[Polynomial() for _ in range(degree+1)]
    for exponent,c in poly.items():
        k=(exponent//step)%32
        assert k<=degree
        pieces[k][exponent-k*step]=c
    # A_d t^d + A_(d-1) t^(d-1)(1+t) + ... + A_0 (1+t)^d.
    result=pieces[-1]
    power=Polynomial(1)
    for k in range(degree-1,-1,-1):
        power=power*(1+symbol)
        result=result*symbol+pieces[k]*power
    return result


M,K,a,G,u,v=[Polynomial({1<<(5*i):1}) for i in range(6)]


def differences(tag,R,m):
    c=(m-R+u)*(m-R+v)*(R+a-1)
    if tag==0:
        return (R+u-v)*(R+m+u)*(R+m+a+u-1)*rising(4*R+a+G-4,4)-c*rising(4*R+m+a+u+G-4,4)
    if tag==1:
        return (R-u+v)*(R+m+v)*(R+m+a+v-1)*rising(4*R+a+G-3,4)-c*rising(4*R+m+a+v+G-3,4)
    return (R+1+u-v)*(R+1)*(R+m+u+1)*(R+m+a+u)*rising(4*R+a+G-2,4)-c*R*rising(4*R+m+a+u+G-1,4)


def product_at(z,constants):
    return prod((z+c for c in constants),start=Polynomial(1))


def divided_product(x,y,constants):
    # (prod(x+c)-prod(y+c))/(x-y) as an exact polynomial.
    return sum((product_at(x,constants[:i])*product_at(y,constants[i+1:]) for i in range(len(constants))),Polynomial(0))


def automatic(minimal):
    R,m=K+1,M+1
    if minimal==2:
        alphas=(a+m+u-1,a-1,a+m+v-1)
        x,y=alphas[2],alphas[0]+1
        k=2
    else:
        alphas=(a+m+u-1,a+m+v-1,a-1)
        x,y=alphas[:2]
        k=0
    num=[R]+[R-t for t in alphas]
    den=[G+4*R+k-3+i for i in range(4)]
    divided=divided_product(x,y,num)*product_at(y,den)-divided_product(x,y,den)*product_at(y,num)
    return (y-x)*divided if minimal==2 else divided


def check(label,poly,d,e,expected):
    trans=homogenize(homogenize(poly,4,d),5,e)
    actual=len(trans),min(trans.values()),sum(c for power,c in trans.items() if not(power%1024))
    assert actual==expected,(label,actual,expected)
    print(label,*actual)


if __name__=="__main__":
    cases=[
        (0,M+1+K,2*M,5,1,(3122,1,13815)),
        (0,M+2+K,2*M+3,5,1,(3300,2,7579278)),
        (0,2+K,1,5,1,(900,3,4538142)),
        (1,M+1+K,2*M,1,5,(3140,1,42831)),
        (1,M+1+K,2*M+1,1,5,(3280,1,124695)),
        (2,M+1+K,2*M+2,5,1,(4680,2,3438855)),
        (2,M+1+K,2*M+1,5,1,(4680,2,2571255)),
    ]
    for j,(tag,R,m,d,e,expected) in enumerate(cases,1):
        check(str(j),differences(tag,R,m),d,e,expected)
    check('II',automatic(2),5,5,(9625,2,89160240))
    check('III',automatic(3),4,4,(6875,2,1762520))
