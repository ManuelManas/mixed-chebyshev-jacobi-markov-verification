"""Test the growth of the recurrence coefficients via a ratio of two adjacent moment minors, without L_k or V_s.
Python >=3.9. Small orders exact, large orders 55-digit decimal. The predicted
constant uses the standard library Gamma function on fixed, moderate arguments.
"""
from fractions import Fraction as Q
from decimal import Decimal as D, localcontext
from math import gamma, prod
from test_signs import recurrence

def kappa(b,a,j):
    return prod(((b[j]-b[h])/(b[j]-a[h]) for h in range(j)),start=Q(1))

def calc(a,b,x,n,exact):
    q,p=len(b),len(x)
    def conv(z):
        return z if exact else D(z.numerator)/z.denominator
    ratio=conv(kappa(b,a,(n+1)%q)/kappa(b,a,n%q))
    a,b,x=([conv(z) for z in row] for row in (a,b,x))
    def B(i):
        return b[i%q]+i//q
    def A(i):
        return a[(i-1)%q]+(i-1)//q
    def z(i):
        return 1+x[i%p]+i//p
    def Z(i):
        y,u=B(i),B(i+1)
        if u==y:
            return (y-A(i+1))*(sum(1/(y-A(h)) for h in range(1,i+2))
                                -sum(1/(y+z(k)) for k in range(i+1)))
        f=(u-A(i+1))*prod((u-A(h))/(y-A(h)) for h in range(1,i+1))
        f*=prod((y+z(k))/(u+z(k)) for k in range(i+1))
        return (f-(y-A(i+1)))/(u-y)
    return ratio*(Z(n+q)-Z(n))

def constant(a,b,x,j):
    p,q=len(x),len(a)
    k=(j+1)%q
    t=b[k]-b[j]+int(k==0)
    def c(l):
        return prod(float(b[l]-a[h]) for h in range(l))/prod(gamma(1+float(b[l]-u)) for u in a)
    f=q**(-float(q*t))*c(k)/c(j)
    return q*q*float(kappa(b,a,k)/kappa(b,a,j))*f*(p/(p+q))**float(p*t),float(q*t-1)

def run():
    tests=[('0 1/2','1/4 5/4','0'),
           ('0 1/2 8/5','1/2 2 3','1/3 0'),
           ('0 4/3 5/3','0 4/3 5/3','0'),
           ('0 1/3 2/3','0 1/3 2/3','3/2 0 1/4'),
           ('0 1/4 1/2 3/4','1/3 5/7 7/5 11/7','0 1/7'),
           ('-1/4 0 2/7','1/2 5/6 7/6','2/7 0 3/2 4/7')]
    totals=0
    errors=[[] for i in range(3)]
    for case in tests:
        a,b,x=[tuple(map(Q,line.split())) for line in case]
        q=len(a)
        T,h=recurrence(a,b,x,4*q+2)
        for n in range(4*q):
            assert T[n+1][n+q]==calc(a,b,x,n,True)
            totals+=1
        for j in range(q):
            g,e=constant(a,b,x,j)
            vals=[]
            for idx,v in enumerate((50,500,5000)):
                n=q*v+j
                t=float(calc(a,b,x,n,False))
                err=abs(t/(g*(n**e))-1)
                vals.append(err)
                errors[idx].append(err)
            print('case',case,'j',j+1,'exponent %.6g gamma %.8g'% (e,g),'relative errors',*('%.6g'%v for v in vals))
    assert totals == 72 and len(errors[0]) == 18
    assert max(errors[2]) < 0.003 < max(errors[1]) < max(errors[0])
    print('exact identities',totals,'residues',len(errors[0]))
    print('max relative errors for 50, 500, 5000 cycles',*('%.6g'%max(E) for E in errors))

if __name__=='__main__':
    with localcontext() as ctx:
        ctx.prec=55
        run()
