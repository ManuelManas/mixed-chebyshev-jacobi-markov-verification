"""Revisión independiente de 4.22-4.25 a partir de momentos beta racionales."""
from fractions import Fraction as Q
from math import prod
from itertools import permutations
from collections import Counter
import random

def fac(t,k):
    return prod(t+i for i in range(k))

def sgn(t): return (t>0)-(t<0)

def rows(x,g,n):
    # Polinomios mónicos por ortogonalización beta. La columna j está dividida por su masa.
    p=len(x)
    z=[1+x[j%p]+j//p for j in range(n+1)]
    f=[[Q(1)] for t in z]
    for j,t in enumerate(z):
        for i in range(n+1):
            f[j].append(f[j][-1]*(t+i)/(t+g+1+i))
    def moment(poly,j):
        return sum(b*t for b,t in zip(poly,f[j]))
    A=[]
    den=[]
    for i in range(n+2):
        v=[Q(0)]*i+[Q(1)]
        for j in range(i):
            c=moment(v,j)/den[j]
            for k,b in enumerate(A[j]): v[k]-=c*b
        A.append(v)
        if i<=n: den.append(moment(v,i))
    for i in range(n+1):
        v=[Q(0)]+A[i]
        out=[]
        for j in range(i+1,max(-1,i-p-1),-1):
            c=v[j]
            for k,b in enumerate(A[j]): v[k]-=c*b
            out.append(c)
        assert not any(v) and out[0]==1
        yield out[1:]

def dd(v,f):
    return sum(f(t)/prod(t-y for y in v if y!=t) for t in v)

def four(N,j,x,g):
    R,k=divmod(N,4)
    t=lambda l:x[(l-1)%4]+(l-1)//4
    s=g+5*R+k-j
    A=(t(k+1)+s+1)*fac(g+N+1-j,j)*prod(fac(a+g+N+1-j,j) for a in x)
    A/=prod(t(h)+s for h in range(6+k-j,6+k))*prod(fac(t(h)+s+1,j) for h in range(k+1,k+5))
    assert A>0
    if N==3:
        F=lambda z:z*prod(z-a for a in x[:3])/fac(z+g+1,4)
        return A*dd([x[0]+1,x[1]+1],F)
    F=lambda z:(z+R)*prod(z-a+R for a in x)/fac(z+s,j+2)
    return A*dd([t(h) for h in range(k+1,k+6-j)],F)

def three(j,R,m,u,v,a,G):
    z=(m-R+u)*(m-R+v)*(R+a-1)
    if j==0:
        return z*fac(4*R+m+a+u+G-4,4)/((R+u-v)*(R+m+u)*(R+m+a+u-1)*fac(4*R+a+G-4,4))
    if j==1:
        return z*fac(4*R+m+a+v+G-3,4)/((R-u+v)*(R+m+v)*(R+m+a+v-1)*fac(4*R+a+G-3,4))
    return z*R*fac(4*R+m+a+u+G-1,4)/((R+1+u-v)*(R+1)*(R+m+u+1)*(R+m+a+u)*fac(4*R+a+G-2,4))

def check():
    stats=Counter()
    for m in (1,2,3,5,8):
        for u,v in permutations((Q(1,10),Q(1,2),Q(9,10)),2):
            for a,G in [(Q(1,5),Q(1,31)),(Q(5),Q(1)),(Q(1,13),Q(14))]:
                for pos in (1,2):
                    x=[a+m-1+u,a+m-1+v]
                    x.insert(pos,a-1)
                    stats['sistemas3']+=1
                    for n,t in enumerate(rows(x,G-1,3*(m+1)+2)):
                        R,k=divmod(n,3)
                        if not R: continue
                        if k in ((0,1) if pos==1 else (1,2)):
                            vq=three(k,R,m,u,v,a,G)
                            assert sgn(1-vq)==sgn(t[2]), (x,G,n,t[2],vq)
                            stats['signos_Q']+=1
                            stats['negativos_Q']+=t[2]<0
                        else:
                            assert t[2]>0
                            stats['otras_clases3']+=1
    for base in [(Q(2,5),-Q(4,5),Q(3,5),-Q(7,10)),(Q(1,7),Q(3,7),Q(4,7),Q(6,7)),(-Q(1,3),Q(19,5),Q(15,4),Q(1,8))]:
        for x in permutations(base):
            for g in [-Q(1,2),Q(0),Q(3,2),-1-x[3] if x[3]<0 else Q(10)]:
                stats['sistemas4']+=1
                for N,row in enumerate(rows(x,g,11)):
                    if N<3:continue
                    for j in ([2] if N==3 else [2,3]):
                        val=four(N,j,x,g)
                        assert val==row[j], (x,g,N,j,val,row[j])
                        stats['igualdades4']+=1
                        stats['singularidad_removible4']+=(N==3 and x[3]+g+1==0)
                        stats['negativos4']+=val<0
    print(dict(stats))
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Ejecutar sin -O')
    check()
