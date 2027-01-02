"""Independent exact check of the tail signs and the endpoint formula, Python 3.9+, no extra libraries.
Use fraction-free elimination on two moment blocks and solve T U = W.
No Newton factors or file from the manuscript's test suite is needed."""
from fractions import Fraction as Q
from math import floor, lcm, prod
from collections import Counter
import random

def moments(a,b,x,size):
    q,p=len(a),len(x)
    col=[]
    for j in range(size):
        z=1+x[j%p]
        w=Q(1)
        vals=[]
        for t in range(j//p+(size-1)//q+1):
            if t>=j//p:
                vals.extend(w/(z+t+bj) for bj in b)
            w*=prod((z+t+ai)/(z+t+bi) for ai,bi in zip(a,b))
        col.append(vals[:size])
    return list(map(list,zip(*col)))

def recurrence(a,b,x,n):
    q,p=len(a),len(x)
    d=n+q
    a1=moments(a,b,x,d)
    ds=[lcm(*(y.denominator for y in col)) for col in zip(*a1)]
    A=[[int(u*v) for u,v in zip(row,ds)] for row in a1]
    # Fraction-free elimination on [M | shift(M) | vector of ones].
    # The shifted rows after the first n are unnecessary and are padded.
    A=[row+(A[i+q] if i<n else [0]*d)+[1] for i,row in enumerate(A)]
    piv=[1]
    h=[]
    for i,r in enumerate(A):
        assert r[i]
        h.append(Q(r[-1],piv[-1]))
        for k in range(i+1,d):
            u,v=A[k][i],r[i]
            for j in range(i+1,len(r)):
                A[k][j],rem=divmod(v*A[k][j]-u*r[j],piv[-1])
                assert rem==0
        piv.append(r[i])
    T=[]
    for i in range(n):
        t=[]
        for j in range(d):
            v=Q(A[i][d+j],piv[i])
            v-=sum(t[k]*Q(A[k][j],piv[k]) for k in range(max(0,i-p),j))
            t.append(v*Q(piv[j],piv[j+1]))
        assert all(z==0 for z in t[:max(0,i-p)]+t[i+q+1:]) and t[i+q]==1
        if i>=p:
            # R(1+alpha_i) is the same in columns i and i-p.
            scale=Q(ds[i-p],ds[i])
            assert t[i-p]==scale*Q(piv[i+1]*piv[i-p],piv[i]*piv[i-p+1])
        assert sum(u*v for u,v in zip(t,h))==h[i]
        T.append(t)
    return T,h

def test(data,c):
    a,b,x=(tuple(map(Q,line)) for line in data)
    q,p=len(a),len(x)
    assert q>=2 and len(b)==q and len({u%1 for u in x})==p
    assert a[0]>-1 and min(x)+a[0]>-1
    assert tuple(sorted(set(a)))==a and tuple(sorted(set(b)))==b
    assert all(u<=v for u,v in zip(a,b))
    assert all((u-v).denominator>1 for v in b for u in a if u>v)
    K=max(0,floor(a[-1]-b[0]))
    M=floor(max(x)-min(x))
    start=max(p*(M+1),p+q*K-1)
    layers=[[sum(u>v+t for u in a) for t in range(1,K+1)] for v in b]
    eps=[(-1)**sum(line) for line in layers]
    assert eps==[(-1)**sum(max(0,floor(u-v)) for u in a) for v in b]
    T,h=recurrence(a,b,x,start+q+1)
    for i,u in enumerate(h):
        assert u*(-1)**sum(layers[i%q][:i//q])>0
    for i in range(start,len(T)):
        for j in range(i-p,i+q+1):
            assert eps[i%q]*eps[j%q]*T[i][j]>0,(data,i,j)
            c['tail entries']+=1
    c['systems']+=1
    c['rows']+=len(T)-start
    c['with cancellation']+=bool(set(a)&set(b))
    c['closing gap negative']+=(1+b[0]<b[-1])
    c['K=0']+=(K==0)
    c['nonconstant signs']+=(min(eps)<0)
    c['with unsorted alpha']+=(tuple(sorted(x))!=x)
    c['last row before cutoff violates the tail sign rule']+=any(T[start-1][j]*eps[(start-1)%q]*eps[j%q]<=0 for j in range(max(0,start-1-p),start+q))
    if min(eps)>0:
        assert all(min(row)>=0 for row in T[start:])
    if all(min(row)>=0 for row in T[:start]) and min(eps)>0:
        assert min(h)>0
    return start,T,h

def run():
    c=Counter()
    n,T,h=test(((0,'1/2'),(0,'1/2'),('3/2',0)),c)
    assert n==4 and T[3][1]==Q(-9,7000)
    print('alpha: N* =',n,' T[3,1] =',T[3][1], ' first three minima:',*[min(row[:i+3]) for i,row in enumerate(T[:3])])
    n,T,h=test(((0,'4/3','5/3'),(0,'4/3','5/3'),(0,)),c)
    assert n==3 and min(h)>0 and T[0][2]==Q(-154,135)
    print('all layer counts even, h positive: N* =',n,' T[0,2] =',T[0][2])
    n,T,h=test(((0,'5/2'),('1/5',3),(0,)),c)
    assert n==4 and T[3][2]==Q(-363,5915) and h[2]==Q(-39,176)
    print('Signed endpoint: N* =',n,' T[3,2] =',T[3][2],' h[2] =',h[2])
    n,T,h=test(((0,'31/20','8/5'),('1/2',2,3),('-1/6','1/6')),c)
    print('Positive band outside BTP: N* =',n,' minima:',*[min(row[max(i-2,0):i+4]) for i,row in enumerate(T[:n])])
    for p in (1,2,3,4):
        for d in (1,2,3):
            n,T,h=test(((0,2*d+Q(1,2)),(Q(1,5),2*d+1),tuple(Q(i,p) for i in range(p))),c)
            assert n==p+4*d-1 and T[n-1][n-1-p]<0
    for sg in (-1,1):
        for k in (1,2,3):
            for m in (4,16,48):
                eps=Q(sg,2**m)
                test(((0,k+eps),(0,k+1),(0,Q(2,7))),c)
                test(((0,Q(1,2)),(0,1),(k+eps,0)),c)
    rng=random.Random(7419)
    for _ in range(360):
        p=rng.randint(1,5)
        q=rng.randint(2,6)
        while True:
            a=sorted(rng.sample(range(-4,39),q))
            b=sorted(u+rng.choice([0,0,1,2,4,9,16,23]) for u in a)
            if len(set(b))<q or any((u-v)%13==0 for u in a for v in b if u>v): continue
            x=rng.sample(range(-2,35),p)
            if len(set(t%17 for t in x))==p: break
        test(([Q(u,13) for u in a],[Q(v,13) for v in b],[Q(t,17) for t in x]),c)
    for key in sorted(c): print(key,c[key])
if __name__=='__main__': run()
