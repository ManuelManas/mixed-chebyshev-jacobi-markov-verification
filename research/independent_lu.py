"""Independent, exact tests of the finite-band Jacobi implementation.
Run python3 -B independent_lu.py /path/to/research/finite_band.py
Python 3.9+, standard library. Run with assertions enabled.
"""
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from math import prod
from pathlib import Path
import sys

def direct_lu(a, b, x, n):
    """Use M[i,j]/M[0,j], a Doolittle LU, and the shifted rows of L."""
    a, b, x = (tuple(map(Q, v)) for v in (a, b, x))
    p, q, d = len(x), len(a), n+len(a)
    z = [1+x[j%p]+j//p for j in range(d)]
    def M(i, t):
        u, h = divmod(i, q)
        return (t+b[0])/(t+u+b[h]) * prod(
            (t+v+ak)/(t+v+bk) for ak, bk in zip(a,b) for v in range(u))
    U = [[M(i, t) for t in z] for i in range(d)]
    L = [[Q(i == j) for j in range(d)] for i in range(d)]
    for j in range(d):
        assert U[j][j]
        for i in range(j+1, d):
            L[i][j] = U[i][j]/U[j][j]
            for k in range(j, d):
                U[i][k] -= L[i][j]*U[j][k]
    h, T = [], []
    for i in range(d):
        h.append(1-sum(L[i][k]*h[k] for k in range(i)))
        if i<n:
            T.append([L[i+q][j] - sum(L[i][k]*T[k][j] for k in range(i))
                      for j in range(d)])
    for i, t in enumerate(T):
        assert t[i+q] == 1 and not any(t[:max(0,i-p)] + t[i+q+1:])
        assert sum(u*v for u,v in zip(t,h)) == h[i]
    return T,h

def check(a,b,x):
    n, signs, strict, weak = fb.decide(a,b,x)
    q,p = len(a),len(x)
    N = n+q
    T,h = direct_lu(a,b,x,N)
    count = 0
    rows = list(fb.active_rows(a,b,x,N))
    assert len(rows) == N
    for i,(l,row) in enumerate(rows):
        assert l == max(0,i-p)
        assert tuple(T[i][l:i+q+1]) == row
        count += len(row)
        if i>=n:
            assert all(t*signs[i%q]*signs[j%q]>0 for j,t in enumerate(row,l))
    low = min(min(r) for _,r in rows)
    assert (strict,weak) == (low>0,low>=0)
    if weak:
        assert min(h)>0
    return n, signs, strict, weak, T, h, count

def boundary():
    b,x=(0,2,Q(5,2)), (Q(1,2),0)
    for j in (-1,0,1):
        a=(0,Q(3,2),Q(11,6)+Q(j,60))
        n,eps,s,w,T,h,c=check(a,b,x)
        assert n==4 and eps==(1,1,1)
        assert (s,w)==(j<0,j<=0) and T[0][2]==-Q(j,25)
        print('a3', a[2], 'T[0,2]', T[0][2], 'strict',s,'weak',w,'entries',c)
        if j==0:
            assert T[0][:4]==[Q(3,7),Q(23,24),0,1]
            minima=[min(t[max(0,i-2):i+4]) for i,t in enumerate(T[:4])]
            assert minima == [0,Q(8,147),Q(1,392),Q(85,217728)]
            assert h[:4]==[1,Q(4,7),Q(5,56),Q(1,42)]
            first=[t*v/h[0] for t,v in zip(T[0][:4],h[:4])]
            assert first == [Q(3,7),Q(23,42),0,Q(1,42)]
            for label,data in (('T[0]',T[0][:4]),('minima',minima),
                               ('h',h[:4]),('P[0]',first)):
                print(label,*data)
        yield c

def extra():
    for q,p in [(2,8),(3,7),(8,1),(7,3),(4,4)]:
        a = tuple(Q(2*i-1,2*q) for i in range(q))
        b = a[1:]+(a[-1]+Q(1,q),)
        x = tuple(Q(p-i-1,p) for i in range(p))
        for delta in (0,1):
            xx = (x[0]+delta,) + x[1:]
            n,eps,s,w,T,h,c=check(a,b,xx)
            print('p',p,'q',q,'n',n,'eps',eps,'strict',s,'weak',w,'entries',c)
            yield c
    for a,b,x in [((0,'7/5','8/5'),(0,2,3),('1/2',0)),
                  ((0,'7/5'),(0,2),('1/2',0)),
                  ((0,'21/10','67/20'),('1/5','12/5',4),('1/4',0,'3/4'))]:
        n,eps,s,w,T,h,c=check(a,b,x)
        print('p',len(x),'q',len(a),'n',n,'eps',eps,'strict',s,'weak',w,'entries',c)
        yield c

if __name__=='__main__':
    spec=spec_from_file_location('fb',Path(sys.argv[1]))
    fb=module_from_spec(spec)
    spec.loader.exec_module(fb)
    bad = [((0,'21/10','17/5'),('1/5','12/5',4),('1/4',0,'3/4')),
           ((0,1),(0,1),('1/3',0)), ((0,'1/2'),(0,1),(1,0)),
           ((0,'1/2'),(0,1),(-1,)), ((0,2),(0,1),(0,))]
    for args in bad:
        try:
            fb.decide(*args)
        except ValueError as exc:
            print('Excluded:',exc)
        else:
            raise AssertionError('Invalid input accepted')
    counts=list(boundary())+list(extra())
    print('OK',len(counts),'cases,',sum(counts),'active entries')
