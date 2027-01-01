"""Reconstruct the endpoint vector by LU for all exact parameter triples in the sample.
Use rational arithmetic and compare directly with the verified factors.
"""
import finite_band as fb
from finite_band import _cases
from independent_lu import direct_lu
if not __debug__:
    raise RuntimeError("Enable assertions.")


def rows_and_h(a,b,x,n):
    h=[]
    factors=fb._factors(a,b,x,n,endpoint=h)
    rows=list(fb._band_rows(n,*factors))
    assert len(h)==n+len(b) and all(h)
    assert rows==list(fb.active_rows(a,b,x,n))
    return rows,h


seen=set()
positive=weakonly=values=nrows=usable=entries=possible=0
for point in _cases():
    a,b,x=fb._parameters(*point)
    assert (a,b,x) not in seen
    seen.add((a,b,x))
    start,eps,s,w=fb.decide(a,b,x)
    n=start+3*len(b)
    rows,h=rows_and_h(a,b,x,n)
    T,hh=direct_lu(a,b,x,n)
    assert hh==h
    values+=len(h)
    positive+=s
    weakonly+=w and not s
    if w:
        assert min(h)>0
        transition=list(fb.transition_rows(a,b,x,n))
        assert len(transition)==n
        for m in {0,1,start-1,start,start+1}:
            assert list(fb.transition_rows(a,b,x,m))==transition[:m]
    nonnegative=True
    for i,(l,row) in enumerate(rows):
        assert tuple(T[i][l:l+len(row)])==row
        P=[v*hh[l+j]/hh[i] for j,v in enumerate(row)]
        assert sum(P)==1
        if w:
            assert min(P)>=0
            assert transition[i]==(l,tuple(P))
            usable+=1
            possible+=len(P)
        nonnegative &= min(P)>=0
        nrows+=1
        entries+=len(row)
    assert w==nonnegative
assert (len(seen),positive,weakonly)==(94,9,1)
assert (values,nrows,entries,usable,possible)==(1625,1374,8082,98,510)
print("distinct",len(seen),"strict",positive,"weak only",weakonly)
print("endpoint values",values,"rows summing to one",nrows,"T values",entries)
print("Markov rows",usable,"active probabilities",possible)
print("PASS: h[i]=d[i]*(zeta[i]+B[i])*Y[i] equals the independent L^{-1}1.")
