from math import comb
import json

# Sparse exact integer polynomials in M,K,a,G,u,v.
class P:
    def __init__(self,x): self.c=x if isinstance(x,dict) else ({(0,)*6:x} if x else {})
    def __add__(self,y):
        y=y if isinstance(y,P) else P(y); c=self.c.copy()
        for e,v in y.c.items():
            c[e]=c.get(e,0)+v
            if not c[e]: del c[e]
        return P(c)
    __radd__=__add__
    def __neg__(self): return P({e:-v for e,v in self.c.items()})
    def __sub__(self,y): return self+-asP(y)
    def __rsub__(self,y): return asP(y)+-self
    def __mul__(self,y):
        y=asP(y); c={}
        for e,v in self.c.items():
            for f,w in y.c.items():
                g=tuple(e[i]+f[i] for i in range(6)); c[g]=c.get(g,0)+v*w
        return P({e:v for e,v in c.items() if v})
    __rmul__=__mul__
def asP(x): return x if isinstance(x,P) else P(x)
M,K,a,G,u,v=[P({tuple(int(i==j) for i in range(6)):1}) for j in range(6)]
def rf(x,n):
    out=P(1)
    for i in range(n): out=out*(x+i)
    return out
def transform(H,d,e):
    out={}
    for ix,c in H.c.items():
        i,j=ix[-2:]; assert i<=d and j<=e
        for r in range(i,d+1):
            for s in range(j,e+1):
                key=ix[:4]+(r,s); out[key]=out.get(key,0)+c*comb(d-i,r-i)*comb(e-j,s-j)
    return {ix:c for ix,c in out.items() if c}
def H(j,R,m):
    if j==0:
        N=(m-R+u)*(m-R+v)*(R+a-1)*rf(4*R+m+a+u+G-4,4)
        D=(R+u-v)*(R+m+u)*(R+m+a+u-1)*rf(4*R+a+G-4,4)
    elif j==1:
        N=(m-R+u)*(m-R+v)*(R+a-1)*rf(4*R+m+a+v+G-3,4)
        D=(R-u+v)*(R+m+v)*(R+m+a+v-1)*rf(4*R+a+G-3,4)
    else:
        N=(m-R+u)*(m-R+v)*R*(R+a-1)*rf(4*R+m+a+u+G-1,4)
        D=(R+1+u-v)*(R+1)*(R+m+u+1)*(R+m+a+u)*rf(4*R+a+G-2,4)
    return D-N
cases=[(0,M+1+K,2*M,5,1,3122,1,13815),(0,M+2+K,2*M+3,5,1,3300,2,7579278),(0,2+K,P(1),5,1,900,3,4538142),(1,M+1+K,2*M,1,5,3140,1,42831),(1,M+1+K,2*M+1,1,5,3280,1,124695),(2,M+1+K,2*M+2,5,1,4680,2,3438855),(2,M+1+K,2*M+1,5,1,4680,2,2571255)]
out=[]
for j,R,m,d,e,count,least,val in cases:
    coeff=transform(H(j,R,m),d,e)
    actual=(len(coeff),min(coeff.values()),sum(c for ix,c in coeff.items() if ix[0]==ix[1]==0))
    assert actual==(count,least,val),(j,actual,(count,least,val))
    out.append({'H':j,'number_of_coefficients':actual[0],'minimum':actual[1],'E':actual[2],'exact_match':True})
print(json.dumps(out,indent=2))
