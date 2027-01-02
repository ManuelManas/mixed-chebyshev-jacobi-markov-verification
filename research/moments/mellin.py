"""Verificación complementaria por eliminación exacta de momentos, sin factores."""
from fractions import Fraction as Q
from math import prod
from orden_beta import fila_monica
def rising(t,n):
    return prod(t+k for k in range(n))
def check(alpha,a,b,R=18):
    alpha,a,b=([Q(x) for x in line] for line in (alpha,a,b))
    p,q=len(alpha),len(b)
    def z(i):return 1+i//p+alpha[i%p]
    def t(i):return i//q+b[i%q]
    def moment(n,i):
        # Dividir cada columna por su factor de Mellin, positivo.
        s=z(i)
        v,j=divmod(n,q)
        if q==1:return Q(rising(s+a[0],v),rising(s+b[0]+1,v))
        return prod(Q(rising(s+x,v),rising(s+y,v)) for x,y in zip(a,b))/(s+t(n))
    sz=R+q
    A=[[moment(i,j) for j in range(sz)] for i in range(sz)]
    C=[[Q(k==i) for k in range(i+1)] for i in range(sz)]
    h=[]
    for n in range(sz):
        assert A[n][n]
        for r in range(n+1,sz):
            mult=A[r][n]/A[n][n]
            for k in range(n,sz):A[r][k]-=mult*A[n][k]
            for k in range(n+1):C[r][k]-=mult*C[n][k]
        v,j=divmod(n,q)
        H=Q(prod(b[j]-b[l] for l in range(j))*prod(rising(1+b[j]-x,v) for x in a),prod(t(n)+z(k) for k in range(n)))
        assert H==sum(C[n]) and H
        h.append(H)
    for n in range(R):
        m=max(n-p,0)
        T=fila_monica(C,n,p,q)
        P=[x*h[m+j]/h[n] for j,x in enumerate(T)]
        assert sum(P)==1
        L=n+q
        for s in range(L-m+1):
            left=prod(s+x for x in a)*prod(s-x for x in alpha[:n])
            right=sum(c*prod(s-z(u) for u in range(m,j))*prod(s+t(u) for u in range(j+1,L+1)) for j,c in enumerate(P,m))
            assert left==right
    print('p',p,'q',q,'filas',R,'componentes de h',sz,'OK')
if __name__=='__main__':
    check([0,Q(1,2)],[0,Q(1,2)],[0,1])
    check([Q(1,2),0],[0,Q(3,2),Q(11,6)],[0,2,Q(5,2)])
    check([Q(3,4),Q(-1,2),Q(5,4)],[0,Q(1,2)],[1,2])
    check([Q(-1,2)],[0],[Q(-1,2)])
    check([Q(-1,4),Q(1,3)],[0],[Q(-7,8)])
    check([0,Q(2,3)],[0,Q(3,2)],[0,2])
