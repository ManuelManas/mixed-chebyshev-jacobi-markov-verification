"""Revisión independiente de las filas por la matriz U, con números racionales."""
from fractions import Fraction as Q
from itertools import permutations, product
from math import floor, prod
from collections import Counter
import random

def paridades(b):
    return [sum(x>y for x in b[:j]) for j,y in enumerate(b)]
def sucesion(a,N,uno=0):
    return [a[i%len(a)]+i//len(a)+uno for i in range(N)]
def local(a,b,z,x,n):
    # Primero los −β en el orden de entrada y luego los α en orden inverso, como comprobación independiente.
    r=list(-t for t in b)+list(reversed(a[:n]))
    mi=max(0,n-len(a))
    row=[Q(1)]
    for step,root in enumerate(r):
        d=len(r)-step
        new=[Q(0)]*(len(row)+1)
        for i,v in enumerate(row):
            l=i+mi
            den=z[l]+x[l+d]
            assert den>0
            new[i]+=v*(z[l]-root)/den
            new[i+1]+=v*(x[l+d]+root)/den
        row=new
    return row

def test(a,b,extra=2,debug=False):
    a=tuple(map(Q,a));b=tuple(map(Q,b))
    p,q=len(a),len(b)
    assert min(a)+min(b)>-1 and len({t%1 for t in a})==p and len({t%1 for t in b})==q
    A=floor(max(a)-min(a));B=floor(max(b)-min(b))
    # La cota por amplitudes permite comprobar filas adicionales.
    N=p+max(p*A,q*(B+1)-1)
    nrows=N+q+extra
    size=nrows+q
    z,x=sucesion(a,size+p,1),sucesion(b,size)
    # Primero U de la matriz de momentos con p columnas adicionales.
    # Eliminar sobre una columna independiente de unos calcula h.
    U=[[Q(1)/(u+v) for v in z] for u in x]
    h=[Q(1)]*size
    for i in range(size):
        row=U[i]; assert row[i]
        for j in range(i+1,size):
            f=U[j][i]/row[i]
            U[j][i]=0
            for k in range(i+1,size+p):U[j][k]-=f*row[k]
            h[j]-=f*h[i]
        assert h[i] and h[i]==prod((x[i]-x[k])/(x[i]+z[k]) for k in range(i))
    parity=all(k%2==0 for k in paridades(b))
    assert parity==all(t>0 for t in h[:q])
    tmin=pmin=None; mP=[]; mT=[]; J=0
    for n in range(nrows):
        # T U = U Lambda_p^t, se resuelve en orden creciente de columnas.
        mi=max(n-p,0); tmp=[]
        for j in range(mi,n+q+1):
            t=(U[n][j+p]-sum(r*U[k][j] for k,r in enumerate(tmp,mi)))/U[j][j]
            tmp.append(t)
        assert tmp[-1]==1 and tmp[0]!=0
        J+=len(tmp)
        P=[t*h[j]/h[n] for j,t in enumerate(tmp,mi)]
        assert sum(P)==1 and P==local(a,b,z,x,n)
        if debug and n<N: print('Fila',n,'mínimo P',min(P),'mínimo T',min(tmp),'h',h[n], 'T01' if not n else '', tmp[1] if not n else '')
        if n>=N:assert min(P)>0
        mT.append(min(tmp));mP.append(min(P))
    assert min(mP)==min(mP[:N]) or min(mP[:N])>0
    for strict in (True,False):
        good=lambda k:k>0 if strict else k>=0
        assert good(min(mT))==(parity and good(min(mP[:N])))
    if min(mT)>=0: assert all(t>0 for t in h)
    return (nrows,J,parity,min(mP)>=0,min(mT)>=0,min(mT)==0)
if __name__=='__main__':
    print('Contraejemplo de paridad global insuficiente')
    print(test([0],[Q(1,2),0,Q(1,4)],debug=True))
    rng=random.Random(479511)
    cases=set()
    # Cruces con huecos amplios y exponentes próximos a enteros.
    for p,q in product(range(1,5),repeat=2):
        for j in range(19):
            den=(7,17,101,2**32+15)[j%4]
            u=Q(-1,2)
            v=Q(-1,2)+Q(1,den) if j%3==0 else Q(1,3)
            def seq(k,low):
                data=[low]+[low+Q(i,den)+(rng.randrange(3) if j%5 else 0) for i in rng.sample(range(1,den),k-1)]
                rng.shuffle(data)
                return tuple(data)
            cases.add((seq(p,u),seq(q,v)))
    for a0,b0 in [((0,Q(2,7),Q(4,7)),(0,Q(1,2),Q(1,4))),((Q(3,4),Q(-1,2),Q(5,4)),(Q(5,4),Q(3,2),0)),((0,Q(1,3)),(0,Q(3,8),Q(1,2),Q(7,8))),((Q(-7,4),Q(-1,3)),(1,Q(3,2),Q(9,4))),((0,Q(2,3),Q(5,3)+Q(1,100)),(Q(-1,2),Q(1,2)+Q(1,100),Q(8,3)))]:
        cases.update(product(permutations(a0),permutations(b0)))
    total=Counter(); n=0; vals=0
    for a,b in sorted(cases):
        z,w,even,P,T,zero=test(a,b)
        total[(even,P,T,zero)]+=1
        n+=z;vals+=w
    print(len(cases),'sistemas',n,'filas',vals,'entradas')
    print('Cuentas (paridad, P>=0, T>=0, minT=0)',total)
