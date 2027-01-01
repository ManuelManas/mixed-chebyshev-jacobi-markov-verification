"""Certificado de positividad para dos familias infinitas de banda (3,2).
Cada cálculo usa números racionales y una tabla de diferencias de Newton.
"""
from fractions import Fraction as Q
from math import comb
from collections import Counter
import json
from pathlib import Path
from local_rows import _family as reto

def raw(n,H,x):
    # Recursión SIN dividir. Para cada estado se incluyen los denominadores
    # de los demás sitios de la misma etapa. Se obtiene la fila ya despejada.
    a,b,alpha=reto(H,x)
    start=max(0,n-3)
    roots=alpha[:min(n,3)]+tuple(-u for u in a[::-1])
    v=[Q(1)]
    for i,c in enumerate(roots):
        d=len(roots)-i
        parts=[]
        for j in range(start,start+i+1):
            t=1+alpha[j%3]+j//3
            y=b[(j+d)%2]+(j+d)//2
            assert t+y>0
            parts.append((t-c,y+c))
        new=[Q(0)]*(len(v)+1)
        for k,(s,t) in enumerate(parts):
            y=v[k]
            for l,(a1,b1) in enumerate(parts):
                if l!=k: y*=a1+b1
            new[k]+=y*s
            new[k+1]+=y*t
        v=new
    return v

def diff(seq):
    v=list(seq)
    out=[]
    while v:
        out.append(v[0])
        v=[b-a for a,b in zip(v,v[1:])]
    return out

def main():
    if not __debug__: raise RuntimeError('No ejecutar con -O')
    stats=Counter()
    record=[]
    for x in (Q(0),-Q(1,2)):
        def certify(title,D,g,two,omit_low):
            rows=[[raw(*g(h,t),x) for t in (range(D+1) if two else [0])] for h in range(D+1)]
            for j in range(int(omit_low),len(rows[0][0])):
                values=[[v[j] for v in b] for b in rows]
                coeff=list(map(diff,zip(*[diff(row) for row in values])))
                assert coeff[0][0]>0
                assert all(c==0 for k,row in enumerate(coeff) for i,c in enumerate(row) if i+k>D)
                bad=[(k,i,c) for k,row in enumerate(coeff) for i,c in enumerate(row) if c<0]
                assert not bad,(x,title,j,bad[:3])
                nz=[c for row in coeff for c in row if c]
                record.append(dict(x=str(x),region=title,j=j,nnz=len(nz),smallest=str(min(nz)),constant=str(coeff[0][0])))
                stats['polinomios']+=1
                stats['coeficientes positivos']+=len(nz)
                stats['univariados' if not two else 'bivariados']+=1
        for n in range(3):
            certify('inicial %d'%n,(n+2)*(n+3)//2,lambda h,t:(n,1+h),False,False)
        for r in range(3,9):
            # N=r+6t, H=1+2t+h, o bien N=r+6(t+1), H=2(t+1).
            certify('r=%d, H>=2t+1'%r,15,lambda h,t:(r+6*t,1+2*t+h),True,True)
            if r<=5 and x<0:
                certify('r=%d, H=2t'%r,15,lambda h,t:(r+6*(1+h),2*(1+h)),False,True)
    Path('familia.json').write_text(json.dumps(record,indent=2,ensure_ascii=False)+'\n')
    print(dict(stats))
    print("Las filas de la cola se cubren por el teorema 6.1. La subdiagonal extrema se comprueba por el teorema 4.27.")
if __name__=='__main__': main()
