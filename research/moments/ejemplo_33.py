"""Las 36 permutaciones de un único ejemplo y las comprobaciones exactas del dictamen."""
from fractions import Fraction as Q
from itertools import permutations
from collections import Counter
import csv
from orden_beta import comprobar
a=(Q(3,4),Q(-1,2),Q(5,4))
b=(Q(5,4),Q(3,2),Q(0))
def s(row):
    return ' '.join(map(str,row))
def fallo(X):
    return next((f'({i},{max(0,i-3)+k}) = {r}' for i,row in enumerate(X[:8]) for k,r in enumerate(row) if r<0),'')
def swap(t):
    return (t[1],t[0],t[2])
tot=Counter()
with open('permutaciones_33.csv','w',encoding='utf-8',newline='') as f:
    tab=csv.writer(f)
    tab.writerow(['alpha','beta','I','h inicial','mínimo P (0 a 7)','mínimo T (0 a 7)','primer P negativo','primer T negativo','mínimos de P por fila (0 a 7)'])
    for al in permutations(a):
        for be in permutations(b):
            N,h,T,P,decision=comprobar(al,be)
            assert N==8 and min(map(min,P[:N]))!=0 and min(map(min,T[:N]))!=0
            assert not any(x==0 for R in T[:N] for x in R)
            inv=[sum(x>be[j] for x in be[:j]) for j in range(3)]
            tot[decision[1:]]+=1
            r=[s(al),s(be),s(inv),s(h[:3]),min(map(min,P[:N])),min(map(min,T[:N])),fallo(P),fallo(T),s(map(min,P[:N]))]
            tab.writerow(r)
            if (al,be) in ((a,b),(swap(a),b),(a,swap(b))):
                print(*r,sep=' | ')
            if (al,be)==(a,b):
                assert min(map(min,P[:N]))==Q(99,152950) and h[:3]==[1,Q(1,13),Q(15,7)] and decision==(True,True,True)
            if (al,be)==(swap(a),b):
                assert T[2][0]==Q(-5,66) and P[2][0]==Q(-7,198)
            if (al,be)==(a,swap(b)):
                assert T[0][1]==Q(-28,17) and h[1]==Q(-1,12) and min(map(min,P[:N]))==Q(99,152950)
print('Número de órdenes según (P positiva, T positiva)',dict(tot))
