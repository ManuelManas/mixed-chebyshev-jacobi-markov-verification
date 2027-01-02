"""Verifica los dos ejemplos de la auditoría. Requiere prueba_dual.py."""
from prueba_dual import Q,paridades,sucesion,local,test
a=(Q(0),);b=(Q(1,2),Q(0),Q(1,4))
assert paridades(b)==[0,1,1]
print('Ejemplo 1')
assert test(a,b,debug=True)[2:]==(False,True,False,False)
print('Ejemplo 2')
b=(Q(1,2),Q(2,3),Q(0))
for t in (Q(19,10), Q(25,13), Q(39,20)):
    a=(Q(3,2),Q(0),t)
    stats=test(a,b)
    assert stats[2:]==(True,t<=Q(25,13),t<=Q(25,13),t==Q(25,13))
    z=sucesion(a,20,1); x=sucesion(b,20)
    P=[local(a,b,z,x,n) for n in range(6)]
    assert P[3][1]==(25-13*t)/280
    assert min(y for n,r in enumerate(P) for l,y in enumerate(r) if (n,l)!=(3,1))>0
    print('t =',t,'| P31 =',P[3][1], '| mínimos restantes =',*[min(y for l,y in enumerate(r) if (n,l)!=(3,1)) for n,r in enumerate(P)])
