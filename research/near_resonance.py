"""Stress test near a singular Cauchy moment matrix. See "A sign change near a repeated node" in Section 4.5."""
from finite_band import active_rows, decide
from test_signs import recurrence
from fractions import Fraction as Q
a=(Q(0), Q(1,2))
for m in (3,15,32,48):
    for sign in (-1,1):
        t=1+sign*Q(1,2**m)
        x=(t,Q(0))
        n,eps,strict,weak=decide(a,a,x)
        T,h=recurrence(a,a,x,5)
        first,row=list(active_rows(a,a,x,4))[3]
        val=3*(1-t)*(t+Q(3,2))/(175*(t+Q(5,2))*(t+Q(7,2)))
        assert first==1 and T[3][1]==row[0]==val
        assert strict==weak==(sign<0)
        print('m',m,'side',sign,'cutoff',n,'T[3,1]',val,'%.10g'%float(val),'nonnegative',weak)
try:
    decide(a,a,(1,0))
except ValueError as exc:
    print('t=1 rejected:',exc)
else:
    raise ArithmeticError('t=1 must be excluded')
