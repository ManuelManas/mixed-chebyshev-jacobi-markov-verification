from fractions import Fraction as F
from math import gcd
from pathlib import Path
import json
# Independently extract the 1/t coefficient on each n=L*t+r residue class.
params=[(['0','1/2'],['0','3/2','7/4'],['1','5/2','11/4']),(['0','1/7','2/5','3/4'],['0','1/5','2/5','7/10','4/5'],['1','6/5','7/5','8/5','9/5']),(['0','1/50','1/5','2/3'],['0','1/30','2/5','4/5'],['1','3/2','2','5/2']),(['0','1/4','3/4'],['0','1/4','1/2','3/4'],['0','1/4','1/2','3/4']),(['-1/4','0','2/3'],['0','3/4'],['1','5/4'])]
results=[]
for A,aa,bb in params:
 A,aa,bb=[list(map(F,x)) for x in [A,aa,bb]];p,q=len(A),len(aa);L=p*q//gcd(p,q)
 def al(i):return A[(i-1)%p]+(i-1)//p
 def AL(i):return F(L,p),al(i)
 def X(n):return F(L,q),bb[n%q]+n//q+1
 def Z(n):return F(L,p),al(n+1)+1
 def B(i):
  d,r=divmod(i-1,q);return F(L,q),d+(bb[r+1] if r<q-1 else bb[0]+1)
 def add(x,y):return x[0]+y[0],x[1]+y[1]
 def sh(x,c):return x[0],x[1]+c
 def expcoef(nums,dens):return sum(y/x for x,y in nums)-sum(y/x for x,y in dens)
 out={}
 for lower,r in [(True,p),(False,q)]:
  vals=[]
  for s in range(1,r):
   gamma=F(0)
   for n in range(1,L+1):
    if lower:
     nums=[add(AL(s+n+1),X(n)),sh(X(n-1),al(s+1)),sh(AL(s+n),-al(s))]
     dens=[add(AL(s+n),X(n-1)),sh(X(n),al(s)),sh(AL(s+n+1),-al(s+1))]
    else:
     nums=[sh(Z(n-1),aa[s]),add(Z(n),B(s+n)),sh(B(s+n-1),-aa[s-1])]
     dens=[sh(Z(n),aa[s-1]),add(Z(n-1),B(s+n-1)),sh(B(s+n),-aa[s])]
    gamma+=expcoef(nums,dens)
   expected=(p+q)*((A[s]-A[s-1]) if lower else (aa[s]-aa[s-1]))-1
   assert gamma==expected
   assert gamma>-1
   vals.append(str(gamma))
  out['lower' if lower else 'upper']=vals
 results.append(out)
Path(__file__).with_name('asymptotic_exponents.json').write_text(json.dumps(results,indent=2)+'\n')
print(json.dumps(results,indent=2))
