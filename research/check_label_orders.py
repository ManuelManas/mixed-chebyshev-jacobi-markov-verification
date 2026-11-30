"""Independent exact checks of labelled-alpha inverse minors; stdlib only."""
from fractions import Fraction as F
from itertools import permutations
from math import prod, log, lgamma, exp
from pathlib import Path
import json

source=Path(__file__).with_name('check_exact_region.py')
if not source.exists():
 source=Path(__file__).resolve().parents[1]/'jacobi_global_regions_2026-10-07/check_exact_region.py'
ns={};exec(source.read_text().split('results={}')[0],ns)
det,lu,moment,recurrence,constants=[ns[x] for x in ['det','lu','moment','recurrence','constants']]

def inverse_lower(L):
 n=len(L);Q=[[F(i==j) for j in range(n)] for i in range(n)]
 for i in range(n):
  for j in range(i):Q[i][j]=-sum(L[i][h]*Q[h][j] for h in range(j,i))
 return Q

def data(alpha,a,b):
 p,q=len(alpha),len(a);AB,z,_,_=constants(alpha,a,b)
 d=lambda n:prod(((b[n%q]-b[h])/(b[n%q]-a[h]) for h in range(n%q)),start=F(1))
 def c(n,shift=0):
  if n==0:return F(1)
  return prod((AB(n)[1]-AB(h)[0] for h in range(1,n+1)),start=F(1))/prod((z(j)+shift+AB(n)[1] for j in range(n)),start=F(1))
 def f(n,i):
  y=z(i)
  return d(n)*c(n,1)/(y+b[0])*prod((z(j)+1-y for j in range(n)),start=F(1))/prod((y+AB(h)[1] for h in range(1,n+1)),start=F(1))
 def upper(n,i):
  y=z(i)
  return d(n)*c(n)/(y+b[0])*prod((y-z(j) for j in range(n)),start=F(1))/prod((y+AB(h)[1] for h in range(1,n+1)),start=F(1))
 def end(k):return d(k)/d(k-1)*(z(k)-z(k-1))/(z(k)+AB(k)[1])*c(k)/c(k-1)
 # Exact determinant ratio after cancellation of all common row factors.
 def rho(n,k):
  x,y=z(k-1),z(k)
  return (x+b[0])/(y+b[0])*prod(((z(j)+1-y)/(z(j)+1-x) for j in range(n)),start=F(1))*prod(((x+AB(h)[1])/(y+AB(h)[1]) for h in range(1,n+k)),start=F(1))*prod(((y-z(j))/(x-z(j)) for j in range(k-1)),start=F(1))
 return z,d,c,f,upper,end,rho

checks=0;results=[]
for p,q in [(2,1),(2,3),(3,2),(4,2)]:
 a=[F(h,3*q) for h in range(q)];b=[F(1)+F(h,2*q) for h in range(q)]
 for alph in permutations([F(i,p+1) for i in range(p)]):
  alpha=list(alph);z,d,c,f,up,end,rho=data(alpha,a,b)
  N=11;T=recurrence(alpha,a,b,N);G,H=lu([r[:N] for r in T]);Q=inverse_lower(G)
  Q=[[(-1)**(i+j)*Q[i][j] for j in range(N)] for i in range(N)]
  _,UM=lu(moment(alpha,a,b,N))
  for i in range(p):
   for j in range(i,p):assert UM[i][j]==up(i,j)
  for k in range(1,p):
   assert end(k)==UM[k][k]/UM[k-1][k]
   for n in [1,3,7]:
    E=list(range(k));K=list(range(k-1))+[k]
    rr=det([[f(i,j) for j in K] for i in range(n,n+k)])/det([[f(i,j) for j in E] for i in range(n,n+k)])
    assert rr==rho(n,k)
    actual=det([[Q[i][j] for j in E] for i in range(n,n+k)])/det([[Q[i][j] for j in K] for i in range(n,n+k)])
    expected=UM[k][k]/(UM[k-1][k]-UM[k-1][k-1]*rr)
    assert actual==expected>0
    checks+=1
  results.append({'p':p,'q':q,'alpha':list(map(str,alpha)),
    'proved_limits':[str(end(k)) if alpha[k]>alpha[k-1] else '0' for k in range(1,p)],
    'full_PBF':all(alpha[i]<alpha[i+1] for i in range(p-1))})

# Cross-check nonuniform alpha gaps and exact Gamma cancellations.
for alpha,a,b in [([F(2,3),F(1,7),F(1,3)],[F(0),F(1,2)],[F(0),F(1,2)]),
                  ([F(1,3),F(0),F(3,4)],[F(0),F(1,2),F(4,3)],[F(1,2),F(1),F(3,2)])]:
 z,d,c,f,up,end,rho=data(alpha,a,b);p=len(alpha)
 N=13;T=recurrence(alpha,a,b,N);G,H=lu([r[:N] for r in T]);Q=inverse_lower(G)
 Q=[[(-1)**(i+j)*Q[i][j] for j in range(N)] for i in range(N)]
 for k in range(1,p):
  n=8;E=list(range(k));K=list(range(k-1))+[k]
  actual=det([[Q[i][j] for j in E] for i in range(n,n+k)])/det([[Q[i][j] for j in K] for i in range(n,n+k)])
  assert actual==up(k,k)/(up(k-1,k)-up(k-1,k-1)*rho(n,k))>0
  checks+=1

output={'exact_inverse_minor_identity_checks':checks,'permutations_checked':len(results),
 'cases':results,'all_passed':True,
 'scope':'Exact finite identities checked from independent moment LDU. Limits follow from the manuscript asymptotic proof, not finite numerics.'}
Path(__file__).with_name('label_orders_checks.json').write_text(json.dumps(output,indent=2)+'\n')
print(json.dumps({k:v for k,v in output.items() if k!='cases'},indent=2))
