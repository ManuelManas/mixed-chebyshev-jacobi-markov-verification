"""Exact, independent checks of the repaired proof and the new short extensions."""
from fractions import Fraction as F
from math import prod
from pathlib import Path
import json, re
from jacobi_exact import lu, det, recurrence, constants, inverse_columns
W=Path(__file__).resolve().parent
def product(xs):return prod(xs,start=F(1))
def rising(x,n):return product(x+t for t in range(n))
def triangle_solve(A,B):
 n=len(A);X=[]
 for i in range(n):X.append([(B[i][j]-sum(A[i][k]*X[k][j] for k in range(i)))/A[i][i] for j in range(n)])
 return X
def multiply(A,B):return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
cases=[
 ('weak_equalities', ['-1/3','0','1/3'],['0','1/3'],['0','2/3']),
 ('complete_cancellation',['0','1/2'],['0','1/3','2/3'],['0','1/3','2/3']),
 ('partial_cancellation',['-1/5','1/5'],['0','1/2','3/4'],['1/2','1','5/4']),
 ('strict_original',['-1/3','0','1/3'],['0','1/3'],['1','4/3']),
 ('q2_outside_pairwise',['0'],['1/2','3/5'],['1/5','9/10']),
 ('q1_gamma_negative',['-1/4','0','1/3'],['1/2'],['0']),
 ('q1_removable_R_pole',['-1','-2/3'],['1/2'],['0']),
 ('unordered_labels',['1/2','0'],['0','3/2','7/4'],['1','5/2','11/4']),
 ('noncentral_labels',['0','7/4','1/3'],['0','1/3'],['1','4/3']),
]
summary=[];pivot_count=lower_count=normalizer_count=0
for name,alpha,a,b in cases:
 alpha,a,b=[list(map(F,x)) for x in [alpha,a,b]];p,q=len(alpha),len(a);size=13
 AB,z,v,upper=constants(alpha,a,b)
 d=[product((b[r]-b[h])/(b[r]-a[h]) for h in range(r)) for r in range(q)]
 def moment_entry(i,j):
  u,r=divmod(i,q);zz=z(j)
  if q==1:return rising(zz+a[0],u)/rising(zz+b[0]+1,u)
  return (zz+b[0])/(zz+u+b[r])*product(rising(zz+x,u)/rising(zz+y,u) for x,y in zip(a,b))
 def pivot(N,k):
  if N==0:return F(1)
  BN=AB(N)[1];last=z(N+k)
  return d[N%q]*product(last-z(j+k) for j in range(N))*product(BN-AB(h)[0] for h in range(1,N+1))/product(z(j+k)+BN for j in range(N))/product(last+AB(h)[1] for h in range(1,N+1))
 def normalizer(N,k):
  u,ell=divmod(N,p);vv,j=divmod(N,q)
  al=[z(i+k)-1 for i in range(p)]
  return -product(rising(aa-b[j]-vv,vv) for aa in a)*product(b[h]-b[j] for h in range(j))/product(rising(al[i]+b[j]+vv+1,u+int(i<=ell)) for i in range(p))
 lus=[lu([[moment_entry(i,j+k) for j in range(size)] for i in range(size)]) for k in range(p+1)]
 lower=[]
 for k,(L,U) in enumerate(lus):
  for N in range(size):
   assert U[N][N]==pivot(N,k),(name,N,k,U[N][N],pivot(N,k));pivot_count+=1
  if k==0:continue
  connector=triangle_solve(lus[k-1][0],L);lower.append(connector)
  for i in range(size):
   for j in range(size):
    expected=F(1) if i==j else pivot(i,k-1)/pivot(j,k) if i==j+1 else F(0)
    assert connector[i][j]==expected,(name,k,i,j);lower_count+=1
  if q>1:
   for N in range(size-1):
    vv,j=divmod(N,q)
    coeff=-normalizer(N+1,k-1)/normalizer(N,k)*(z(N+k)-z(k-1))/(z(N+k)+b[j]+vv)
    assert coeff==connector[N+1][N],(name,N,k);normalizer_count+=1
    BN=AB(N)[1] if N else b[0]
    gn=(-1)**(N+1)*d[N%q]*product(BN-AB(h)[0] for h in range(1,N+1))/product(z(jj+k)+BN for jj in range(N+1))
    assert gn==normalizer(N,k),(name,N,k,'normalizer product');normalizer_count+=1
 # The full-cycle product must reproduce the directly eliminated recurrence.
 V=[]
 for s in range(q,0,-1):
  V.append([[v(s,i) if i==j else F(1) if j==i+1 else F(0) for j in range(size)] for i in range(size)])
 uppergroup=V[0]
 for M in V[1:]:uppergroup=multiply(uppergroup,M)
 uppergroup=[[val*d[i%q]/d[j%q] for j,val in enumerate(row)] for i,row in enumerate(uppergroup)]
 fac=lower[0]
 for M in lower[1:]+[uppergroup]:fac=multiply(fac,M)
 L=lus[0][0];rows=size-q
 direct=[]
 for i in range(rows):direct.append([L[i+q][j]-sum(L[i][k]*direct[k][j] for k in range(i)) for j in range(size)])
 assert fac[:rows]==direct,(name,'full cycle')
 if name not in ['unordered_labels','noncentral_labels']:
  assert all(B[n][n-1]>0 for B in lower for n in range(1,size)),name
  assert all(v(s,n)>0 for s in range(1,q+1) for n in range(size)),name
  assert all(x>0 for i,row in enumerate(direct) for x in row[max(0,i-p):i+q+1]),name
 summary.append({'family':name,'p':p,'q':q,'rows':rows,'pivots_and_factorization':'PASS'})

alpha=list(map(F,['-1/6','1/6']));a=list(map(F,['0','31/20','8/5']));b=list(map(F,['1/2','2','3']))
T=recurrence(alpha,a,b,9)
mins=[min(row[max(0,i-2):i+4]) for i,row in enumerate(T)]
expected=list(map(F,['10439/54740','281853/10701670','1127412/1049707925','6209811/682000000000','275319/62968750','398470687252428/6342825267716027','865775223/259149027737600','16255547451/6334142412500','125484267863562/1173149644166885']))
assert mins==expected and all(x>0 for x in mins)
K = max(0, (a[-1] - b[0]).__floor__())
M = (max(alpha) - min(alpha)).__floor__()
cut = max(len(alpha) * (M + 1), len(alpha) + len(a) * K - 1)
assert cut == 4
AB,z,v,upper=constants(alpha,a,b)
for n in range(1,100):assert sum(AB(j)[0]>AB(n)[1] for j in range(1,n+1))==(2 if n%3==0 else 0)

# This general bound depends on arbitrary positive factors, not Jacobi formulas.
bound_checks=0
for r in range(2,7):
 for offset in range(3):
  def coeff(s,n):return F(1+((3*s+5*n+offset)%13),1+((s+7*n+offset)%11))
  Q=inverse_columns(coeff,r,18)
  size=18
  A=[[F(i==j) for j in range(size)] for i in range(size)]
  for k in range(1,r):
   B=[[F(1) if i==j else coeff(k,i) if i==j+1 else F(0) for j in range(size)] for i in range(size)]
   A=multiply(A,B);bound=A[k][0]/A[k-1][0]
   for n in range(1,18-k):
    E=range(k);FF=list(range(k-1))+[k];I=range(n,n+k)
    den=det([[Q[i][j] for j in FF] for i in I]);num=det([[Q[i][j] for j in E] for i in I])
    assert den>0 and num>=bound*den,(r,k,n)
    bound_checks+=1

from sample_data import read_values
tex=read_values()
assert all(str(x) in tex for x in expected[:cut])
assert r'\(a_h\le b_h\)' in tex
assert 'global criterion\nof' not in tex
result={'all_passed':True,'new_pivot_entries':pivot_count,'full_lower_connector_entries':lower_count,
 'closed_normalizer_identities':normalizer_count,'families':summary,'exterior_cutoff':cut,
 'exterior_minima':list(map(str,mins)),'crossing_counts_checked':99,
 'general_PBF_necessary_bounds':bound_checks}
(W/'v07_checks.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
