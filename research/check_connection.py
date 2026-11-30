"""Exact tests of the transition of inverse-tail bases, stdlib only."""
from jacobi_exact import F,prod,det,lu,moment,constants,inverse_columns
from itertools import combinations
from functools import lru_cache
from pathlib import Path
import json

def mm(A,B):return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
def eye(n):return [[F(i==j) for j in range(n)] for i in range(n)]
def transpose(A):return list(map(list,zip(*A)))
def connection(a,b):
 q=len(a);C=[[F(0) for _ in range(q)] for _ in range(q)]
 for n in range(q):
  C[n][n]=prod(((b[n]-b[h])/(b[n]-a[h]) for h in range(n)),start=F(1))
  for k in range(n):
   C[n][k]=(b[k]-a[k])*prod((b[n]-b[h] for h in range(k)),start=F(1))/prod((b[n]-a[h] for h in range(k+1)),start=F(1))
 return C
def prefix_basis(coef,q):
 H=eye(q);C=[[F(0) for _ in range(q)] for _ in range(q)]
 for j in range(q):
  for i in range(q):C[i][j]=(-1)**i*H[i][0]
  if j<q-1:
   L=eye(q)
   for i in range(1,q):L[i][i-1]=coef(j+1,i)
   H=mm(H,L)
 return C
def minor(A,I,J):return det([[A[i][j] for j in J] for i in I])

results={};checks=0
# The inverse-tail kernel has sign (-1)^(k choose 2) on EVERY minor,
# for arbitrary positive factors; no asymptotic assumption is used here.
kernelchecks=0
for r in range(2,7):
 def a(s,n):return F(2+(3*s+5*n)%11,2+(s+7*n)%13)
 Q=inverse_columns(a,r,10);R=mm(Q,prefix_basis(a,r))
 for k in range(1,min(r,4)+1):
  for J in combinations(range(r),k):
   for I in combinations(range(7),k):
    assert (-1)**(k*(k-1)//2)*minor(R,I,J)>=0
    kernelchecks+=1
results['positive_tail_kernel_minors']=kernelchecks

families=[]
for q in range(2,9):
 alpha=[F(0),F(1,3)]
 for exterior in [False,True]:
  a=[F(9*h,5*(q-1)) if exterior else F(h,2*q) for h in range(q)]
  b=[max(F(1)+F(h,10),a[h]+F(2,5)) for h in range(q)]
  families.append((f'q{q}_'+('wide_a' if exterior else 'inside'),alpha,a,b))
families.extend([
 ('q5_invisible_corners',[F(0)],list(map(F,['0','1/10','6/5','7/5','8/5'])),list(map(F,['1','11/10','11/5','12/5','13/5']))),
 ('partial_cancellation',[F(0),F(1,3)],list(map(F,['0','1','6/5','7/5','8/5'])),list(map(F,['1','11/10','11/5','12/5','13/5']))),
 ('complete_cancellation',[F(1,2),F(0)],list(map(F,['0','1/10','1/5','3/10','2/5'])),list(map(F,['0','1/10','1/5','3/10','2/5'])))
])

outputs=[];direct_tail_checks=0
for name,alpha,a,b in families:
 q=len(a);AB,z,v,up0=constants(alpha,a,b);up=lru_cache(None)(up0)
 C=connection(a,b);d=[C[i][i] for i in range(q)]
 Pn=[prod((v(s,0) for s in range(1,j+1)),start=F(1)) for j in range(q)]
 Pc=[(z(0)+b[0])/(z(0)+b[j]) for j in range(q)]
 E=[[Pn[i]*C[j][i]/Pc[j] for j in range(q)] for i in range(q)]
 Cn=prefix_basis(up,q)
 L,U=lu(moment(alpha,a,b,q))
 Cp=[[(-1)**i*L[j][i]/Pc[j] for j in range(q)] for i in range(q)]
 assert mm(Cn,E)==Cp
 checks+=1
 for k in range(1,q):
  for J in combinations(range(q),k):
   assert minor(E,range(k),J)==prod(Pn[:k])*minor(C,J,range(k))/prod(Pc[j] for j in J)
   checks+=1
 entry={'name':name,'q':q,'basis_identity':True}
 if name in ['q5_inside','q5_invisible_corners','complete_cancellation']:
  # Obtain prescribed entries independently by Gaussian elimination of
  # row-shifted MOMENT matrices, then compare all inverse-tail columns.
  size=12;M=moment(alpha,a,b,size+q)
  pivots=[]
  for s in range(q+1):
   _,Us=lu([row[:size] for row in M[s:s+size]])
   pivots.append([Us[i][i] for i in range(size)])
  w=lambda s,n:pivots[s][n]/pivots[s-1][n]
  def prescribed(s,n):
   return prod((w(t,n) for t in range(1,s)),start=F(1))/prod((w(t,n-1) for t in range(1,s+1)),start=F(1))
  assert prefix_basis(prescribed,q)==Cp
  Qnew=inverse_columns(up,q,size)
  Qold=inverse_columns(prescribed,q,size)
  assert Qnew==Qold
  assert mm(Qold,prefix_basis(prescribed,q))==mm(mm(Qnew,Cn),E)
  direct_tail_checks+=size*q
  entry['direct_moment_factor_and_tail_identity']=True
 if name=='q5_invisible_corners':
  # The missing flag is negative although every previously used corner is positive.
  corners=[minor(C,range(s,q),range(q-s)) for s in range(1,q)]
  assert all(x>0 for x in corners)
  k=3;J=list(range(1,k+1));flag=minor(C,J,range(k));limit=minor(E,range(k),J)
  assert flag<0 and limit<0
  N=48;Q=inverse_columns(up,q,N);Rn=mm(Q,Cn);Rc=mm(Q,Cp)
  ratios=[]
  for n in [1,2,3,5,10,20,40]:
   I=list(range(n,n+k));den=minor(Rn,I,range(k));num=minor(Rc,I,J)
   assert (-1)**(k*(k-1)//2)*den>0
   ratios.append({'n':n,'ratio':str(num/den),'decimal':float(num/den),
                  'violates_positive_factor_kernel':num/den<0})
  assert any(x['violates_positive_factor_kernel'] for x in ratios)
  # Reproduce the previously seen upper entry from moment determinants alone.
  M=moment(alpha,a,b,8)
  D=lambda s,N:minor(M,range(s,s+N),range(N))
  u23=D(1,3)*D(2,4)/(D(1,4)*D(2,3))
  assert u23==F(-104719,19859375)
  entry.update(corners=list(map(str,corners)),missing_flag=str(flag),
    transition_limit=str(limit),transition_limit_decimal=float(limit),
    finite_ratios=ratios,prescribed_U2_33=str(u23))
 outputs.append(entry)
results.update(transition_and_minor_identities=checks,direct_tail_entries_checked=direct_tail_checks,families=outputs,all_passed=True)
Path(__file__).with_name('connection_checks.json').write_text(json.dumps(results,indent=2)+'\n')
print(json.dumps({'positive_tail_kernel_minors':kernelchecks,'transition_and_minor_identities':checks,
 'direct_tail_entries_checked':direct_tail_checks,
 'families':len(families),'q5_certificate':[x for x in outputs if x['name']=='q5_invisible_corners'],
 'all_passed':True},indent=2))
