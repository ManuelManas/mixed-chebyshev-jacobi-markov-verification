"""Exact row-reduction and polynomial-certificate checks for Jacobi matrices."""
from fractions import Fraction as F
from math import prod
from pathlib import Path
import contextlib, io, json, re, runpy
W = Path(__file__).resolve().parent
results = {}

# Verify the exact row-reduction used in the inverse-minor proof,
# including nonconstant relative products with no regularity assumption.
rowchecks=0
for r in range(2,7):
 X=lambda s,n:F(2+(s+3*n)%11,3+(2*s+n)%7)
 f={}
 for m in range(r):
  for j in range(r):
   if j>m:f[j,m]=[F(0)]*15
   elif j==m:f[j,m]=[F(1)]*15
   else:
    acc=F(0);vals=[]
    for t in range(15):acc+=X(m,t)*f[j,m-1][t];vals.append(acc)
    f[j,m]=vals
 for k in range(1,r):
  n=4;C=[[f[j,r-1][n+i] for j in range(r)] for i in range(k)]
  for stage in range(1,k):
   for i in range(k-1,stage-1,-1):C[i]=[(x-y)/X(r-stage,n+i) for x,y in zip(C[i],C[i-1])]
  assert C==[[f[j,r-1-i][n+i] for j in range(r)] for i in range(k)]
  rowchecks+=1
results['exact_nested_sum_eliminations']=rowchecks

# All nine sparse polynomial certificates for p=3, including the two
# automatic residue classes not tested by the earlier seven-case script.
with contextlib.redirect_stdout(io.StringIO()):ns=runpy.run_path(str(W/'certificates.py'))
P,Mv,Kv,av,Gv,uv,vv=[ns[x] for x in ['P','M','K','a','G','u','v']]
prf,transform=ns['rf'],ns['transform']
def pp(z,R,alph):
 v=z+R
 for a in alph:v=v*(z-a+R)
 return v
def divide_u_minus_v(p):
 c=p.c.copy();q={}
 while c:
  e=max(c,key=lambda e:(e[4],e))
  assert e[4]>0,('not divisible',e,c[e])
  v=c[e];f=list(e);f[4]-=1;f=tuple(f);q[f]=q.get(f,0)+v
  c[e]-=v
  if not c[e]:del c[e]
  g=list(f);g[5]+=1;g=tuple(g);c[g]=c.get(g,0)+v
  if not c[g]:del c[g]
 return P(q)
R=Kv+1;mv=Mv+1
alph=[av+mv+uv-1,av-1,av+mv+vv-1];x,y=alph[2],alph[0]+1
HII=pp(y,R,alph)*prf(x+Gv+4*R-1,4)-pp(x,R,alph)*prf(y+Gv+4*R-1,4)
alph=[av+mv+uv-1,av+mv+vv-1,av-1];x,y=alph[0],alph[1]
HIII=divide_u_minus_v(pp(x,R,alph)*prf(y+Gv+4*R-3,4)-pp(y,R,alph)*prf(x+Gv+4*R-3,4))
extra=[]
for H,d,e,expected in [(HII,5,5,(9625,2,89160240)),(HIII,4,4,(6875,2,1762520))]:
 C=transform(H,d,e)
 got=(len(C),min(C.values()),sum(c for ix,c in C.items() if ix[0]==ix[1]==0))
 assert got==expected,(got,expected)
 extra.append(got)
results['p3_all_nine_certificates']={'original_seven':len(ns['out']),'extra_two':extra,'all_integer_coefficients_nonnegative':True}

# p=4: reconstruct each divided difference as an identity of rational
# functions in G, using the coefficient lists of the actual revised TEX.
def trim(a):
 while len(a)>1 and not a[-1]:a.pop()
 return a
def add(a,b):return trim([(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))])
def mul(a,b):
 c=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]+=x*y
 return trim(c)
def polprod(shifts):
 p=[F(1)]
 for s in shifts:p=mul(p,[s,F(1)])
 return p
def divexact(a,b):
 a=a[:];q=[F(0)]*max(1,len(a)-len(b)+1)
 while len(a)>=len(b) and any(a):
  i=len(a)-len(b);c=a[-1]/b[-1];q[i]+=c
  a=add(a,[F(0)]*i+[-c*x for x in b])
 assert not any(a),(a,b)
 return trim(q)
tex = (W.parent / "tables/Tables.tex").read_text()
data=[(3,2,F(1,15625),[2,12,14,22,24,32,34,44]),(4,2,F(1,3906250),[12,22,24,26,32,34,36,42,44,46,54,56]),(4,3,F(1,781250),[2,12,14,22,24,32,34,42,44,54]),(5,2,F(9,15625000),[22,23,32,33,36,42,43,46,52,53,56,66]),(5,3,F(9,390625),[12,22,26,32,36,42,46,52,56,66]),(6,2,F(3,39062500),[33,43,46,53,54,56,63,64,66,74,76,84]),(6,3,F(9,3125000),[23,33,36,43,46,53,56,63,66,76]),(7,2,F(1,39062500),[43,52,53,62,63,64,72,73,74,82,84,94]),(7,3,F(3,3125000),[33,43,53,54,63,64,73,74,84,94])]
alpha=[F(2,5),-F(4,5),F(3,5),-F(7,10)]
ext=lambda i:alpha[(i-1)%4]+(i-1)//4
for N,j,kappa,shifts in data:
 R,k=divmod(N,4);nodes=[ext(v) for v in range(k+1,k+6-j)]
 D=polprod([F(c,10) for c in shifts]);num=[F(0)]
 for x in nodes:
  nc=(x+R)*prod((x-a+R for a in alpha),start=F(1))
  if nc==0:continue
  den=polprod([x+5*R+k-j-1+t for t in range(j+2)])
  scale=nc/prod((x-y for y in nodes if y!=x),start=F(1))
  num=add(num,[scale*c for c in divexact(D,den)])
 block=re.search(re.escape('P_{'+str(N)+','+str(j)+'}:')+r'.*?\((.*?)\)',tex,re.S).group(1)
 coeff=[F(int(v)) for v in re.findall(r'[+-]?\d+',block)]
 assert num==[kappa*v for v in coeff],(N,j,num,coeff)
 assert min(coeff)>0
results['p4_nine_complete_rational_function_identities']=len(data)
results['all_passed']=True
(W/'new_checks.json').write_text(json.dumps(results,indent=2)+'\n')
print(json.dumps(results,indent=2))
