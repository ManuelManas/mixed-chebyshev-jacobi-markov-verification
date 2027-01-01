"""Independent exact moment/path checks for the integrated manuscript (stdlib)."""
from pathlib import Path
from fractions import Fraction as F
from math import prod, lgamma, exp, log
import json
import re
from jacobi_exact import recurrence, moment, lu, rf

W=Path(__file__).resolve().parent
report={'all_passed':False,'Jacobi':[],'Toeplitz':[]}
steps=8
cases=[
 ('rational_3_2',[-F(1,3),F(0),F(1,3)],[F(0),F(1,3)],[F(1),F(4,3)]),
 ('complete_cancellation_2_2',[F(1,10),F(2,5)],[F(0),F(2,5)],[F(0),F(2,5)]),
 ('three_row_weights_2_3',[F(0),F(1,3)],[F(0),F(1,5),F(2,5)],[F(1,2),F(7,10),F(9,10)]),
 ('negative_gamma_2_1',[F(0),F(1,3)],[F(0)],[-F(1,2)]),
 ('classical_Chebyshev_overlap',[F(1,2)],[F(0)],[F(1,2)])]
classical=None
for name,alpha,a,b in cases:
 q=len(a);rows=q*steps+1
 T=recurrence(alpha,a,b,rows)
 L,_=lu(moment(alpha,a,b,rows+q))
 h=[]
 for i in range(rows+q):h.append(1-sum(L[i][k]*h[k] for k in range(i)))
 assert all(x>0 for x in h),(name,'h')
 P=[[x*h[j]/h[i] for j,x in enumerate(row)] for i,row in enumerate(T)]
 assert all(sum(row)==1 for row in P),(name,'row sum')
 assert all(x>=0 for row in P for x in row),(name,'positivity')
 dist={0:F(1)};excursion={0:F(1)}
 u=[F(1)];first=[F(0)]
 for n in range(1,steps+1):
  nxt={};newexc={}
  for state,weight in dist.items():
   for j in range(max(0,state-len(alpha)),state+q+1):
    if P[state][j]:nxt[j]=nxt.get(j,F(0))+weight*P[state][j]
  for state,weight in excursion.items():
   for j in range(max(0,state-len(alpha)),state+q+1):
    if P[state][j]:newexc[j]=newexc.get(j,F(0))+weight*P[state][j]
  dist=nxt;u.append(dist.get(0,F(0)))
  first.append(newexc.pop(0,F(0)));excursion=newexc
  s=1+alpha[0]
  expected=rf(s+a[0],n)/rf(s+b[0]+1,n)*prod((rf(s+x,n)/rf(s+y,n) for x,y in zip(a[1:],b[1:])),start=F(1))
  assert u[n]==expected,(name,n,str(u[n]),str(expected))
  assert first[n]==u[n]-sum(first[k]*u[n-k] for k in range(1,n)),(name,n,'renewal')
 delta=sum(b)-sum(a)
 s=float(1+alpha[0])
 log_mu=lgamma(s+float(a[0]))-lgamma(s+float(b[0])+1)+sum(lgamma(s+float(x))-lgamma(s+float(y)) for x,y in zip(a[1:],b[1:]))
 ratios=[]
 for n in [1000,10000,100000]:
  exponent=lgamma(n+s+float(a[0]))-lgamma(n+s+float(b[0])+1)
  exponent+=sum(lgamma(n+s+float(x))-lgamma(n+s+float(y)) for x,y in zip(a[1:],b[1:]))
  ratios.append(exp(exponent+(float(delta)+1)*log(n)))
 assert abs(ratios[-1]-1)<0.001,(name,ratios)
 report['Jacobi'].append({'case':name,'p':len(alpha),'q':q,'delta':str(delta),'exact_returns':list(map(str,u)),'exact_first_returns':list(map(str,first[1:])),'asymptotic_normalized_ratios':ratios})
 if name=='classical_Chebyshev_overlap':classical=u

def coefficients(beta,omega):
 out=[omega]
 for b in beta:
  nxt=[F(0)]*(len(out)+1)
  for j,c in enumerate(out):nxt[j]+=c;nxt[j+1]+=b*c
  out=nxt
 return out

toeplitz_cases=[(1,1,[F(1),F(1)],F(1),F(1)),
 (2,1,[F(1)]*3,F(1),F(1,2)),
 (2,2,[F(1,2),F(1),F(2),F(3)],F(3,2),F(2,3)),
 (1,3,[F(1,3),F(1),F(2),F(4)],F(5,4),F(3,2))]
for p,q,beta,omega,r in toeplitz_cases:
 c=coefficients(beta,omega);ar=sum(c[j]*r**(j-q) for j in range(p+q+1))
 law={q-j:c[j]*r**(j-q)/ar for j in range(p+q+1)}
 coin=[F(1)]
 for b in beta:
  pi=b*r/(1+b*r);nxt=[F(0)]*(len(coin)+1)
  for j,value in enumerate(coin):nxt[j]+=value*(1-pi);nxt[j+1]+=value*pi
  coin=nxt
 assert all(law[q-j]==value for j,value in enumerate(coin))
 assert sum(law.values())==1
 for i in range(p+2):
  deficit=1-sum(value for jump,value in law.items() if i+jump>=0)
  assert deficit==sum(coin[q+i+1:],F(0))
 dist={0:F(1)};exc={0:F(1)};returns=[F(1)];first=[F(0)]
 for n in range(1,steps+1):
  nxt={};exn={}
  for state,w in dist.items():
   for jump,value in law.items():
    if state+jump>=0:nxt[state+jump]=nxt.get(state+jump,F(0))+w*value
  for state,w in exc.items():
   for jump,value in law.items():
    if state+jump>=0:exn[state+jump]=exn.get(state+jump,F(0))+w*value
  dist=nxt;returns.append(nxt.get(0,F(0)))
  first.append(exn.pop(0,F(0)));exc=exn
  assert first[n]==returns[n]-sum(first[k]*returns[n-k] for k in range(1,n))
 # Invariance under geometric tilting for paths returning to zero.
 unscaled={0:F(1)}
 for n in range(1,steps+1):
  nxt={}
  for state,w in unscaled.items():
   for j,coef in enumerate(c):
    endpoint=state+q-j
    if endpoint>=0:nxt[endpoint]=nxt.get(endpoint,F(0))+w*coef
  unscaled=nxt
  assert returns[n]==unscaled.get(0,F(0))/ar**n
 if p==q==1:assert classical==returns,'exact Chebyshev-Jacobi overlap'
 report['Toeplitz'].append({'p':p,'q':q,'beta':list(map(str,beta)),'r':str(r),'Bernoulli_and_symbol_laws_equal':True,'absorption_deficits_exact':True,'return_rescaling_exact':True,'returns':list(map(str,returns))})

from sample_data import read_values
tex=read_values()
assert r'\label{eq:Jacobi-origin-return-exact}' in tex
assert r'\tfrac{(s_0+a_1)_n}{(s_0+b_1+1)_n}' in tex
assert r'n^{-(\delta+1)}' in tex
# The current article uses sections throughout, including its Chebyshev material.
body = tex.split(r'\begin{document}', 1)[1]
body = re.sub(r'(?<!\\)%[^\n]*', '', body)
assert not re.search(r'\\part(?![A-Za-z@])', body), 'Unexpected division into parts'
report['classical_Chebyshev_Jacobi_origin_laws_equal']=True
report['all_passed']=True
(W/'v09_checks.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'all_passed':True,'Jacobi_cases':len(cases),'Toeplitz_cases':len(toeplitz_cases),'exact_steps_per_case':steps,'classical_overlap':'exact'},indent=2))
