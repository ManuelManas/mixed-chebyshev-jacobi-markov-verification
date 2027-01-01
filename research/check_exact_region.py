"""Exact checks of the sign conditions and the limits of minors."""
from fractions import Fraction as F
from math import prod
from pathlib import Path
import json

def rf(x,n):return prod((x+i for i in range(n)),start=F(1))
def det(A):
 A=[r[:] for r in A];d=F(1)
 for i in range(len(A)):
  if A[i][i]==0:
   candidates=[j for j in range(i+1,len(A)) if A[j][i]]
   if not candidates:return F(0)
   j=candidates[0];A[i],A[j]=A[j],A[i];d=-d
  v=A[i][i];d*=v
  for j in range(i+1,len(A)):
   c=A[j][i]/v
   for k in range(i+1,len(A)):A[j][k]-=c*A[i][k]
 return d
def lu(A):
 n=len(A);L=[[F(i==j) for j in range(n)] for i in range(n)];U=[[F(0) for _ in range(n)] for _ in range(n)]
 for i in range(n):
  for j in range(i,n):U[i][j]=A[i][j]-sum(L[i][k]*U[k][j] for k in range(i))
  assert U[i][i]
  for j in range(i+1,n):L[j][i]=(A[j][i]-sum(L[j][k]*U[k][i] for k in range(i)))/U[i][i]
 return L,U
def moment(alpha,a,b,n):
 p,q=len(alpha),len(a)
 def entry(i,j):
  u,r=divmod(i,q);v,k=divmod(j,p);s=alpha[k]+1
  return prod((rf(s+x,u+v)/rf(s+y,u+v) for x,y in zip(a,b)),start=F(1))/(s+u+v+b[r])
 return [[entry(i,j) for j in range(n)] for i in range(n)]
def recurrence(alpha,a,b,n):
 q=len(a);L,_=lu(moment(alpha,a,b,n+q));T=[]
 for i in range(n):T.append([L[i+q][j]-sum(L[i][k]*T[k][j] for k in range(i)) for j in range(n+q)])
 return T
def sgn(x):return int(x>0)-int(x<0)
def constants(alpha,a,b):
 p,q=len(alpha),len(a)
 def AB(m):
  d,h=divmod(m-1,q)
  return a[h]+d,(b[h+1] if h<q-1 else b[0]+1)+d
 def z(n):return alpha[n%p]+n//p+1
 def v(s,N):
  if not N:return (z(0)+AB(s)[0])/(z(0)+AB(s)[1])
  m=s-1+N
  return (z(N)+AB(s)[0])/(z(N)+AB(m+1)[1])*prod(((z(j)+AB(m)[1])/(z(j)+AB(m+1)[1]) for j in range(N)),start=F(1))*prod((AB(m+1)[1]-AB(s-1+h)[0] for h in range(2,N+2)),start=F(1))/prod((AB(m)[1]-AB(s-1+h)[0] for h in range(1,N+1)),start=F(1))
 d=[prod(((b[n]-b[h])/(b[n]-a[h]) for h in range(n)),start=F(1)) for n in range(q)]
 def upper(s,n):
  N=n-1
  return d[N%q]/d[(N+1)%q]*prod((v(r,N+1) for r in range(1,s)),start=F(1))/prod((v(r,N) for r in range(1,s+1)),start=F(1))
 return AB,z,v,upper
def inverse_columns(coef,r,N):
 Q=[[F(i==j) for j in range(r)] for i in range(N)]
 for s in range(1,r+1):
  for n in range(1,N):
   value=coef(s,n)
   for j in range(min(n+1,r)):Q[n][j]+=value*Q[n-1][j]
 return Q
def delta(values):return [b-a for a,b in zip(values,values[1:])]

if __name__ == "__main__":
    results={}
    # Independently compute exact polynomial leading coefficients of inverse minors.
    # The factors have arbitrary finite signs and are constant 1 beyond row 3:
    # all adjacent accumulated products have beta_s=1 and nonzero signed constants.
    leading_checks=0
    for r in range(2,9):
     for offset in [0,1,3]:
      def original(s,n):return F(-1 if n<=3 and (s+2*n)%5 in [0,1] else 1)
      coef=lambda s,n:original(s,n+offset)
      Q=inverse_columns(coef,r,60)
      for k in range(1,r):
       degree=k*(r-k);start=8
       numerator=[];denominator=[]
       for n in range(start,start+degree+2):
        numerator.append(det([[Q[i][j] for j in range(1,k+1)] for i in range(n,n+k)]))
        denominator.append(det([[Q[i][j] for j in range(k)] for i in range(n,n+k)]))
       for _ in range(degree):numerator=delta(numerator);denominator=delta(denominator)
       assert numerator[0]==numerator[1]!=0 and denominator[0]==denominator[1]!=0
       expected=1/prod((coef(s,k-s+1) for s in range(1,k+1)),start=F(1))
       assert numerator[0]/denominator[0]==expected
       leading_checks+=1
    results['exact_signed_shifted_minor_limits']={'checks':leading_checks,'bandwidths':[2,3,4,5,6,7,8],'method':'exact leading coefficients by rational finite differences, including trailing restrictions'}

    closing=[]
    for q in range(2,9):
     alpha=[F(1,2),F(0),F(1,3)]
     b=[F(1)]+[F(3)+F(i,2) for i in range(q-1)]
     for outside in [False,True]:
      a=[F(0)]+[(F(2) if outside else F(1))+F(i+1,10*q) for i in range(q-1)]
      AB,z,v,upper=constants(alpha,a,b)
      expected=(z(1)+a[-2])/(z(1)+b[0]+1)*(z(0)+b[-1])/(z(0)+b[0]+1)*(b[0]+1-a[-1])/(b[-1]-a[-2])
      assert v(q-1,1)==expected
      assert sgn(expected)==(-1 if outside else 1)
      closing.append({'q':q,'outside':outside,'connector':str(expected)})
    results['closing_connectors']=closing

    cases=[
     ('ordered_inside',['0','1/3'],['0','1/5','1/2'],['1','6/5','7/5']),
     ('reversed_inside',['1/2','0'],['0','3/2','7/4'],['1','5/2','11/4']),
     ('permuted_inside',['1/2','0','1/3'],['0','1/3'],['1','4/3']),
     ('wide_alpha',['0','3/2'],['0','3/2','7/4'],['1','5/2','11/4']),
     ('wide_permuted',['4/3','0','5/3'],['0','1/3'],['1','4/3']),
     ('complete_gamma_cancellation',['0','1/3'],['0','1/4','1/2'],['0','1/4','1/2']),
     ('partial_gamma_cancellation',['-1/4','1/3'],['0','1/2','4/3'],['1/2','1','3/2']),
     ('scalar_row',['1/2','0','1/3'],['0'],['1'])]
    minor_checks=[]
    for name,alpha,a,b in cases:
     alpha,a,b=[list(map(F,x)) for x in [alpha,a,b]];p,q=len(alpha),len(a)
     T=recurrence(alpha,a,b,10+p);negative=[];count=0
     assert a[-1]<b[0]+1
     for lower,width in [(True,p),(False,q)]:
      for shift in range(width+1):
       for N in range(1,8):
        D=det([[T[i+shift if lower else i][j if lower else j+shift] for j in range(N)] for i in range(N)])
        expected=prod((sgn(1+alpha[j%p]+j//p-alpha[i]) for i in range(shift) for j in range(N)),start=1) if lower else 1
        assert sgn(D)==expected
        if D<0:negative.append({'lower':lower,'shift':shift,'order':N,'value':str(D)})
        count+=1
     assert bool(negative)==(max(alpha)-min(alpha)>1)
     minor_checks.append({'case':name,'checked':count,'first_negative':negative[:1]})
    results['initial_minor_signs']=minor_checks

    resonances=[]
    for q in range(2,6):
     for m in [1,2]:
      a=[F(h,10*q) for h in range(q-1)]+[F(1+m)]
      b=[F(1)]+[F(3+m)+F(h,10) for h in range(q-1)]
      alpha=[F(0),F(1,3)];N=q*m+1
      assert det(moment(alpha,a,b,N))==0
      resonances.append({'q':q,'positive_integer_gap':m,'singular_leading_order':N})
    assert det(moment([F(0),F(1)],[F(0),F(1,3)],[F(1),F(4,3)],3))==0
    results['normality_resonances']=resonances+[{'alpha_gap':1,'singular_leading_order':3}]

    # Reproduce the high-order obstruction without importing any earlier scripts.
    alpha=list(map(F,['-1/6','1/6']));a=list(map(F,['0','31/20','8/5']));b=list(map(F,['1/2','2','3']))
    AB,z,v,upper=constants(alpha,a,b);N=54
    Q=inverse_columns(upper,3,N)
    U=[[F(i==j) for j in range(N)] for i in range(N)]
    for s in [3,2,1]:
     entries=[upper(s,n) for n in range(1,N)]
     for row in U:
      for j in range(N-1,0,-1):row[j]+=row[j-1]*entries[j-1]
    direct=det([[U[i][j] for j in range(2,52)] for i in range(50)])
    inverse_minor=det([[Q[i][j] for j in range(2)] for i in [50,51]])
    assert direct==inverse_minor<0
    diagonal=prod((v(s,n) for n in range(50) for s in [1,2,3]),start=F(1))
    assert diagonal>0
    results['exterior_obstruction']={'rows':[0,49],'columns':[2,51],'inclusive':True,
     'T_minor':str(diagonal*direct),'sign':-1,'methods_agree_exactly':True}

    out=Path(__file__).with_name('exact_region_checks.json');out.write_text(json.dumps(results,indent=2)+'\n')
    print(json.dumps({'signed_limit_checks':leading_checks,'closing_connector_checks':len(closing),
     'initial_minor_checks':sum(x['checked'] for x in minor_checks),'resonance_checks':len(resonances)+1,
     'negative_order_50_minor_reproduced':True,'all_passed':True},indent=2))
