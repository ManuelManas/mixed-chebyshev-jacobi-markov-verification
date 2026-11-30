"""Exact checks for the independent October 7 working note; standard library only."""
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

