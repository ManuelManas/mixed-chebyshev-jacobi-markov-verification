from fractions import Fraction as F
from math import prod
import json

def rf(x,n): return prod((x+i for i in range(n)),start=F(1))
def lu(A):
    n=len(A); L=[[F(i==j) for j in range(n)] for i in range(n)]
    U=[[F(0) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i,n): U[i][j]=A[i][j]-sum(L[i][k]*U[k][j] for k in range(i))
        assert U[i][i]!=0
        for j in range(i+1,n): L[j][i]=(A[j][i]-sum(L[j][k]*U[k][i] for k in range(i)))/U[i][i]
    return L,U
def moment(alpha,a,b,n,shift=0):
    p,q=len(alpha),len(a)
    def entry(i,j):
        u,r=divmod(i+shift,q); v,k=divmod(j,p); s=alpha[k]+1
        return prod((rf(s+aa,u+v)/rf(s+bb,u+v) for aa,bb in zip(a,b)),start=F(1))/(s+u+v+b[r])
    return [[entry(i,j) for j in range(n)] for i in range(n)]
def recurrence(alpha,a,b,rows):
    p,q=len(alpha),len(a); n=rows+q
    L,U=lu(moment(alpha,a,b,n))
    T=[]
    for i in range(rows):
        T.append([L[i+q][j]-sum(L[i][k]*T[k][j] for k in range(i)) for j in range(n)])
    # L^{-1} applied to the vector of ones gives h.
    h=[]
    for i in range(n): h.append(1-sum(L[i][k]*h[k] for k in range(i)))
    return T,h
def upper(alpha,a,b,rows):
    piv=[ [U[i][i] for i in range(rows)] for L,U in [lu(moment(alpha,a,b,rows,s)) for s in range(len(a)+1)]]
    return [[piv[s][i]/piv[s-1][i] for i in range(rows)] for s in range(1,len(a)+1)]

results={}
alpha=[-F(1,3),F(0),F(1,3)]; a=[F(0),F(1,3)]; b=[F(1),F(4,3)]
T,h=recurrence(alpha,a,b,9)
P=[[x*h[j]/h[i] for j,x in enumerate(row)] for i,row in enumerate(T)]
expected=[['1/8','11/24','5/12'],['1/24','29/120','61/132','14/55'],['1/132','53/660','251/858','2021/5005','216/1001'],['1/1584','1657/102960','909/8008','4622/15015','12555/32032','495/2912'],['0','4/2925','2143/90090','54666/425425','24067/74256','149347/414960','1573/9690']]
assert all(P[i][:len(row)]==list(map(F,row)) for i,row in enumerate(expected))
assert all(sum(row)==1 for row in P)
assert h[:6]==list(map(F,['1','1/6','5/12','7/165','90/1001','3/416']))
returns=[P[0][0],sum(P[0][j]*P[j][0] for j in range(3)),sum(P[0][j]*P[j][k]*P[k][0] for j in range(3) for k in range(5))]
assert returns==[F(1,8),F(5,132),F(5,308)]
U=upper(alpha,a,b,6)
assert U[0]==list(map(F,['5/6','13/5','68/715','36525/21658','10087/155840','191360/126939']))
assert U[1]==list(map(F,['3/20','4/117','150/187','187/4870','6331/6681','6419/174800']))
results['rational_3_2']={'P_first_5_rows':'exact match','row_sums_first_9':'all 1','h_first_6':'exact match','upper_factors_first_6':'exact match','return_probabilities':list(map(str,returns))}

alpha=[-F(1,6),F(1,6)]; a=[F(0),F(31,20),F(8,5)]; b=[F(1,2),F(2),F(3)]
T,h=recurrence(alpha,a,b,12)
mins=[min(row[max(0,i-2):i+4]) for i,row in enumerate(T)]
assert mins[:4]==list(map(F,['10439/54740','281853/10701670','1127412/1049707925','6209811/682000000000']))
assert all(x>0 for x in mins)
results['exterior_2_3']={'initial_minima':'exact match','first_12_rows_positive':True}

alpha=[F(0),F(1,2)]; a=[F(0),F(3,2),F(7,4)]; b=[F(1),F(5,2),F(11,4)]
U=upper(alpha,a,b,4)
assert U[0][2]==-F(102,49) and U[1][2]==-F(1985,836)
results['BTP_negative_prescribed_factors']=list(map(str,[U[0][2],U[1][2]]))

alpha=[F(0)]; a=list(map(F,['0','1/10','6/5','7/5','8/5'])); b=list(map(F,['1','11/10','11/5','12/5','13/5']))
U=upper(alpha,a,b,4)
assert U[1][3]==-F(104719,19859375)
_,D=lu(moment(alpha,a,b,34,2))
det=F(1); signs=[]
for i in range(34):
    det*=D[i][i]; signs.append(1 if det>0 else -1)
assert signs[3:33]==[-1]*30 and signs[33]==1
results['q5_obstruction']={'U2_3_3':str(U[1][3]),'negative_D2_orders_4_to_33':True,'D2_order_34_positive':True}
def det(A):
    if not A: return F(1)
    _,U=lu(A)
    return prod((U[i][i] for i in range(len(A))),start=F(1))
def mm(A,B): return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
alpha=[-F(1,3),F(0),F(1,3)]; a=[F(0),F(1,3)]; b=[F(1),F(4,3)]
T,h=recurrence(alpha,a,b,10)
p,q=3,2; n=7
def initial(s,k,lower):
    return det([[T[i+s if lower else i][j if lower else j+s] for j in range(k)] for i in range(k)])
Ls=[]; Us=[]
for aa in range(p,0,-1):
    B=[[F(i==j) for j in range(n)] for i in range(n)]
    for N in range(n-aa): B[N+aa][N+aa-1]=initial(aa,N+1,True)*initial(aa-1,N,True)/(initial(aa,N,True)*initial(aa-1,N+1,True))
    Ls.append(B)
for bb in range(1,q+1):
    B=[[F(i==j) for j in range(n)] for i in range(n)]
    for N in range(n-bb): B[N+bb-1][N+bb]=initial(bb,N+1,False)*initial(bb-1,N,False)/(initial(bb,N,False)*initial(bb-1,N+1,False))
    Us.append(B)
D=[[F(0) for j in range(n)] for i in range(n)]
for i in range(n): D[i][i]=initial(0,i+1,True)/initial(0,i,True)
out=Ls[0]
for B in Ls[1:]+[D]+Us: out=mm(out,B)
assert out==[row[:n] for row in T[:n]]
results['Metelmann_factorization_7x7']='exact match'
print(json.dumps(results,indent=2))
