# Exact certificate: for each n, every condition (i),(F1)-(F4) has a numerator with
# nonnegative integer coefficients in t (and positive denominators), where
# c^2 = (1+2t)/(2+2t), t in [0,inf) <=> c in [1/sqrt2, 1).  (c=1 is the binomial case.)
import sys, time
from math import factorial
from flint import fmpz_poly
P1=fmpz_poly([1,2]); P2=fmpz_poly([2,2])   # 1+2t, 2+2t
def Tseq(m):
    # T_j(t) = (2+2t)^m * wtilde_j(s), s=c^2, where W_j = c^(j%2) * wtilde_j(s)
    f=[factorial(i) for i in range(m+1)]
    pw1=[fmpz_poly([1])]; pw2=[fmpz_poly([1])]
    for i in range(m): pw1.append(pw1[-1]*P1); pw2.append(pw2[-1]*P2)
    T=[]
    for j in range(2*m+1):
        p=j%2; acc=fmpz_poly([0])
        for r in range(p, j+1, 2):
            q=(j-r)//2
            if r+q>m: continue
            coef=f[m]//(f[r]*f[q]*f[m-r-q])*2**r
            e=(r-p)//2
            acc+=coef*pw1[e]*pw2[m-e]
        T.append(acc)
    return T
def nonneg(p): return all(int(x)>=0 for x in p.coeffs())
def check(n):
    N=2*n+2; Tn=Tseq(n); Tm=Tseq(n+1)
    g=lambda j: Tn[j] if 0<=j<=2*n else fmpz_poly([0])
    a=[(n+1)*P2*g(k-2) for k in range(N+1)]; b=[Tm[k] for k in range(N+1)]   # F_k=a/b
    A=[N*(P2 if k%2 else P1)*g(k-1) for k in range(N+1)]; B=b                  # H_k=A/B
    bad=[]
    for j in range(1,2*n):   # (i)
        e=(4*P1*P1*Tn[j-1]*Tn[j+1]-P2*P2*Tn[j]*Tn[j]) if j%2==0 else (4*Tn[j-1]*Tn[j+1]-Tn[j]*Tn[j])
        if not nonneg(e): bad.append(('i',j))
    for k in range(1,N):
        Pn=a[k]*a[k]*b[k-1]*b[k+1]-a[k-1]*a[k+1]*b[k]*b[k]
        Gn=2*k*a[k]*b[k-1]*b[k+1]-(k+1)*a[k-1]*b[k]*b[k+1]-(k-1)*a[k+1]*b[k-1]*b[k]
        DG=b[k-1]*b[k]*b[k+1]
        Qn=A[k]*A[k]*B[k-1]*B[k+1]-A[k-1]*A[k+1]*B[k]*B[k]
        for name,e in (('F1',Pn),('F2',DG-Gn),('F3',Gn*b[k]-2*Pn),('F4',Qn)):
            if not nonneg(e): bad.append((name,k))
    return bad
lo,hi=int(sys.argv[1]),int(sys.argv[2])
t0=time.time()
for n in range(lo,hi+1):
    r=check(n)
    if r or n%10==0: print('n=',n,'OK' if not r else r,f'{time.time()-t0:.1f}s',flush=True)
print('done',lo,'..',hi)
