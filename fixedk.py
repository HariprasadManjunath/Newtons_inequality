# Fixed-k, all-n certificate for (C1) [F and E] and (C2): numerators as polynomials in (m,t), n=k+m, c^2=(1+2t)/(2+2t)
import flint, sys, time
from math import factorial
ctx=flint.fmpq_mpoly_ctx.get(('m','C'),'lex')
m,C=ctx.gens()
ctxz=flint.fmpz_mpoly_ctx.get(('m','t'),'lex')
mz,tz=ctxz.gens()
def falling(base,p):           # prod_{i<p}(base+m-i)
    r=ctx.from_dict({(0,0):1})
    for i in range(p): r=r*(m+(base-i))
    return r
def What(nbase,j):            # W_j^{(n)} = c^{j%2} * What, n=nbase+m ; returns (poly in m,C, parity)
    if j<0: return (ctx.from_dict({}),j%2)
    s_=ctx.from_dict({})
    for s in range(j//2+1):
        r=j-2*s
        coef=flint.fmpq(2**r, factorial(s)*factorial(r))
        s_+=falling(nbase,s+r)*coef*C**(r//2)
    return (s_,j%2)
def prod(*fs):
    p=ctx.from_dict({(0,0):1}); par=0
    for f,q in fs: p=p*f; par+=q
    assert par%2==0
    return p*C**(par//2)
def to_t(P):
    # (2+2t)^D * P(m,(1+2t)/(2+2t)), cleared to integer coefficients
    d=P.to_dict()
    D=max((b for (a,b) in d),default=0)
    den=1
    for v in d.values(): den=den*v.q//flint.fmpz.gcd(den,v.q) if hasattr(v,'q') else den
    out=ctxz.from_dict({})
    one_p=1+2*tz; two_p=2+2*tz
    pw1=[ctxz.from_dict({(0,0):1})]; pw2=[ctxz.from_dict({(0,0):1})]
    for i in range(D): pw1.append(pw1[-1]*one_p); pw2.append(pw2[-1]*two_p)
    for (a,b),v in d.items():
        v=flint.fmpq(v)
        num=int(v.p)*(den//int(v.q))
        out+= num * mz**a * pw1[b]*pw2[D-b]
    return out
def certify(k):
    nb=k; W=lambda j: What(nb,j); V=lambda j: What(nb+1,j)
    N=2*(m+k+1)
    F=prod(W(k-2),W(k-2),V(k-1),V(k+1))-prod(W(k-3),W(k-1),V(k),V(k))
    E=prod(W(k),W(k),V(k-1),V(k+1))-prod(W(k-1),W(k+1),V(k),V(k))
    Qn=prod(V(k),V(k),V(k-1),V(k+1)) - N*N*C*(prod(W(k-1),W(k-1),V(k-1),V(k+1))-prod(W(k-2),W(k),V(k),V(k)))
    res={}
    for name,P in (('F',F),('E',E),('Q',Qn)):
        Pt=to_t(P); cs=[int(x) for x in Pt.to_dict().values()]
        res[name]=(min(cs)>=0 and max(cs)>0, sum(1 for x in cs if x<0), len(cs))
    return res
if __name__=="__main__":
    for k in range(int(sys.argv[1]),int(sys.argv[2])+1):
        t0=time.time(); r=certify(k)
        print(k, r, f"{time.time()-t0:.1f}s", flush=True)
