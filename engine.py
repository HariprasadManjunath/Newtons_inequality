# Rigorous interval enclosures for the analytic region.  Scaled variables: eps=1/L, y=k/L, C=c^2, a=1-C.
from mpmath import iv, mpf
iv.dps=30
def I(x): return x if isinstance(x,type(iv.mpf(1))) else iv.mpf(x)
def hull(a,b): return iv.mpf([min(a.a,b.a),max(a.b,b.b)])
def f_band(yi,eps,C):
    # F_i/L = f in [f_lo,f_hi] from  2f(C+a yi - a f) = yi^2/2 - rho,  rho in [-yi eps/2, yi eps/2]   (Lemma A)
    a=1-C
    def solve(r):
        q=yi*yi/2-r
        A=C+a*yi
        return q/(A+iv.sqrt(A*A-2*a*q))
    lo=solve(yi*eps/2); hi=solve(-yi*eps/2)
    return iv.mpf([max(lo.a,0),hi.b])
def state(y,eps,C,j):
    # index i=k-j : y_i, f_i (F_i/L), eta_i (H_i/L)
    yi=y-j*eps
    f=f_band(yi,eps,C)
    eta=yi-2*f
    eta=iv.mpf([max(eta.a,0),eta.b])
    return yi,f,eta
def g_of(yi,eta,C):   # g_i, 1-g_i
    a=1-C; D=C+a*eta
    return C*(1-yi)/D, (C*yi+a*eta)/D
def lam_of(yi,eta,C):
    a=1-C; return (C*yi+a*eta)/(C*(2-yi)+a*eta)
def quantities(y,eps,C):
    a=1-C
    S={j:state(y,eps,C,j) for j in range(0,5)}      # j=0 -> index k, j=1 -> k-1, ...
    g={j:g_of(S[j][0],S[j][2],C) for j in S}
    lam={j:lam_of(S[j][0],S[j][2],C) for j in S}
    # e_{k-j} in [g_{k-j+1}, g_{k-j}]  (g decreasing in H: use eta bands)
    e={}
    for j in range(1,5):
        lo=g[j-1][0]; hi=g[j][0]
        e[j]=iv.mpf([max(lo.a,0),min(hi.b,1)])
    # L*delta_{k-j} = (C + a g_{k-j} e_{k-j}) / (C + a eta_{k-j+1})
    dl={j:(C+a*g[j][0]*e[j])/(C+a*S[j-1][2]) for j in range(1,5)}
    return S,g,lam,e,dl
def main_ratios(y,eps,C,useE=True):
    a=1-C
    S,g,lam,e,dl=quantities(y,eps,C)
    U3=dl[1]-lam[1]*(dl[2]-lam[2]*dl[3])
    U=U3
    if useE:
        UE=dl[1]-lam[1]*dl[2]/4
        ub=min(U3.b,UE.b); U=iv.mpf([min(U3.a,ub),ub])
    kap=(1+lam[0])*U                    # L*kappa_k upper
    e1=e[1]                              # e_{k-1}
    om_lo=g[1][1]                        # 1-e_{k-1} >= 1-g_{k-1}
    om=iv.mpf([om_lo.a, (1-e1).b])
    yk1,f1,eta1=S[1]
    BQ=om*(1+e1)/eta1
    BF=om*om/(2*f1)
    BE=(1+e1)**2/(2-yk1-eta1)
    return [ (kap/B).b for B in (BQ,BF,BE) ]
