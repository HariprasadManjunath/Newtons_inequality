# Certify (*):  Psi_k = 3/4 - lam_{k-1} (1+s'_k)(1 - lam_{k-2}/4) >= 0  for all 2<=k<=L, L>=152, C in [1/2,1],
# where s'_k is the proven upper bound for (delta_{k-2}-delta_{k-1})/delta_{k-1}.
import sys, time
from mpmath import iv, mpf
iv.dps=30
NMIN=151
def fband(yi,eps,C):
    a=1-C
    def solve(sign):
        q=yi*yi/2-sign*yi*eps/2; A=C+a*yi
        disc=C*C+a*C*yi*(2-yi)+sign*a*yi*eps      # = A^2-2aq, dependency-free
        disc=iv.mpf([max(disc.a,0),disc.b])
        return q/(A+iv.sqrt(disc))
    lo=solve(+1); hi=solve(-1)
    return iv.mpf([max(lo.a,0),hi.b])
def eta_band(yi,eps,C):
    f=fband(yi,eps,C); e=yi-2*f
    return iv.mpf([max(e.a,0),e.b])
def pieces(y1,y2,eps,C,y0=None):
    # y1=y_{k-1}, y2=y_{k-2}
    a=1-C
    y0=y1+eps if y0 is None else y0
    h1=eta_band(y1,eps,C); h2=eta_band(y2,eps,C); h0=eta_band(y0,eps,C)
    g=lambda yi,eta: C*(1-yi)/(C+a*eta)
    g1=g(y1,h1); g2=g(y2,h2); g0=g(y0,h0)          # g_{k-1}, g_{k-2}, g_k  (intervals over H uncertainty)
    e1=iv.mpf([max(g0.a,0),g1.b]); e2=iv.mpf([max(g1.a,0),g2.b])   # e_{k-1} in [g_k,g_{k-1}], e_{k-2} in [g_{k-1},g_{k-2}]
    lam1=(C*y1+a*h1)/(C*(2-y1)+a*h1)
    Sbar=(a/(C*(C+a*h1)))*((1+lam1)*g1+e2+e1*(C+a*g2*e2))  # L * s' upper
    return h1,h2,g1,g2,e1,e2,lam1,Sbar
def psi_y(Y,S,Cv):
    # region R1: y=k/L, s=eps/y
    C=Cv; a=1-C; eps=S*Y
    eps=iv.mpf([eps.a,min(eps.b,mpf(1)/(NMIN+1))])
    y1=Y-eps; y2=Y-2*eps
    y1=iv.mpf([max(y1.a,0),y1.b]); y2=iv.mpf([max(y2.a,0),y2.b])
    h1,h2,g1,g2,e1,e2,lam1,Sbar=pieces(y1,y2,eps,C)
    lam2=(C*y2+a*h2)/(C*(2-y2)+a*h2)
    sp=eps*Sbar
    return iv.mpf(3)/4 - lam1*(1+sp)*(1-lam2/4)
def psi_mu(M,SS,Cv):
    # region R2: mu=1-y_{k-1}, ss=eps/mu ; returns 4*Psi/mu lower enclosure
    C=Cv; a=1-C; eps=SS*M
    y1=1-M; y2=1-M*(1+SS); y0=1-M*(1-SS)
    h1,h2,g1,g2,e1,e2,lam1,Sbar=pieces(y1,y2,eps,C,y0)
    d1=C*(1+M)+a*h1; d2=C*(1+M*(1+SS))+a*h2
    u_m=2*C/d1                                   # u/mu
    Lv=2*C*((C+a*h2)+a*e2*M*(1+SS))/(d1*d2)        # L*v
    v_m=SS*Lv                                     # v/mu
    u=M*u_m; v=M*v_m
    sp_m=SS*Sbar                                  # s'/mu
    return 2*u_m - v_m + M*u_m*u_m + M*u_m*v_m - sp_m*(3+v)
def bnb(fn, b0, maxdepth=30, constraint=None):
    stack=[(b0,0)]; ok=0; fails=[]
    while stack:
        box,dep=stack.pop()
        if constraint and not constraint(box): continue
        try: val=fn(*[iv.mpf(list(x)) for x in box])
        except (ZeroDivisionError,ValueError,AssertionError): val=None
        if val is not None and val.a>0: ok+=1; continue
        if dep>maxdepth: fails.append(box); continue
        i=max(range(3),key=lambda t:(box[t][1]-box[t][0])/(b0[t][1]-b0[t][0]))
        m=(box[i][0]+box[i][1])/2
        b1=list(box); b2=list(box); b1[i]=(box[i][0],m); b2[i]=(m,box[i][1])
        stack+=[(tuple(b1),dep+1),(tuple(b2),dep+1)]
    return ok,fails
if __name__=="__main__":
    t0=time.time()
    mu0=mpf('0.2')
    # R1: y in [0, 1-mu0+1/152], s in [0,1/2]  (k>=2)
    okA,fA=bnb(psi_y,((mpf(0),1-mu0+mpf(1)/152),(mpf(0),mpf('0.5')),(mpf('0.5'),mpf(1))),
               constraint=lambda b: b[1][0]*b[0][0] <= mpf(1)/(NMIN+1))
    print(f"R1 (y-param): certified {okA} boxes, failures {len(fA)}  {time.time()-t0:.0f}s", fA[:3])
    # R2: mu in [0,mu0], ss=eps/mu in [0,1] with eps=ss*mu <= 1/152
    okB,fB=bnb(psi_mu,((mpf(0),mu0),(mpf(0),mpf(1)),(mpf('0.5'),mpf(1))),
               constraint=lambda b: b[1][0]*b[0][0] <= mpf(1)/(NMIN+1))
    print(f"R2 (mu-param): certified {okB} boxes, failures {len(fB)}  {time.time()-t0:.0f}s", fB[:3])
