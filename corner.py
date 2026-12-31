# Corner region: y in [0,yc], s=eps/y in [0,1/(K+1)], C in [1/2,1].
import sys, time
from mpmath import iv, mpf
iv.dps=30
Z=None
class AD:
    __slots__=('v','d')       # d = (d/dy, d/dC)
    def __init__(s,v,d=None):
        s.v=v if hasattr(v,'a') else iv.mpf(v)
        s.d=(iv.mpf(0),iv.mpf(0)) if d is None else d
    @staticmethod
    def c(o): return o if isinstance(o,AD) else AD(o)
    def __add__(s,o): o=AD.c(o); return AD(s.v+o.v,(s.d[0]+o.d[0],s.d[1]+o.d[1]))
    __radd__=__add__
    def __sub__(s,o): o=AD.c(o); return AD(s.v-o.v,(s.d[0]-o.d[0],s.d[1]-o.d[1]))
    def __rsub__(s,o): return AD.c(o)-s
    def __mul__(s,o): o=AD.c(o); return AD(s.v*o.v,(s.d[0]*o.v+s.v*o.d[0],s.d[1]*o.v+s.v*o.d[1]))
    __rmul__=__mul__
    def __truediv__(s,o):
        o=AD.c(o); q=s.v/o.v
        return AD(q,((s.d[0]-q*o.d[0])/o.v,(s.d[1]-q*o.d[1])/o.v))
    def __rtruediv__(s,o): return AD.c(o)/s
def sqrtAD(x): r=iv.sqrt(x.v); return AD(r,(x.d[0]/(2*r),x.d[1]/(2*r)))
def corner_all(Y,S,Cv):
    y=AD(Y,(iv.mpf(1),iv.mpf(0))); C=AD(Cv,(iv.mpf(0),iv.mpf(1))); a=1-C; s=AD(S); eps=y*s
    yr=lambda j: 1-j*s                       # y_i/y
    yi=lambda j: y*yr(j)
    def fy2(j,sign):                         # f_i / y^2 ; sign=+1 lower, -1 upper
        q=yr(j)*yr(j)*0.5-sign*yr(j)*s*0.5   # (y_i^2/2 - rho)/y^2
        A=C+a*yi(j)
        return q/(A+sqrtAD(A*A-2*a*q*y*y))
    fhi={j:fy2(j,-1) for j in range(5)}; flo={j:fy2(j,+1) for j in range(5)}
    etay_lo={j:yr(j)-2*y*fhi[j] for j in range(5)}      # eta_i / y
    etay_hi={j:yr(j)-2*y*flo[j] for j in range(5)}
    eta_lo={j:y*etay_lo[j] for j in range(5)}; eta_hi={j:y*etay_hi[j] for j in range(5)}
    g=lambda j,eta: C*(1-yi(j))/(C+a*eta)
    omg=lambda j,etay: y*(C*yr(j)+a*etay)/(C+a*y*etay)     # 1-g_i  (= y * ...)
    lamf=lambda j,etay: y*(C*yr(j)+a*etay)/(C*(2-yi(j))+a*y*etay)
    ghi={j:g(j,eta_lo[j]) for j in range(5)}; glo={j:g(j,eta_hi[j]) for j in range(5)}
    ehi={j:ghi[j] for j in range(1,5)}; elo={j:glo[j-1] for j in range(1,5)}
    dhi={j:(C+a*ghi[j]*ehi[j])/(C+a*eta_lo[j-1]) for j in range(1,4)}
    dlo={j:(C+a*glo[j]*elo[j])/(C+a*eta_hi[j-1]) for j in range(1,4)}
    lhi={j:lamf(j,etay_hi[j]) for j in range(3)}; llo={j:lamf(j,etay_lo[j]) for j in range(3)}
    inner=dlo[2]-lhi[2]*dhi[3]
    kap=(1+lhi[0])*(dhi[1]-llo[1]*inner)                     # L*kappa_k upper (valid if inner>=0)
    BE=(1+elo[1])*(1+elo[1])/(2-yi(1)-eta_lo[1])             # L*B^E lower
    G=BE-kap
    # F,Q normalised (value only)
    ome_y=(C*yr(1)+a*etay_lo[1])/(C+a*y*etay_lo[1])          # (1-e_{k-1})/y lower
    BF=(ome_y*ome_y)/(2*fhi[1])                               # L*B^F lower = ((1-e)/y)^2/(2 f/y^2)
    BQ=ome_y*(1+elo[1])/etay_hi[1]                            # L*B^Q lower
    return G, kap, inner, BF, BQ
def certify(yc, K, maxdepth=22):
    smax=mpf(1)/(K+1)
    stack=[((mpf(0),mpf(yc)),(mpf(0),smax),(mpf('0.5'),mpf(1)),0)]
    nE=nFQ=0; fails=[]
    while stack:
        (y0,y1),(s0,s1),(c0,c1),dep=stack.pop()
        Y=iv.mpf([y0,y1]); S=iv.mpf([s0,s1]); Cv=iv.mpf([c0,c1])
        G,kap,inner,BF,BQ=corner_all(Y,S,Cv)
        okinner = inner.v.a>=0
        # E: either G>=0 on box, or (y0==0 and G'>=0 on box: then G(y)>=G(0)=2-1/C>=0)
        if okinner and G.v.a>=0: okE=True
        elif okinner:
            # mean-value form about the corner (y0,c0): G(y,C) >= G(y0,c0) + (y-y0)*inf G_y + (C-c0)*inf G_C^-
            if y0==0:
                G00=2-1/iv.mpf(c0); in0ok=True                 # exact limit at y=0
            else:
                Gp,_,in0,_,_=corner_all(iv.mpf(y0),S,iv.mpf(c0)); G00=Gp.v; in0ok=in0.v.a>=0
            mv=G00.a + (y1-y0)*min(0,G.d[0].a) + (c1-c0)*min(0,G.d[1].a)
            okE = in0ok and mv>=0
        else: okE=False
        okFQ= okinner and (kap.v.b < BF.v.a) and (kap.v.b < BQ.v.a)
        if okE and okFQ: nE+=1; continue
        if dep>maxdepth: fails.append(((float(y0),float(y1)),(float(s0),float(s1)),(float(c0),float(c1)))); continue
        # split: prefer C near 1/2, then y, then s
        wy=(y1-y0)/yc; wc=(c1-c0)*2; ws=(s1-s0)/smax
        if wc>=wy and wc>=ws:
            m=(c0+c1)/2; stack+=[((y0,y1),(s0,s1),(c0,m),dep+1),((y0,y1),(s0,s1),(m,c1),dep+1)]
        elif wy>=ws:
            m=(y0+y1)/2; stack+=[((y0,m),(s0,s1),(c0,c1),dep+1),((m,y1),(s0,s1),(c0,c1),dep+1)]
        else:
            m=(s0+s1)/2; stack+=[((y0,y1),(s0,m),(c0,c1),dep+1),((y0,y1),(m,s1),(c0,c1),dep+1)]
    return nE,fails
if __name__=="__main__":
    yc=mpf(sys.argv[1]); K=int(sys.argv[2])
    # sanity at y=0
    G,kap,inner,BF,BQ=corner_all(iv.mpf(0),iv.mpf('0.01'),iv.mpf('0.6'))
    print("G(0)=",G.v," expected 2-1/C=",2-1/iv.mpf('0.6')," G_y(0)=",G.d[0]," G_C(0)=",G.d[1])
    t0=time.time(); n,f=certify(yc,K)
    print(f"corner certified boxes: {n}, failures: {len(f)}, {time.time()-t0:.0f}s"); print(f[:5])
