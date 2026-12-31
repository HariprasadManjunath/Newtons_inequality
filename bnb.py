import sys, time
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from engine import *
from mpmath import iv, mpf
K=int(sys.argv[1]) if len(sys.argv)>1 else 40
NMIN=151
def check_box(yb,sb,Cb,fn):
    eps=sb*yb
    eps=iv.mpf([eps.a, min(eps.b, mpf(1)/(NMIN+1))])
    try:
        r=fn(yb,eps,Cb)
    except (ZeroDivisionError, ValueError, AssertionError):
        return False
    return all(x<1 for x in r)
def run(fn, ybox, Cbox, maxboxes=200000, minw=1e-4):
    smax=mpf(1)/(K+1)
    stack=[(ybox,(mpf(0),smax),Cbox)]
    done=0; fails=[]
    while stack:
        (y0,y1),(s0,s1),(c0,c1)=stack.pop()
        # domain: eps=s*y <= 1/(NMIN+1)  -> s <= 1/((NMIN+1)y)
        s1=min(s1, mpf(1)/((NMIN+1)*y0)) if y0>0 else s1
        if s0>s1: continue
        if check_box(iv.mpf([y0,y1]),iv.mpf([s0,s1]),iv.mpf([c0,c1]),fn):
            done+=1; continue
        wy=(y1-y0)/max(y1,mpf('1e-9')); ws=(s1-s0)*(K+1); wc=(c1-c0)*2
        if max(y1-y0,(c1-c0))<minw:
            fails.append(((y0,y1),(s0,s1),(c0,c1))); 
            if len(fails)>50: break
            continue
        if wy>=ws and wy>=wc:
            m=(y0+y1)/2 if y0>0.05 else (y0+y1)/2
            stack+= [((y0,m),(s0,s1),(c0,c1)),((m,y1),(s0,s1),(c0,c1))]
        elif wc>=ws:
            m=(c0+c1)/2; stack+=[((y0,y1),(s0,s1),(c0,m)),((y0,y1),(s0,s1),(m,c1))]
        else:
            m=(s0+s1)/2; stack+=[((y0,y1),(s0,m),(c0,c1)),((y0,y1),(m,s1),(c0,c1))]
        if done+len(stack)>maxboxes: print("too many boxes"); break
    return done,fails
if __name__=="__main__":
    t0=time.time()
    ylo=mpf(sys.argv[2]) if len(sys.argv)>2 else mpf('0.05')
    done,fails=run(main_ratios,(ylo,mpf(1)),(mpf('0.5'),mpf(1)))
    print("certified boxes:",done,"failures:",len(fails),f"{time.time()-t0:.0f}s")
    for f in fails[:10]: print([ (float(a),float(b)) for a,b in f])
