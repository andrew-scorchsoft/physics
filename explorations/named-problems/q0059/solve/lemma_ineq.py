"""Direct test of (P0): log|H(B)| <= c log(lam) + mu b - D(B), over random and hill-climbed patterns B (Prömel f(0) and free f(0))."""
import numpy as np, itertools
from math import comb,log
from lemma_check import setup,H
rng=np.random.default_rng(7)
def D(cnt,c,s):
    best=1e9
    for A in range(1<<c):
        keep=((1<<c)-1)&~A
        best=min(best,log(s)*bin(A).count('1')+sum(n for t,n in cnt.items() if bin(t&keep).count('1')!=1)/s)
    return best
def margin(cnt,z,f,c,s,ll,mu): # should be <=0
    return log(max(H(cnt,z,f,c),1e-300))-c*ll-mu*sum(cnt.values())+D(cnt,c,s)
def worst(be,c,s,mode,starts):
    z,f=setup(be,c,mode); h=lambda u:abs(sum(comb(u,t)*z**t*(f[min(t,4)]-1) for t in range(4))+(1+z)**u)
    mu=(log(h(s+1))-log(h(s-1)))/2; ll=max(log(max(h(u),1e-300))-mu*u for u in range(0,40*s)); W=-1e9;arg=None
    for st in range(starts):
        b=int(rng.integers(0,3*c*s)); k=rng.multinomial(b,rng.dirichlet(np.ones(1<<c)*[.1,.3,1][st%3])); cur={t:int(n) for t,n in enumerate(k) if n}
        v=margin(cur,z,f,c,s,ll,mu)
        for _ in range(60):
            cand=[]
            for t in range(1<<c):
                for q in {1,max(1,cur.get(t,0)//2)}:
                    for sg in (q,-q):
                        n=dict(cur); n[t]=n.get(t,0)+sg
                        if n[t]<0: continue
                        if n[t]==0: del n[t]
                        cand.append((margin(n,z,f,c,s,ll,mu),n))
                for u in range(1<<c):
                    if u!=t and cur.get(t,0):
                        n=dict(cur); n[t]-=1
                        if n[t]==0: del n[t]
                        n[u]=n.get(u,0)+1; cand.append((margin(n,z,f,c,s,ll,mu),n))
            m=max(cand,key=lambda x:x[0])
            if m[0]<=v+1e-12: break
            v,cur=m
        # clean equal patterns reach 0; record the worst among patterns with a wrong middle separately
        if v>W: W,arg=v,cur
    return W,arg
if __name__=="__main__":
    for c,ss,starts in ((1,(8,16,32),12),(2,(8,16,32),12),(3,(12,),6)):
        for s in ss:
            for be in (0.35,0.41,0.45,0.53):
                for mode in (0,1):
                    w,a=worst(be,c,s,mode,starts); print("c=%d s=%d beta/pi %.2f f0 mode %d worst margin %.4f at"%(c,s,be,mode,w),a,flush=True)
