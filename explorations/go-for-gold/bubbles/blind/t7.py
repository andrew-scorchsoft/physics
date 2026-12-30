# bisect every sign change of lam along continuous deformation paths; what is hit at lam=0?
import sys,time
src=open('t6.py').read().split("while time.time()")[0]; exec(src)
def okk(typ,h,G):
    t=T(h,h); a=np.linalg.det(t)/np.linalg.norm(h)**4 if t[0,0]>0 else -1
    b=min([I4(g)/np.linalg.norm(g)**4 if T(g,g)[0,0]>0 else -1 for g,q in zip(G,typ) if q=='B'] or [1]); return a,b
class R: # frozen noise
    def __init__(s,seed): s.r=np.random.default_rng(seed)
    def normal(s,size=None): return s.r.normal(size=size)
from collections import Counter
C=Counter(); ex=[];near=[]
while time.time()-t0<float(sys.argv[2]):
    n=int(rng.integers(2,5)); s=sample2(rng,n,rng.choice(['B','D','M']),'opt')
    if s is None: continue
    typ,h,G,X=s
    if L(*s)<=0: continue
    for q in range(40):
        sd=int(rng.integers(1<<40)); st=rng.choice([.03,.1,.3,1.])
        P=lambda t: move(typ,h,G,X,st*t,R(sd))
        ts=np.linspace(0,1,41); pre=0; hit=None
        for t in ts[1:]:
            y=P(t); a,b=okk(typ,*y[:2])
            if min(a,b)<=0: hit='wall'; break
            if L(typ,*y)<=0: hit='cross'; break
            pre=t
        if hit is None: C['stays M>0, valid']+=1; continue
        lo,hi=pre,t
        for k in range(60):
            m=(lo+hi)/2; y=P(m); bad=min(okk(typ,*y[:2]))<=0 or L(typ,*y)<=0
            lo,hi=(lo,m) if bad else (m,hi)
        y=P(lo); a,b=okk(typ,*y[:2]); l=L(typ,*y); dd=np.linalg.norm(y[2][:,None]-y[2][None],axis=-1); dd=dd[dd>0].min()/np.linalg.norm(X[0]-X[1])
        r='I4(h)->0' if a<1e-9 else 'I4(Ga)->0' if b<1e-9 else 'collision' if dd<1e-6 else 'COUNTEREXAMPLE?' if abs(l)<1e-9 else 'jump?'
        C[r]+=1; near.append((l,a,b,dd,r,typ))
        if r[-1]=='?': ex.append((l,a,b,dd,typ))
print(sys.argv[1],dict(C)); print([e for e in ex[:6]])
