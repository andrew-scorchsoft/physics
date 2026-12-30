import sys,time,pickle
from gen import *
seed=int(sys.argv[1]); rng=np.random.default_rng(seed); t0=time.time(); out=[]
while time.time()-t0<float(sys.argv[2]):
    n=int(rng.integers(2,5)); kind=rng.choice(['B','D','M']); mode=rng.choice(['gen','opt','scal'],p=[.2,.55,.25])
    if n==2 and mode=='scal': mode='opt'
    s=sample(rng,n,kind,mode)
    if s is None: continue
    typ,h,G,X=s
    l=lam(h,G,X,frames(G,typ)); r,x=minrho(h,G,X)
    b=(np.sqrt(I4(h))+0)**2; m2=None
    if l>0:
        q,y=minrho(h,G,X,which=1); m2=(q-b)/b
    out.append((typ,mode,h,G,X,l,r,x,m2,abs(bubble(h,G,X)).max()))
pickle.dump(out,open(f'out{seed}.pkl','wb'))
