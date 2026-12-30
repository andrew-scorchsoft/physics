import sys,time,pickle
from gen2 import *
seed=int(sys.argv[1]); rng=np.random.default_rng(seed); t0=time.time(); out=[]
while time.time()-t0<float(sys.argv[2]):
    n=int(rng.choice([3,3,3,4])); kind=rng.choice(['B','D','M']); mode=str(rng.choice(['gen','opt','scal'],p=[0,0,1.]))
    if n==2 and mode=='scal': mode='opt'
    s=sample2(rng,n,kind,mode)
    if s is None: continue
    typ,h,G,X=s; m,x=minmu(h,G,X)
    out.append((typ,mode,h,G,X,normM(Mmat(h,G,X,frames(G,typ))),m,x,abs(bubble(h,G,X)).max()/np.linalg.norm(h)))
pickle.dump(out,open(f'scal{seed}.pkl','wb'))
