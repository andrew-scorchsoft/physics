import sys,numpy as np,time
from integ import *
seed=int(sys.argv[1]); T=float(sys.argv[2]); rng=np.random.default_rng(seed); t=time.time(); out=[]
while time.time()-t<T:
    O,w,ok=sample(1000,rng); ok=ok&(O[:,0,0].imag<2.5); W=w[ok]; O=O[ok]; y2=O[:,1,1].imag.copy(); y1=O[:,0,0].imag; c=np.minimum(y2,np.maximum(5.2-y1,y1))
    O[:,1,1]=O[:,1,1].real+1j*c; f=total(O)*y2/c
    out.append((1000,np.c_[W,f.real,f.imag,O[:,0,0].imag,y2,O[:,0,1].imag]))
np.savez('r%d.npz'%seed,n=sum(o[0] for o in out),d=np.concatenate([o[1] for o in out]))
