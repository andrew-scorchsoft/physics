"""4D massless links: which eigenmodes carry W_xx? Split at lam=2*rms (edge of a random-matrix bulk). For each class: share of sum(lam),
and mean 'smoothness' = fraction of |v|^2 captured by projecting on a basis of low-degree polynomials times nothing (degree<=5 in t,x,y,z)."""
from glow import *; from itertools import product
P=[p for p in product(range(6),repeat=4) if sum(p)<=5]
for N in (500,1000,2000,3500):
    X,T=diamond(4,N,np.random.default_rng(N)); D=KA(upper(X,4),4,0.); D=D.T-D; w,Q=np.linalg.eigh(D.T@D); lam=np.sqrt(np.clip(w,0,None)); rms=np.sqrt((lam**2).mean())
    B=np.stack([np.prod((2*X/T)**np.array(p),axis=1) for p in P],1); B,_=np.linalg.qr(B); s=((B.T@Q)**2).sum(0); hi=lam>2*rms
    print("N",N,"rms lam %.3f lammax %.2f"%(rms,lam[-1]),"modes above edge: %d (%.3f of all), share of W trace %.3f, smoothness %.2f | bulk smoothness %.3f, random vector would give %.3f"%(hi.sum(),hi.mean(),lam[hi].sum()/lam.sum(),s[hi].mean(),s[~hi].mean(),len(P)/len(X)),"| bulk only: W_xx %.4f of %.4f"%(lam[~hi].sum()/2/len(X),lam.sum()/2/len(X)),flush=True)
