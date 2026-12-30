"""Theorem 3: along a continuous family (charges, positions, h moving, Denef equations kept) Mcal can't change from positive to indefinite
while h stays on the BPS branch.  Walk from regular and from irregular starts; record the smallest eigenvalue (relative to the diagonal) seen."""
import numpy as np,sys,time
from core import *
from horizons import sample
from adversary import solve_h
def emin(Gs,h,X,gauge=True):
    M=Mcal(Gs,h,X); d=np.linalg.eigvalsh(M); return d.min()/np.abs(d).max(),np.linalg.eigvalsh(M)[0]
rng=np.random.default_rng(int(sys.argv[1])); n=int(sys.argv[2]); Tm=float(sys.argv[3]); t0=time.time(); runs=[0,0]; steps=[0,0]; cross=[0,0]; ext=[9,-9]; stop=0
while time.time()-t0<Tm:
    s=sample(rng,n,1.)
    if s is None: continue
    Gs,h,X=s; m=emin(Gs,h,X)[0]; pos=m>0
    if not pos and runs[1]>runs[0]: continue
    runs[1-pos]+=1; vG=[rng.normal(size=(2,2,2))*np.abs(G).max() for G in Gs]; vX=rng.normal(size=X.shape)*np.abs(X).max(); vh=rng.normal(size=(2,2,2))*np.abs(h).max()
    for it in range(3000):
        e=2e-3; 
        if it%100==0: vG=[rng.normal(size=(2,2,2))*np.abs(G).max() for G in Gs]; vX=rng.normal(size=X.shape)*np.abs(X).max(); vh=rng.normal(size=(2,2,2))*np.abs(h).max()
        G2=[G+e*v if np.linalg.eigvalsh(T(G+e*v,G+e*v)).min()>1e-4*np.abs(G).max()**2 else G for G,v in zip(Gs,vG)]; X2=X+e*vX; h2=solve_h(G2,h+e*vh,X2)
        w=np.linalg.eigvalsh(T(h2,h2)); 
        if w[0]<1e-5*w[1] or np.abs(h2-h).max()>.05*np.abs(h).max(): stop+=1; continue      # would leave the BPS branch, or a jump: refuse the step
        Gs,h,X=G2,h2,X2; m=emin(Gs,h,X)[0]; steps[1-pos]+=1; cross[1-pos]+=(m>0)!=pos
        ext=[min(ext[0],m),ext[1]] if pos else [ext[0],max(ext[1],m)]
        if (m>0)!=pos: break
print("n",n,"walks from (regular, irregular)",runs,"steps",steps,"sign changes",cross,"closest eigmin/eigmax to zero",ext,"refused",stop)
