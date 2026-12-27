"""Does the quiet field's vacuum settle as the region grows? 1+1, m=1, rho=1, mean W_xx mid-diamond.
K: (1/2)L_n (count noise and position noise). J: (1/2)J_0(m tau) on the same points (position noise only).
G is left out. Continuum: a massive vacuum should settle once mT>>1."""
import numpy as np
from scipy.linalg import eigh
from scipy.special import eval_laguerre,j0
rng=np.random.default_rng(11);mu=.5
def w(R,mid):
    e,X=eigh(1j*(R-R.T),overwrite_a=True);p=e>0
    return (np.abs(X[mid][:,p])**2@e[p]).mean()
print("  T runs   K mean  +-     J mean  +-")
for T,n in ((8,100),(16,40),(32,12),(48,5),(64,3),(80,2)):
    r=[]
    for _ in range(n):
        N=rng.poisson(T*T/2);L=T/2**.5;u=rng.random(N)*L;v=rng.random(N)*L
        du=u[None]-u[:,None];dv=v[None]-v[:,None];C=(du>0)&(dv>0);c=C.astype(np.float64)
        mid=(abs(u-L/2)<L/4)&(abs(v-L/2)<L/4)
        K=np.where(C,.5*eval_laguerre(np.rint(c@c).astype(int),mu),0)
        J=np.where(C,.5*j0(np.sqrt(np.clip(2*du*dv,0,None))),0)
        r.append((w(K,mid),w(J,mid)))
    r=np.array(r);s=r.std(0,ddof=1)/n**.5
    print(f"{T:3d} {n:4d}  {r[:,0].mean():.3f} {s[0]:.3f}   {r[:,1].mean():.3f} {s[1]:.3f}",flush=True)
