"""Real webs, order only: is the spread of f what order4d.py says, and does a (strong) mass shift it as predicted?
A mass of GM/R=e at b=0.2 on the same flat candidate points: density by thinning, light delay added."""
import numpy as np
rng=np.random.default_rng(3); e,b,n0,runs=0.02,0.2,900,3000; m=np.array([b,0,0.])
lag=lambda p,q,D: np.log((p+q+D)/np.maximum(p+q-D,1e-300))
def web(e):
    # box |t|<1, |x|<1.1 with density up to M, thinned to 1+2e/r (cap at r=2e/(M-1): tiny region)
    M=1.5; vol=2*(4*np.pi/3)*1.1**3; N=rng.poisson(n0/(2*np.pi/3)*M*vol)
    x=rng.normal(size=(N,3)); r=1.1*rng.uniform(0,1,N)**(1/3); x*=(r/np.linalg.norm(x,axis=1))[:,None]; t=rng.uniform(-1,1,N); rm=np.linalg.norm(x-m,axis=1)
    k=(rng.uniform(0,M,N)<np.minimum(1+2*e/rm,M))&(np.abs(t)+r+2*e*lag(rm,b,r)<1); x,t,rm=x[k],t[k],rm[k]
    D=np.linalg.norm(x[:,None]-x[None],axis=2); dt=t[None]-t[:,None]
    C=((dt>D+2*e*lag(rm[:,None],rm[None],D))&(dt>0)).sum(); n=len(t); return C/(n*(n-1)/2),n
for s in (0.,e):
    f,n=np.array([web(s) for _ in range(runs)]).T
    print(f"e={s}: mean f {f.mean():.5f}+-{f.std()/runs**.5:.5f}, sd {f.std():.5f}, sqrt(4 zeta/N) {np.sqrt(4*.00999/n.mean()):.5f}, N {n.mean():.0f}",flush=True)
print("first-order prediction of the shift:",-0.0689*e)
