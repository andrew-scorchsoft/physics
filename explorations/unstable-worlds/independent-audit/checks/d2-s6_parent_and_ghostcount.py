# (i) parent AdS5 with a static cutoff r_c in global coords: regular omega=0, S^3-symmetric mode F(D+/2,D-/2;2;-sinh^2 r); Dirichlet threshold
import mpmath as mp, numpy as np
from scipy.linalg import eigh
for m in (-4.45,-5.955,-6.25,-6.77,-7.20):
    nu=mp.sqrt(-4-m); f=lambda r: mp.re(mp.hyp2f1(1+1j*nu/2,1-1j*nu/2,2,-mp.sinh(r)**2))
    r=mp.mpf('.2')
    while f(r+.05)>0: r+=.05
    r0=mp.findroot(f,(r,r+.05),solver='anderson'); print(f'm2={m}: parent unstable for any passive cutoff at r_c > {float(r0):.4f}  (sinh r_c = {float(mp.sinh(r0)):.2f}; pi/nu={float(mp.pi/nu):.4f})')
# (ii) ghost-count lemma: K has N-dim negative subspace on which W>0; W has kappa<N negative squares => K v=mu W v has mu<0.
rng=np.random.default_rng(0); bad=0
from scipy.linalg import eig
for t in range(2000):
    n=12; N=3; kap=rng.integers(0,3); k=rng.normal(size=(n,n))*10**rng.uniform(-1,1.5); K=(k+k.T)/2
    K[:N,:N]=-np.diag(rng.uniform(.5,2,N)); K[N:n-kap,N:n-kap]+=np.eye(n-kap-N)*10**rng.uniform(0,3)
    W=np.diag([1.]*(n-kap)+list(-10**rng.uniform(-2,2,kap)))
    ev=eig(K,W,right=False); bad+= not np.any((abs(ev.imag)<1e-8)&(ev.real<0))
print('ghost-count lemma, kappa<=2 ghosts vs N=3 trapped negative modes: violations',bad,'of 2000')
