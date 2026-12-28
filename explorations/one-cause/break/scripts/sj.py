"""Quantise a massive field on 1+1 sprinklings of a causal diamond, m=1, rho=1.
G: mass by repeated insertion (G13's noisy field). K=(1/2)L_n(m^2/2rho): mass in the kernel (quiet field).
Same average. Commutator i*Delta = i*(R^T-R); state = positive part (Sorkin-Johnston).
W_xx averaged over the points within half the proper-time radius of the centre. Checks Delta^2 <= 4 W_xx W_yy."""
import numpy as np,sys
from scipy.linalg import eigh,solve_triangular
from scipy.special import eval_laguerre
rng=np.random.default_rng(7);mu=.5
def run(T):
    V=T*T/2;N=rng.poisson(V);L=T/np.sqrt(2)
    u=rng.random(N)*L;v=rng.random(N)*L;o=np.argsort(u+v);u=u[o];v=v[o]
    C=((u[:,None]<u[None])&(v[:,None]<v[None])).astype(np.float64)
    G=.5*solve_triangular(np.eye(N)+mu*C,C,lower=False,unit_diagonal=True)   # C(1+mu C)^-1 /2
    K=np.where(C>0,.5*eval_laguerre(np.rint(C@C).astype(int),mu),0)
    mid=(abs(u-L/2)<L/4)&(abs(v-L/2)<L/4);out=[]
    for R in (G,K):
        D=R-R.T
        w,X=eigh(1j*D,overwrite_a=True);p=w>0
        W=(np.abs(X[:,p])**2@w[p])
        assert (D**2<=4*np.outer(W,W)*(1+1e-8)+1e-10).all()
        out+=[W[mid].mean(),W.max()]
    return out
print("   T  runs |  G: median, rms of <W_xx> mid; median max |  K: same")
for T,n in ((8,60),(16,40),(24,24),(32,16),(40,10),(50,6),(60,4)):
    r=np.array([run(T) for _ in range(n)])
    q=lambda a:f"{np.median(a):9.3f} {np.sqrt((a**2).mean()):9.3f}"
    print(f"{T:4d} {n:4d}  | {q(r[:,0])}  {np.median(r[:,1]):9.3f} | {q(r[:,2])}  {np.median(r[:,3]):9.3f}",flush=True)
