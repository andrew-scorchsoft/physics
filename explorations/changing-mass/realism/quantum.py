"""Quantum field on one web, D=2, m=rho=1. Commutator i*Delta, Delta=R^T-R, R retarded matrix; state = positive part (Sorkin-Johnston).
Two rules with the same average: mass inserted (G), mass in the kernel (K). Diamond of height T, 0 at the middle.
Observables: phi blurred over a blob of width w=1.5 (space) x .4 (time): A at t=-T/4, B at t=+T/4, M at t=0.
Prints, over webs: rms and median commutator |[A,B]|; vacuum spread W_MM, W_AA*W_BB; the bound Delta_AB^2 <= 4 W_AA W_BB;
and the same commutator in units of the vacuum spread (this can't exceed 1 in any state: it's the uncertainty principle)."""
import numpy as np
from scipy.linalg import eigh,solve_triangular
from scipy.special import eval_laguerre
rng=np.random.default_rng(21); mu=.5; w=1.5
def run(T):
    L=T/np.sqrt(2); N=rng.poisson(L*L); u=rng.random(N)*L; v=rng.random(N)*L; o=np.argsort(u+v); u=u[o]; v=v[o]
    t=(u+v)/2**.5-T/2; x=(u-v)/2**.5
    C=((u[:,None]<u[None])&(v[:,None]<v[None])).astype(np.float64)
    G=.5*solve_triangular(np.eye(N)+mu*C,C,lower=False,unit_diagonal=True)
    K=np.where(C>0,.5*eval_laguerre(np.rint(C@C).astype(int),mu),0)
    b=lambda t0:np.exp(-(t-t0)**2/2/.16-x*x/2/w**2)/(2*np.pi*w*.4)
    F=np.array([b(-T/4),b(T/4),b(0)]); out=[]
    for R in (G,K):
        D=R-R.T; e,X=eigh(1j*D,overwrite_a=True); p=e>0
        Y=(F@X[:,p]); W=(abs(Y)**2)@e[p]; d=F[0]@D@F[1]
        W1=(np.abs(X[:,p])**2@e[p])                       # single points
        assert d*d<=4*W[0]*W[1]*(1+1e-9)
        out+=[abs(d),W[2],np.sqrt(W[0]*W[1]),abs(d)/2/np.sqrt(W[0]*W[1]),np.median(W1[abs(t)<T/8])]
    return out
print("T webs rule | |[A,B]| rms median | W_MM median | sqrt(W_AA W_BB) rms median | |[A,B]|/2sqrt(WW) median, max | W at one point, median")
for T,n in ((12,200),(24,60),(36,24),(48,12),(60,6)):
    r=np.array([run(T) for _ in range(n)])
    for j,nm in ((0,"inserted"),(5,"kernel  ")):
        q=r[:,j:j+5]; R=lambda a:np.sqrt((a**2).mean())
        print(f"{T:3d} {n:4d} {nm} | {R(q[:,0]):9.4f} {np.median(q[:,0]):9.4f} | {np.median(q[:,1]):8.4f} | {R(q[:,2]):9.4f} {np.median(q[:,2]):9.4f} | {np.median(q[:,3]):.3f} {q[:,3].max():.3f} | {np.median(q[:,4]):.3f}",flush=True)
