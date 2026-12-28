"""Referee 3. Small checks: algebra and covariance of the Theorem 3(a) state and the mended state; nested regions; Theorem 4 bounds for smeared fields."""
import numpy as np
from math import pi,sqrt
from mended import *
rng=np.random.default_rng(8)
def st(e,p,a,k=1.):
    q=(e[:,None]-e[None])**2-((p[:,None]-p[None])**2).sum(2); C=(q>0)&(e[:,None]>e[None]); L=k*links(C); D=L-L.T; Lp=-L.T
    n=len(e); B=np.eye(n)+.5j*Lp/a; W=a*B@B.conj().T; c=cholesky(2*W.real,lower=True); J=solve_triangular(c,solve_triangular(c,D,lower=True).T,lower=True).T
    return W,c@pos((J-J.T)/2)@c.T,D
for d in (1,3):
    n=250; e=np.exp(rng.uniform(0,1.6,n)); p=rng.uniform(-2.5,2.5,(n,d)); W,W1,D=st(e,p,.7)
    lam=np.exp(-.63); r=np.linalg.qr(rng.normal(size=(d,d)))[0]; o=rng.permutation(n); V,V1,_=st((lam*e)[o],(lam*(p@r)+3.3)[o],.7); u=np.ix_(o,o)
    print(f"D={d+1}: commutator error {abs(W-W.T-1j*D).max():.1e}, {abs(W1-W1.T-1j*D).max():.1e}; least eigenvalue {np.linalg.eigvalsh(W)[0]:.1e}, {np.linalg.eigvalsh(W1)[0]:.1e}; change under de Sitter time step+rotation+shift {abs(V-W[u]).max():.1e}, {abs(V1-W1[u]).max():.1e}")
    rel=D!=0; q=(e[:,None]-e[None])**2-((p[:,None]-p[None])**2).sum(2)
    print(f"   Theorem 3 state: largest |Re W| over causally related pairs {abs(W.real[(q>0)&~np.eye(n,dtype=bool)]).max():.1e}; mended state never larger on the diagonal: {(np.diag(W1).real<=np.diag(W).real+1e-9).all()}; rank of mended {np.linalg.matrix_rank(W1,tol=1e-7)} = half rank of Delta {np.linalg.matrix_rank(D)/2}")
print("Nested regions, rho=9 D=4, 20 points nearest the middle: mean W(x,x), mended / SJ")
e,p=patch(9,.8,9,4.5,np.random.default_rng(2)); r=np.linalg.norm(p,axis=1); c=np.argsort(r+3*abs(np.log(e/2)))[:20]
for f in (1.5,2.5,3.5,4.5):
    s=np.flatnonzero((r<f)|np.isin(np.arange(len(e)),c)); i=np.flatnonzero(np.isin(s,c)); Z,R,W1,D=states(e[s],p[s],9,.408); print(f"  r<{f} N={len(s)}: {np.diag(W1)[i].mean():.4f} / {np.diag(pos(D).real)[i].mean():.4f}")
