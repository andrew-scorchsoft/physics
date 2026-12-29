"""Link 1, test K1a. Does the ORDER alone (no positions) see chance-free extra volume with noise 1/rho?
2D: the order fixes only the ranks in u and v (Theorem F). N points in the unit square with density 1+A h(u,v).
Statistic uses ranks only: S = sum h2(rank_u/N, rank_v/N)/sqrt(N int h2^2), h2 = h with row and column means removed.
Prediction for order-only information: shift of mean = A sqrt(N int h2^2). Additive h (a change of coordinates) should give 0.
4D: only the fraction of related pairs, in a causal diamond, with a bump of volume. Shift/sd should grow as sqrt(N)."""
import numpy as np
rng=np.random.default_rng(2)
def sample(N,h,A):
    out=np.empty((0,2))
    while len(out)<N:
        p=rng.random((2*N,2)); k=rng.random(2*N)*(1+A)<1+A*h(p[:,0],p[:,1]); out=np.vstack([out,p[k]])
    return out[:N]
hp=lambda u,v: np.cos(np.pi*u)*np.cos(np.pi*v)
ha=lambda u,v: (np.cos(np.pi*u)+np.cos(np.pi*v))/2
def stat(p,N):
    r=(np.argsort(np.argsort(p,0),0)+.5)/N
    return np.sum(hp(r[:,0],r[:,1]))/np.sqrt(N/4)
for N,A in ((500,.1),(4000,.05),(4000,.1)):
    for name,h in (("real curvature",hp),("coordinates only",ha)):
        a=[stat(sample(N,h,A),N) for _ in range(1500)]
        print(f"2D N={N} A={A} {name}: shift {np.mean(a):.3f}+-{np.std(a)/1500**.5:.3f}, sd {np.std(a):.3f}; full-information shift {A*np.sqrt(N/4) if name[0]=='r' else 0:.3f}")
def diamond(N,A):
    out=np.empty((0,4))
    while len(out)<N:
        q=rng.uniform(-1,1,(12*N,4)); r=np.sqrt((q[:,1:]**2).sum(1)); q=q[abs(q[:,0])+r<1]
        b=np.exp(-((q**2).sum(1))/.1); k=rng.random(len(q))*(1+A)<1+A*b; out=np.vstack([out,q[k]])
    return out[:N]
def frac(p):
    d=p[:,None]-p[None]; return np.mean(d[...,0]**2>(d[...,1:]**2).sum(-1))
for N in (100,400,1600):
    R=1500 if N<1000 else 250
    x=[frac(diamond(N,0)) for _ in range(R)]; y=[frac(diamond(N,1.)) for _ in range(R)]
    s=(np.mean(y)-np.mean(x))/np.std(x); 
    print(f"4D N={N}: related fraction {np.mean(x):.4f} -> {np.mean(y):.4f}; shift/sd={s:.2f}; divided by sqrt(N): {s/np.sqrt(N):.4f} (error {np.sqrt(2/R)/np.sqrt(N):.4f})")
