"""Rung 3, statistics only. Squeeze the link states of all observers into D dimensions with a random map.
A. worst error of pairwise overlaps against D (the overlaps should be K(r)=r/sinh r).
B. best unitary boost (0.6c) on the squeezed states: average overlap S reached. 1 = perfect, 0 = useless."""
import numpy as np
rng=np.random.default_rng(5)
def ball(N,h):      # uniform in the hyperbolic ball, 3-D
    r=np.linspace(0,h,20001); c=np.sinh(2*r)-2*r; r=np.interp(rng.random(N),c/c[-1],r)
    n=rng.standard_normal((N,3)); n/=np.linalg.norm(n,axis=1)[:,None]
    return np.c_[np.cosh(r),np.sinh(r)[:,None]*n]
def fib(M):
    i=np.arange(M)+.5; z=1-2*i/M; p=np.pi*(1+5**.5)*i; s=np.sqrt(1-z*z); return np.c_[s*np.cos(p),s*np.sin(p),z]
def states(u,n):    # psi_u(n)=1/(u.n), real, unit norm on the sphere; rows
    return (1/(u[:,:1]-u[:,1:]@n.T)/np.sqrt(len(n))).astype(np.float32)
eta=np.diag([1.,-1,-1,-1])
K=lambda c:np.where(c>1+1e-6,np.arccosh(np.maximum(c,1))/np.sqrt(np.maximum(c*c-1,1e-30)),1)
b=np.log(2); L=np.eye(4); L[0,0]=L[3,3]=np.cosh(b); L[0,3]=L[3,0]=np.sinh(b)
for h,M,N in ((2,3000,3000),(3,8000,6000)):
    n=fib(M); u=ball(N,h); X=states(u,n); gX=states(u@L.T,n); Kt=K(u@eta@u.T); iu=np.triu_indices(N,1)
    print(f"h={h} e^2h={np.exp(2*h):.0f}: quadrature error of exact overlaps {np.abs(X@X.T-Kt)[iu].max():.1e}")
    for D in (25,50,100,200,400,800,1600):
        g=rng.standard_normal((M,D)).astype(np.float32)/np.sqrt(D); Y=X@g; gY=gX@g
        Y/=np.linalg.norm(Y,axis=1)[:,None]; gY/=np.linalg.norm(gY,axis=1)[:,None]
        er=np.abs(Y@Y.T-Kt)[iu]; S=np.linalg.norm(gY.T@Y/N,'nuc')
        print(f"   D={D:5d}: overlap error rms {np.sqrt((er**2).mean()):.3f} worst of {len(er)} pairs {er.max():.3f}  sqrt(4 ln N/D)={np.sqrt(4*np.log(N)/D):.3f};  best boost S={S:.3f}")
print("full-size check: keep the top D principal directions instead (h=3): best boost S, share of weight kept")
ev,U=np.linalg.eigh(X.T@X/N); 
for D in (25,100,400,800):
    P=U[:,-D:]; print(f"   D={D}: S={np.linalg.norm((gX@P).T@(X@P)/N,'nuc'):.3f} kept {ev[-D:].sum():.3f}")
print("h=4, e^2h=2981, 60000 sphere points, 40000 observers, in batches")
h,M,N,Dm=4,60000,40000,1600
n=fib(M); u=ball(N,h); g=rng.standard_normal((M,Dm)).astype(np.float32); Y=np.empty((N,Dm),np.float32); gY=Y.copy()
for i in range(0,N,2000):
    Y[i:i+2000]=states(u[i:i+2000],n)@g; gY[i:i+2000]=states(u[i:i+2000]@L.T,n)@g
Kt=K(u[:6000]@eta@u[:6000].T); iu=np.triu_indices(6000,1)
for D in (25,50,100,200,400,800,1600):
    A=Y[:,:D]/np.linalg.norm(Y[:,:D],axis=1)[:,None]; B=gY[:,:D]/np.linalg.norm(gY[:,:D],axis=1)[:,None]
    er=np.abs(A[:6000]@A[:6000].T-Kt)[iu]
    print(f"   D={D:5d} D/e^2h={D*np.exp(-2*h):.3f}: overlap error rms {np.sqrt((er**2).mean()):.3f} worst {er.max():.3f};  best boost S={np.linalg.norm(B.T@A/N,'nuc'):.3f}")
