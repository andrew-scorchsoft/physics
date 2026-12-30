"""Step missing from the 'closed timelike only' argument: where I4=0 the 4D metric is undefined. Checks the explicit lift
psi-dot + a.xdot = mu V^2 tau/(I4+delta), tau = sqrt(I4)|xdot| + eps, delta < 2 eps^2/|xdot|^2, is 5D timelike, uniformly as I4 -> 0. Random pointwise data."""
import numpy as np
rng=np.random.default_rng(7); N=10**6; mx=-np.inf
for _ in range(20):
    Z3V=np.exp(rng.normal(size=N)*2); V=rng.normal(size=N)*3; I4=Z3V*np.where(rng.random(N)<.2,0,10**rng.uniform(-12,0,N))
    ZV=np.exp(rng.normal(size=N)); Z=ZV/V; I4=I4*ZV**3/V**2/Z3V; Z3V=ZV**3/V**2      # Z^3 V = (ZV)^3/V^2
    mu=np.sqrt(np.maximum(Z3V-I4,0))/V; v=np.exp(rng.normal(size=N)); eps=10**rng.uniform(-6,0,N); dl=2*eps**2/v**2*rng.uniform(.01,.99,N)
    tau=np.sqrt(I4)*v+eps; ph=mu*V**2*tau/(I4+dl)
    ds2=-(tau+mu*ph)**2/Z**2+ZV*(ph**2/V**2+v**2) if False else I4/ZV**2*ph**2-2*mu/Z**2*tau*ph-tau**2/Z**2+ZV*v**2
    scale=I4/ZV**2*ph**2+2*np.abs(mu/Z**2*tau*ph)+tau**2/Z**2+ZV*v**2; mx=max(mx,(ds2/scale).max())
print("largest ds^2/scale (must be negative): %.3e"%mx)
# zero of I4 with Z_I V>0: S v=0 at a point, H v null; is H_+ invertible for every positive 2-plane?
F=np.array([[0,0,0,-1],[0,0,1,0],[0,1,0,0],[-1,0,0,0]])/2; worst=np.inf
for _ in range(20000):
    a=rng.normal(size=4); 
    if a@F@a<=0: continue
    b=rng.normal(size=4); b-=a*(a@F@b)/(a@F@a); q=b@F@b                      # make H2 = lam*a + null vector orthogonal to a
    B=np.linalg.svd((F@a)[None])[2][1:]; ev,U=np.linalg.eigh(B@F@B.T); c=rng.normal(size=3); k=ev>0
    c[k]*=np.sqrt(-(ev[~k]*c[~k]**2).sum()/(ev[k]*c[k]**2).sum()); H=np.stack([a,rng.normal()*a+(U@c)@B],1)
    Q=rng.normal(size=(4,2)); g=Q.T@F@Q
    if np.linalg.eigvalsh(g)[0]<.1: continue
    worst=min(worst,np.linalg.svd(np.linalg.inv(g)@Q.T@F@H)[1][1])
print("least singular value of H_+ at I4=0 (must be positive): %.3e"%worst)
