"""Plain CMA-ES (minimiser) used by search.py and radii.py."""
import numpy as np
def cma(f,x0,sig,iters,rng):
    n=len(x0); lam=4+int(3*np.log(n))*2; mu=lam//2; w=np.log(mu+.5)-np.log(np.arange(1,mu+1)); w/=w.sum(); me=1/(w**2).sum()
    cc=4/(n+4); cs=(me+2)/(n+me+5); c1=2/((n+1.3)**2+me); cm=min(1-c1,2*(me-2+1/me)/((n+2)**2+me)); ds=1+cs+2*max(0,np.sqrt((me-1)/(n+1))-1)
    m=x0.copy(); C=np.eye(n); pc=np.zeros(n); ps=np.zeros(n); chi=np.sqrt(n)*(1-1/(4*n)+1/(21*n*n)); best=(1e99,None)
    for t in range(iters):
        if t%5==0: d,B=np.linalg.eigh((C+C.T)/2); d=np.sqrt(np.maximum(d,1e-16))
        z=rng.standard_normal((lam,n)); y=(z*d)@B.T; X=m+sig*y; F=np.array([f(x) for x in X]); o=np.argsort(F)
        if F[o[0]]<best[0]: best=(F[o[0]],X[o[0]].copy())
        yw=w@y[o[:mu]]; m=m+sig*yw; ps=(1-cs)*ps+np.sqrt(cs*(2-cs)*me)*(B@((B.T@yw)/d)); hs=np.linalg.norm(ps)/np.sqrt(1-(1-cs)**(2*t+2))<(1.4+2/(n+1))*chi
        pc=(1-cc)*pc+hs*np.sqrt(cc*(2-cc)*me)*yw; C=(1-c1-cm)*C+c1*np.outer(pc,pc)+cm*(y[o[:mu]].T*w)@y[o[:mu]]; sig*=np.exp(cs/ds*(np.linalg.norm(ps)/chi-1))
        if sig<1e-9: break
    return best
