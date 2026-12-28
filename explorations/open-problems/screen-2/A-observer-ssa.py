"""Q0986. Finite strong subadditivity of the de Sitter observer entropy of 2508.14478.
S(D) = log sin D - log[ sinh((pi-D)mu) + N sinh(D mu) ]   (integrates its eq 3.89; units of the prefactor)
Points on the stretched horizon at angle alpha; cos D = embedding product (their eq 3.112 geometry).
SSA: S(13)+S(24)-S(23)-S(14) >= 0 for four points in order around the circle, every pair joined by a
real bulk geodesic (bulk-spacelike) and longer than the cutoff Deps."""
import numpy as np
rng=np.random.default_rng(1)
def S(D,mu,N): return np.log(np.sin(D))-np.log(np.sinh((np.pi-D)*mu)+N*np.sinh(D*mu))
def cosD(t1,p1,t2,p2,a): return np.cos(a)**2*np.cosh(t1-t2)+np.sin(a)**2*np.cos(p1-p2)
def ncrt(a,mu):
    t=np.tan(2*a);d=mu*t*np.cosh(2*a*mu)-np.sinh(2*a*mu)
    return (np.sinh((np.pi-2*a)*mu)+mu*t*np.cosh((np.pi-2*a)*mu))/d
def scan(a,mu,N,Deps=0.05,n=2_000_000,maxphi=np.pi,boost=1.0):
    span=rng.uniform(0,maxphi,n); u=np.sort(rng.uniform(0,1,(n,2)),1)
    ph=np.stack([0*span,u[:,0]*span,u[:,1]*span,span],1)
    # times drawn up to bulk-null along each step
    dt=np.empty((n,3))
    for i in range(3):
        c=(1-np.sin(a)**2*np.cos(ph[:,i+1]-ph[:,i]))/np.cos(a)**2
        dt[:,i]=np.arccosh(np.maximum(c,1))*rng.uniform(-1,1,n)*boost
    # push half the sample close to null
    if boost: 
        m=rng.random(n)<.5; dt[m]=np.sign(dt[m])*np.abs(dt[m])**.2*np.where(np.abs(dt[m])<1,1,1) if False else dt[m]
    t=np.concatenate([np.zeros((n,1)),np.cumsum(dt,1)],1)
    ok=np.ones(n,bool);D={}
    for i in range(4):
        for j in range(i+1,4):
            c=cosD(t[:,i],ph[:,i],t[:,j],ph[:,j],a); ok&=(c<np.cos(Deps))&(c>-1); D[i,j]=np.arccos(np.clip(c,-1,1))
    f=np.full(n,np.inf); q=lambda i,j:S(D[i,j][ok],mu,N)
    f[ok]=q(0,2)+q(1,3)-q(1,2)-q(0,3)
    k=f.argmin(); return ok.sum(),(f<-1e-9).sum(),f[k],ph[k],t[k]
if __name__=="__main__":
    print("alpha mu  cosh(pi mu)  Ncrt(static max) | N used | valid, static viol | valid, boosted viol, min")
    for a in (.15,.3,.5,.7,.9,1.2):
        for mu in (.05,.3,1.):
            lo,hi=np.cosh(np.pi*mu),ncrt(a,mu)
            if a>np.pi/4: Ns=[lo]
            elif hi>lo: Ns=[lo,(lo*hi)**.5,hi]
            else: Ns=[lo]
            for N in Ns:
                s=scan(a,mu,N,boost=0.,n=200000,maxphi=2*np.pi); b=scan(a,mu,N,n=600000); 
                print(f"{a:.2f} {mu:.2f} {lo:9.3f} {hi:9.3f} | {N:9.3f} | {s[0]} {s[1]} | {b[0]} {b[1]} {b[2]:.3g} phi={np.round(b[3],3)} t={np.round(b[4],3)}",flush=True)
