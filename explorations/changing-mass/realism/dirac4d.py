"""Spin-1/2 toy in D=4, rho=1. Hop from z to x: K(tau^2) * (t + sigma.r) between Weyl halves, K = 2 dG0/d(tau^2),
G0 = c S^2 exp(-b S^2), S=tau^2, b=pi/24: the shape of the chance that exactly one point lies between.
c is fixed by Int G0 dS = 1/(2 pi), so G0 averages to the massless retarded wave. G0 must vanish at S=0:
a first version used the link hop, whose step at the cone adds a delta function; leaving that out made the AVERAGE unstable. Mass inserted as -i m/rho at each point.
Homogeneous source switched on at t=0: psi(x) = J + (-i m) sum_z hop(z,x) psi(z), J=(chi,chi), both spins averaged, so
the mean square obeys a one-dimensional equation exactly: S = |mean|^2 + m^2 Int q(t-t') S(t') dt'. Nothing is fitted."""
import numpy as np
rng=np.random.default_rng(8); b0=np.pi/24; c0=4*b0**1.5/(2*np.pi*np.pi**.5)
K=lambda s:4*c0*(s-b0*s**3)*np.exp(-b0*s*s)
z=np.linspace(0,12,200001); I=(K(z)**2).sum()*(z[1]-z[0]); C=(24*np.pi*I)**.25
print('leading mean-square rate s = %.4f sqrt(m/l); rms %.4f'%(C,C/2))
def theory(m,ts,h=.01):
    n=int(max(ts)/h)+2; t=np.arange(n)*h; p=np.zeros(n); q=np.zeros(n)
    for i in range(1,n):
        w=np.linspace(0,min(t[i]**2,14.),6001); r=np.sqrt(np.clip(t[i]**2-w,0,None)); d=w[1]-w[0]
        f=4*np.pi*r*K(w)/2; g=4*np.pi*r*K(w)**2*(t[i]**2+r*r)/2        # r dr = dw/2
        p[i]=t[i]*(f.sum()-.5*(f[0]+f[-1]))*d; q[i]=(g.sum()-.5*(g[0]+g[-1]))*d
    psi=np.ones(n,complex); S=np.ones(n)
    for i in range(1,n):
        psi[i]=1-1j*m*h*(p[i:0:-1]@psi[:i]-.5*p[i]*psi[0])
    mm=abs(psi)**2
    for i in range(1,n): S[i]=mm[i]+m*m*h*(q[i:0:-1]@S[:i]-.5*q[i]*S[0])
    return np.interp(ts,t,mm),np.interp(ts,t,S)
def run(m,T,bins):
    B=2*T; N=rng.poisson(T*B**3); t=np.sort(rng.random(N)*T); x=rng.random((N,3))*B
    P=np.ones((2,N,2),complex)            # chirality, point, spin ; J = spin-up in both
    P[:,:,1]=0; J=np.array([1,0],complex); k=-1j*m
    for i in range(1,N):
        d=x[i]-x[:i]; d-=B*np.rint(d/B); dt=t[i]-t[:i]; s=dt*dt-(d*d).sum(1); j=np.nonzero((s>0)&(s<14))[0]
        if len(j)==0: continue
        w=K(s[j]); d=d[j]; dt=dt[j]
        for c,sg in ((0,1),(1,-1)):       # hop into chirality c from the other one, t + sg sigma.r
            u=P[1-c,j,0]; v=P[1-c,j,1]
            P[c,i,0]=J[0]+k*(w*((dt+sg*d[:,2])*u+sg*(d[:,0]-1j*d[:,1])*v)).sum()
            P[c,i,1]=J[1]+k*(w*(sg*(d[:,0]+1j*d[:,1])*u+(dt-sg*d[:,2])*v)).sum()
    S=(abs(P)**2).sum(2).mean(0); amp=S
    return [S[(t>b-.25)&(t<b+.25)].mean() for b in bins],[np.median(S[(t>b-.25)&(t<b+.25)]) for b in bins]
for m,T,n in ((.3,7,3),(1,7,3),(3,6,3)):
    bins=np.arange(1.5,T-.2,1.); mm,S=theory(m,bins); r=[run(m,T,bins) for _ in range(n)]
    A=np.array([q[0] for q in r]); M=np.array([q[1] for q in r])
    ts=np.array([25.,30.]); _,L=theory(m,ts,.02); 
    print(f"m l={m}: late rate of the mean square from the equation {np.log(L[1]/L[0])/5:.3f}, leading formula C sqrt(m) = {C*m**.5:.3f}")
    for i,b in enumerate(bins): print(f"   t={b:.1f}  |mean|^2 {mm[i]:9.3f}  mean square: theory {S[i]:9.3f}  webs {A[:,i].mean():9.3f} +- {A[:,i].std(ddof=1)/n**.5:.3f}  median {np.median(M[:,i]):9.3f}",flush=True)
print("\nLate rates from the equation (mean square; and the average field squared on its own), against C sqrt(m):")
for m,T in ((.3,40),(.1,60),(.03,100)):
    ts=np.array([.7*T,.85*T,T]); mm,S=theory(m,ts,T/8000)
    print(f"   m l={m}: mean square {np.log(S[2]/S[0])/(ts[2]-ts[0]):.4f}  (C sqrt m = {C*m**.5:.4f});  |mean|^2 {mm[0]:.3g} -> {mm[1]:.3g} -> {mm[2]:.3g},  mean square {S[0]:.3g} -> {S[2]:.3g}",flush=True)
