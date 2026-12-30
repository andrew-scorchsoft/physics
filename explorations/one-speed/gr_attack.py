"""Referee attack on cosh(E/2)cos(k/2)<=1 (D269). Own code; nothing imported from g*_*.py.
u=2-2cos k in [0,4]; a level is u0=-w, w=4 sinh^2(E/2)>=0 when the transfer eigenvalue is in (0,1].
Family A: K(u0,u1)=M+A0 u0+A1 u1-X u0 u1, N x N complex Hermitian, not commuting.
 Positive along time iff M+A1u1>=0 and A0-X u1>=0 on [0,4]: true if M,A0,A1>=0, A0-4X>=0, A1-4X>=0.
 (Hermitian complex = nonzero transverse momentum.)  Same along x.
R1 = |dE/dk| sin(k/2)/sinh(E/2)  (every level, massive too)   claim <=1
R2 = tanh(E/4)/(c0 tan(k/4))     (levels with E~c0 k)          claim <=1
"""
import numpy as np, scipy.linalg as sl, time
rng=np.random.default_rng(269); t0=time.time()
def psd(N,r=None):
    r=r or N; B=rng.normal(size=(N,r))+1j*rng.normal(size=(N,r)); return B@B.conj().T/N
def model(N,massless,tight):
    X=psd(N,rng.integers(1,N+1))*rng.choice([1,1,1,-1])
    base=4*X if X.trace().real>0 else 0*X
    A0=base+tight*psd(N,rng.integers(1,N+1))+1e-9*np.eye(N); A1=base+tight*psd(N,rng.integers(1,N+1))+1e-9*np.eye(N)
    M=psd(N,N-1)*10**rng.uniform(-2,1) if N>1 and massless else (0*X if massless else psd(N)*10**rng.uniform(-2,1))
    return M,A0,A1,X
def levels(m,u):
    M,A0,A1,X=m; w,V=sl.eigh(M+A1*u,A0-X*u+0j)
    dw=np.array([(V[:,i].conj()@(A1+w[i]*X)@V[:,i]).real for i in range(len(w))])  # Hellmann-Feynman
    return w,dw
r1=r2=0; n1=n2=0; wmin=1
for it in range(12000):
    N=int(rng.integers(1,6)); ml=rng.random()<.6; m=model(N,ml,10**rng.uniform(-4,1))
    ks=rng.uniform(.05,3.1,6)
    c0=None
    if ml:
        e=1e-4; w,_=levels(m,e*e); wmin=min(wmin,w[0]); c0=np.sqrt(max(w[0],0))/e
        w2,_=levels(m,e*e/4)
        if not(abs(w2[0]*4/max(w[0],1e-300)-1)<1e-3) or c0<1e-2: c0=None
    for k in ks:
        u=4*np.sin(k/2)**2; w,dw=levels(m,u)
        for i in range(N):
            if w[i]<1e-7 or w[i]>1e7: continue
            s=np.sqrt(w[i])/2; E=2*np.arcsinh(s); dE=abs(dw[i])*np.sin(k)*2/(2*np.sinh(E))
            r1=max(r1,dE*np.sin(k/2)/np.sinh(E/2)); n1+=1
        if c0 and 1e-7<w[0]<1e7:
            E=2*np.arcsinh(np.sqrt(w[0])/2); r2=max(r2,np.tanh(E/4)/(c0*np.tan(k/4))); n2+=1
print("A  matrices N=1..5: max R1=%.7f (%d levels)  max R2=%.7f (%d levels)"%(r1,n1,r2,n2),"%.0fs"%(time.time()-t0))

# Family B: scalar polynomials of degree 2 in each variable, NOT built to be positive; keep those whose
# roots pass the test on a grid, then hill-climb R2 at k=1..2.8.
g=(1-np.cos(np.linspace(0,np.pi,41)))*2
def ok(c,axis):
    P=c if axis==0 else c.T
    a2,a1,a0=[P[j,0]+P[j,1]*g+P[j,2]*g*g for j in (2,1,0)]
    # all roots u0<=0 real: coefficients one sign, discriminant>=0
    return (a2>=0).all() and (a1>=0).all() and (a0>=-1e-13).all() and (a1*a1-4*a2*a0>=-1e-12).all() and (a1>1e-9).all()
def R2(c,k):
    u=4*np.sin(k/2)**2; a=[c[j,0]+c[j,1]*u+c[j,2]*u*u for j in range(3)]
    d=np.sqrt(max(a[1]**2-4*a[2]*a[0],0)); w=2*a[0]/(a[1]+d) # smaller root
    if a[1]+d<1e-9: return 0
    c0=np.sqrt(c[0,1]/c[1,0]); E=2*np.arcsinh(np.sqrt(max(w,0))/2); return np.tanh(E/4)/(c0*np.tan(k/4))
for free in ("both","time only"):
    best=0
    for s in range(40):
        k=rng.uniform(1,2.8); c=np.zeros((3,3)); c[1,0]=1; c[0,1]=1; cur=R2(c,k); st=.1
        for it in range(2500):
            d=c+st*rng.normal(size=(3,3))*(rng.random((3,3))<.5); d[0,0]=0
            if d[1,0]<.05 or d[0,1]<.05: continue
            if ok(d,0) and (free!="both" or ok(d,1)):
                v=R2(d,k)
                if v>cur: c,cur=d,v; st*=1.3; continue
            st=max(st*.985,1e-5)
        best=max(best,cur)
    print("B  climbed degree-(2,2) polynomials, positivity %-9s: max R2=%.6f"%(free,best),"%.0fs"%(time.time()-t0))

# C: eigenvalues real but not positive. U=2-2cos 2p, K=1-prod(1-U/4)=1-cos^2 p0 cos^2 p1: levels cosh E cos k=1.
k=1.0; E=np.arccosh(1/np.cos(k)); print("C  negative eigenvalues allowed: tanh(E/4)/tan(k/4)=%.4f (breaks), tanh(E/2)/tan(k/2)=%.6f"%(np.tanh(E/4)/np.tan(k/4),np.tanh(E/2)/np.tan(k/2)))
# D: extremal kernel exactly at t=1
import itertools
P=lambda u0,u1:4*(1-(1-u0/4)*(1-u1/4))
k=np.linspace(.1,3.1,7); u=4*np.sin(k/2)**2; w=u/(1-u/4); E=2*np.arcsinh(np.sqrt(w)/2)
print("D  t=1 kernel: |P(-w,u)| max %.1e, tanh(E/4)/tan(k/4) in [%.12f,%.12f]"%(abs(P(-w,u)).max(),(np.tanh(E/4)/np.tan(k/4)).min(),(np.tanh(E/4)/np.tan(k/4)).max()))
# E: position-space check of t=1: 2D torus L, transfer moments G(t,k) from FFT, Hankel matrices >=0 in t.
L=64; p=2*np.pi*np.arange(L)/L; u=2-2*np.cos(p); G=1/(P(u[:,None],u[None,:])+1e-3); Gt=np.fft.ifft(G,axis=0).real
h=min(np.linalg.eigvalsh(np.array([[Gt[a+b+s,j] for a in range(6)] for b in range(6)]))[0]/Gt[0,j] for j in range(L) for s in (0,1))
print("E  t=1 kernel + small mass, L=64: lowest Hankel eigenvalue (site and link)/G(0) = %.1e"%h,"%.0fs"%(time.time()-t0))
