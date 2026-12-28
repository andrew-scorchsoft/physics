"""Law 1: V_x = S1(x) S2(x), S(x) = int dmu(q) dmu(p) F((q-p)^2) e^{i(p-q)x} a+(q) a(p), in 1+1 dimensions.
(In 1+1 the two-body phase space blows up for pairs at rest, so the packets are kept apart in rapidity.
In 3+1 it goes to zero there, and is at most 1/(8 pi).) Part 1: total rate for one particle of each species, two ways, and after boosts. Part 2: energy gained.
Part 3: slow matter on a ring: entangling, and no change in the average momentum."""
import numpy as np
from scipy.linalg import expm
m1,m2,Lam=1.0,1.5,1.0
mink=lambda a,b,m:np.where(True,2*(np.sqrt(a*a+m*m)*np.sqrt(b*b+m*m)-a*b-m*m),0)   # (a-b)^2 >= 0
def grid(m,ymax=5.,n=501): y=np.linspace(-ymax,ymax,n); return m*np.sinh(y),np.full(n,(y[1]-y[0])/(4*np.pi)),m*np.cosh(y)
def kern(m):
    p,w,E=grid(m); F=np.exp(-mink(p[:,None],p[None,:],m)/(2*Lam**2)); return p,w,E,F,(F*w)@F,(F*(w*E))@F
K1,K2=kern(m1),kern(m2)
def state(K,y0,m,sig=.1):
    p,w,E=K[:3]; y=np.arcsinh(p/m); v=np.exp(-(y-y0)**2/(4*sig**2)); return v/np.sqrt((w*v*v).sum())
def direct(b,which=(4,4)):
    v1=state(K1,.6+b,m1); v2=state(K2,-.5+b,m2)
    # integrate over x,t in the boosted frame (same region, boosted)
    T=np.linspace(-45,45,181); X=np.linspace(-45,45,181); dt=T[1]-T[0]; tot=0
    ch,sh=np.cosh(b),np.sinh(b)
    def dens(K,v,G,t,x):
        p,w,E=K[:3]; ph=np.exp(1j*(np.outer(p,x)-np.outer(E,t))) ; a=(w*v)[:,None]*ph; keep=np.abs(w*v)>1e-6*np.abs(w*v).max()
        a=a[keep]; return np.einsum('ix,ij,jx->x',a.conj(),G[np.ix_(keep,keep)],a).real
    for t in T:
        tt=ch*t+sh*X; xx=ch*X+sh*t
        tot+=(dens(K1,v1,K1[which[0]],tt,xx)*dens(K2,v2,K2[which[1]],tt,xx)).sum()*dt*dt
    return tot
def fibre(b):
    # (2 pi)^2 delta^2(P-P'): in 1+1 two solutions, p'=p or the reflected pair in the centre-of-mass frame
    y=np.linspace(-1.2,1.3,501)
    f1=lambda y:np.exp(-(y-.6-b)**2/(4*.1**2)); f2=lambda y:np.exp(-(y+.5-b)**2/(4*.1**2))
    dy=y[1]-y[0]; n1=(f1(y+b)**2).sum()*dy/(4*np.pi); n2=(f2(y+b)**2).sum()*dy/(4*np.pi)
    yy=np.linspace(-7,7,561); wy=(yy[1]-yy[0])/(4*np.pi)
    def G(m,a,c): 
        Fq=lambda a:np.exp(-(m*m*(np.cosh(a[...,None]-yy)-1))/Lam**2)
        return (Fq(a)*Fq(c)).sum(-1)*wy
    A,B=np.meshgrid(y+b,y+b,indexing='ij'); E=m1*np.cosh(A)+m2*np.cosh(B); P=m1*np.sinh(A)+m2*np.sinh(B); Y=np.arctanh(P/E)
    A2,B2=2*Y-A,2*Y-B; jac=m1*m2*np.abs(np.sinh(A-B)); jac=np.maximum(jac,1e-3)
    psi=f1(A)*f2(B); 
    val=psi*(psi*G(m1,A,A)*G(m2,B,B)+f1(A2)*f2(B2)*G(m1,A2,A)*G(m2,B2,B))
    return (val/jac).sum()*dy*dy/(4*np.pi)**2*(2*np.pi)**2/(4*np.pi)**2/(n1*n2)*1.0
print("Part 1. total chance per unit lambda for one particle of each species")
for b in (0,.5,1.): print(f"  boost rapidity {b}: direct sum over space-time {direct(b):.5f}, momentum-space formula {fibre(b):.5f}")
r=direct(0); e=direct(0,(5,4))
p,w,E=K1[:3]; v=state(K1,.6,m1)
def anti(): # <{S1^2,H}>/2
    G=.5*(K1[4]*E[:,None]+K1[4]*E[None,:]); return G
KK=list(K1)+[anti()]; K1s=K1; K1=tuple(KK)
print(f"Part 2. mean energy given to the particle of species 1 per unit lambda: {e-direct(0,(6,4)):.4f} (mean energy per event {(e-direct(0,(6,4)))/r:.3f})")
print("Part 3. slow matter on a ring of 9 sites, V_x = g(x1-x) g(x2-x)")
n=9; d=np.arange(n); g=lambda s:np.exp(-np.minimum(d-s,0)*0-((d-s+n//2)%n-n//2)**2/2.)
Vd=np.array([np.kron(g(s),g(s)) for s in range(n)])     # diagonal kicks
Gam=.5*((Vd[:,:,None]-Vd[:,None,:])**2).sum(0)          # decay rate of each matrix element
rng=np.random.default_rng(0); worst=0
for _ in range(200):
    a=rng.normal(size=n)+1j*rng.normal(size=n); c=rng.normal(size=n)+1j*rng.normal(size=n); a/=np.linalg.norm(a); c/=np.linalg.norm(c)
    v=np.kron(a,c); dr=-Gam*np.outer(v,v.conj()); PT=dr.reshape(n,n,n,n).transpose(0,3,2,1).reshape(n*n,n*n)
    u=np.kron(a,c.conj()); Pr=np.eye(n*n)-np.outer(u,u.conj()); worst=min(worst,np.linalg.eigvalsh(Pr@PT@Pr)[0])
print(f"  entangling: least eigenvalue of the partly transposed change over 200 product inputs {worst:.4f} (below 0 means it entangles)")
# continuum check of the average momentum: H-diagonal kicks, spectral derivative on a fine ring
N=64; x=2*np.pi*np.arange(N)/N; k=np.fft.fftfreq(N,1/N); Ft=np.exp(-1j*np.outer(k,x))/np.sqrt(N); p=Ft.conj().T@np.diag(k)@Ft
V=np.exp(3*np.cos(x)-3); f=np.exp(8*np.cos(x-1)-8+4j*x)+.4*np.exp(6*np.cos(x-2)-6-3j*x); f/=np.linalg.norm(f)
dd=lambda A:-.5*(np.diag(V)@(np.diag(V)@A-A@np.diag(V))-(np.diag(V)@A-A@np.diag(V))@np.diag(V))
print("  d<x-density> %.1e, d<p> %.1e, d<p^2> %.4f"%(np.abs(np.diag(dd(np.diag(V**2)))).max(),(f.conj()@dd(p)@f).real,(f.conj()@dd(p@p)@f).real))
