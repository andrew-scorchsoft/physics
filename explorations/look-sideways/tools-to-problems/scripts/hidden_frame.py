"""Kill test 2: can any state look nearly the same from every boosted frame?
Averaged over boost direction, the root-fidelity-like overlap Tr(sqrt(r) U sqrt(r) U^+) of ANY state
in a representation contained in the regular one is at most the zonal function h/sinh(h) of SL(2,C).
Test on scalar massive particles: Gaussian-like packets on the mass shell H^3 of every width w.
A. radial packet psi(x)=f(d(x,0)); overlap with its boost by h, computed by direct integration.
B. a non-spherical packet, averaged over boost direction.  Control: Galilean velocity space R^3 -> 1."""
import numpy as np
xi,wx=np.polynomial.legendre.leggauss(160)
def shell(f,h,L,hyp=True):
    r=(xi+1)*L/2; wr=wx*L/2; c=xi[None,:]; R=r[:,None]
    if hyp:
        d=np.arccosh(np.maximum(1,np.cosh(R)*np.cosh(h)-np.sinh(R)*np.sinh(h)*c)); J=np.sinh(R)**2
    else:
        d=np.sqrt(np.maximum(0,R*R+h*h-2*R*h*c)); J=R*R
    W=wr[:,None]*wx[None,:]*J
    return (f(R)*f(d)*W).sum()/((f(R)**2*W).sum())
print("h, bound h/sinh h, best overlaps for width w (hyperbolic), then Galilean control")
for h in(0.5,1,2,4):
    out=[];gal=[]
    for w in(0.3,1,3,10,30):
        L=6*w+h+5
        f=lambda d,w=w:np.exp(-d*d/(4*w*w))*np.where(d>1e-9,d/np.sinh(np.maximum(d,1e-9)),1)
        g=lambda d,w=w:np.exp(-d*d/(4*w*w))
        out.append(shell(f,h,L)); gal.append(shell(g,h,L,False))
    print(h,round(h/np.sinh(h),5),np.round(out,5),np.round(gal,5))
# B: lopsided packets. Uniform sampling of H^3 to radius 7 was far too sparse (it gave 0.98, a false alarm).
# Here: importance sampling from the packet's own bumps, plus a statistical error bar.
rng=np.random.default_rng(1); eta=np.diag([1,-1,-1,-1.])
def boost(n,h):
    B=np.eye(4);c,s=np.cosh(h),np.sinh(h);B[0,0]=c;B[0,1:]=B[1:,0]=s*n;B[1:,1:]+=(c-1)*np.outer(n,n);return B
def unit(n): u=rng.normal(size=(n,3));return u/np.linalg.norm(u,axis=1)[:,None]
def dist(Y,c): return np.arccosh(np.maximum(1,Y@eta@c))
res=[]
for t in range(12):
    k=rng.integers(1,6); w=rng.uniform(.4,1.2); B=[boost(unit(1)[0],rng.uniform(0,2.5)) for _ in range(k)]; C=[b[:,0] for b in B]
    amp=lambda d:np.exp(-d*d/(4*w*w)); s2=1.5*w*w      # proposal wider than |psi|^2
    r=np.linspace(1e-6,14*w+6,6001); q=np.exp(-r*r/(2*s2))*np.sinh(r)**2; Z=4*np.pi*np.trapezoid(q,r); cdf=np.cumsum(q);cdf/=cdf[-1]
    n=20000; X=[]
    for b in B:
        R=np.interp(rng.random(n),cdf,r); X.append(np.c_[np.cosh(R),np.sinh(R)[:,None]*unit(n)]@b.T)
    X=np.concatenate(X); dens=sum(np.exp(-dist(X,c)**2/(2*s2)) for c in C)/(k*Z)
    f=lambda Y:sum(amp(dist(Y,c)) for c in C)
    a=f(X); N=(a*a/dens).mean(); o=[(a*f(X@boost(v,1.0))/dens).mean()/N for v in unit(200)]
    res.append((np.mean(o),np.std(o)/200**.5))
m=max(res); print("B. h=1 bound",round(1/np.sinh(1),4),"largest direction-averaged overlap, 12 lopsided packets: %.4f +- %.4f"%m, "| max single direction not bounded this way")
