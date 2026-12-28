"""Referee 3: does the caustic near the tips spoil V4 at second order?  Flat space, no perturbation theory in the domain.
Edge = axisymmetric surface r = c(1+eps P_l) in the slice t=0 (shift in space).  V4(domain of dependence) = 2 int_ball dist(x, edge) d3x,
with the true nearest-point distance, so generators that cross are dropped exactly as they should be.  c fixes V4 to first order.
Expected: [A-3V4]/(4 pi) = flat + (lam-2) eps^2 /(2l+1).   Usage: python referee-3-caustic.py"""
import numpy as np
from numpy.polynomial.legendre import leggauss, Legendre
def run(l,eps,nr=60,na=60,nc=4000):
    P=Legendre.basis(l); dP=P.deriv()
    x,w=leggauss(200); f=1+eps*P(x); fp=-np.sqrt(1-x**2)*eps*dP(x)
    A=2*np.pi*np.sum(w*f*np.sqrt(f**2+fp**2))
    tc=np.linspace(0,np.pi,nc); rc=1+eps*P(np.cos(tc)); cx=rc*np.sin(tc); cz=rc*np.cos(tc)
    X,WX=leggauss(na); Rn,WR=leggauss(nr); V=0
    rp=lambda t:1+eps*P(np.cos(t))
    for c,wc in zip(X,WX):
        rm=1+eps*P(c); s=np.sqrt(1-c*c)
        # split the radius at the size of the caustic so that the kink region is resolved
        cuts=[0,min(4*eps,.3),1.0]
        for a,b in zip(cuts[:-1],cuts[1:]):
            q=rm*(a+(b-a)*(Rn+1)/2); W=WR*rm*(b-a)/2
            px,pz=q*s,q*c
            d2=(px[:,None]-cx)**2+(pz[:,None]-cz)**2; k=np.clip(d2.argmin(1),1,nc-2); j=np.arange(len(q))
            y0,y1,y2=d2[j,k-1],d2[j,k],d2[j,k+1]; den=y0-2*y1+y2      # parabola refinement
            dm=np.sqrt(np.maximum(y1-(y0-y2)**2/(8*den),0))
            V+=2*np.pi*wc*np.sum(W*q*q*dm)
    return A,2*V
for l in (2,3,4):
    lam=l*(l+1)
    for eps in (.02,.04,.08):          # averaging +eps and -eps removes the cubic term
        c=np.mean([(lambda A,V:A-3*V)(*run(l,e)) for e in (eps,-eps)])
        print('l',l,'eps',eps,' second-order coefficient / expected = %.4f'%((c-2*np.pi)/(4*np.pi*eps**2/(2*l+1))/(lam-2)))
