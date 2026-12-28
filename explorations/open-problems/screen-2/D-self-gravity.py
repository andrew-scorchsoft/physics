"""Scout D, Q0305: is there a critical mass for self-gravity localisation?
Part 1: the source's own energy (2604.16144 eq 12). Part 2: any rigid body, isotropic Gaussian centre of mass.
For a body with density autocorrelation A(x) >= 0 the pair separation is Gaussian with variance sigma^2 per axis, so
g(sigma) proportional to sigma * Int A(x) exp(-x^2/(2 sigma^2)) d^3x, which is strictly increasing. So one root for every M."""
import sympy as sp, numpy as np
s,A,B,C=sp.symbols('sigma A B C',positive=True)
E=A/s**2-B/s+C/s**3
q=sp.expand(sp.simplify(-s**4*sp.diff(E,s)))
print('part 1: -sigma^4 dE/dsigma =',q,' discriminant',sp.discriminant(q,s),'> 0, product of roots',sp.simplify(q.coeff(s,0)/q.coeff(s,2)),'-> exactly one positive root, never a double one')
# part 2: numbers. Units G=hbar=1. Crystal ball, Gaussian atoms of width w (per-axis variance w^2), direct pair sums
from scipy.special import erf
def body(n,a,w):
    g=np.arange(-n,n+1)*a; P=np.array(np.meshgrid(g,g,g)).reshape(3,-1).T; P=P[(P**2).sum(1)<=(n*a)**2+1e-9]
    d=np.sqrt(((P[:,None]-P[None])**2).sum(-1)).ravel(); u,c=np.unique(np.round(d,9),return_counts=True); return len(P),u,c,w
def U(sig,b):
    N,u,c,w=b; v=2*w*w+sig**2; r=u[1:]   # <1/|r+gauss(v)|>
    return -.5*(c[0]*np.sqrt(2/np.pi/v)+np.sum(c[1:]*erf(r/np.sqrt(2*v))/r))
sig=np.geomspace(1e-3,1e3,4001)
for n,a,w in((3,1.,.02),(4,1.,.05),(4,1.,.3),(5,1.,.1)):
    b=body(n,a,w); Us=np.array([U(x,b) for x in sig]); # potential for unit atom mass; scales as m^2
    dU=np.array([(U(x*1.0001,b)-U(x*.9999,b))/(2e-4*x) for x in sig]); f=sig**3*dU
    inc=np.all(np.diff(f)>-1e-9*np.abs(f[1:])); M=np.geomspace(1e-9,1e9,2001)
    roots=max(int(np.sum(np.diff(np.sign(f*m**3-1.5/b[0]))!=0)) for m in M)
    print(f'part 2: ball of {b[0]} atoms, width {w} lattice spacing: sigma^3 U\' increasing: {inc}; most stationary widths at any of 2001 masses: {roots}')
