"""Float evaluation of G=sqrt6*g on the cut, Z=-y^2+i0: alpha+(2pi^2/y) int s^2F (Y1+iJ1)(ys) ds. Direct quadrature."""
import numpy as np
from scipy.special import jv,yv,kv,gammaln
C=np.pi/24
_x,_w=np.polynomial.legendre.leggauss(1200)
def nodes(L):
    sm=((60+8*L)/C)**.25; s=(_x+1)*sm/2; return s,_w*sm/2
def polys(L,s):
    V=C*s**4; return np.array([np.exp(n*np.log(V)-V-gammaln(n+1)) for n in range(L+1)])
def cutbasis(L,ys):
    s,w=nodes(L); P=polys(L,s)*s**2*w; X=np.outer(s,ys); return (2*np.pi**2/ys)*(P@yv(1,X)+1j*(P@jv(1,X)))
def G(Z,b,a):
    Z=np.atleast_1d(np.asarray(Z,complex)); q=np.sqrt(Z); s,w=nodes(len(b)-1); f=np.array([float(x) for x in b])@polys(len(b)-1,s)*s**2*w
    return float(a)+4*np.pi/q*np.array([(f*kv(1,qq*s)).sum() for qq in q])
def wind(g):  # zeros off 0, from cut values ordered y small->large
    ph=np.unwrap(np.angle(g)); return (ph[-1]-ph[0])/np.pi
