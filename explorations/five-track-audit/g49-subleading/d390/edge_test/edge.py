import numpy as np, mpmath as m
from levels import LF,C
from gform import g_form
from numpy.polynomial.legendre import leggauss
k0=1/(2*np.pi**4)
_x=np.linspace(.3,60,6000)
def H(X): return float(C)*np.array([float(g_form(m.mpf(float(x)))) if x>.35 else 0. for x in np.atleast_1d(X)])
def I(f,a,b,n=80):
    x,w=leggauss(n);return np.sum(f((a+b)/2+(b-a)/2*x)*w)*(b-a)/2
def IB(Xs,h): return I(lambda x:x/2/np.pi*H(x)*np.exp(-h*x),.3,Xs)
OmA=lambda X,h:k0*(X**3-h*X**4)*X/2/np.pi*np.exp(-h*X)
def OmA_lev(X,h,n): return OmA(X,h)*C*LF[n](X/2/np.pi)*np.exp(-n*X/2)
def flux(g,h,nv=24):
    """bare integral and photon-wall term for the photon-dependent cut X*(v)=g/max(v,1-v)"""
    x,w=leggauss(nv);v=.75+.25*x;w=w*.25*2
    ib=np.array([IB(g/vv,h) for vv in v]);return np.sum(w*ib),np.sum(w*ib*np.cos(2*np.pi*v))
if __name__=='__main__':
  for al in (2.5,10.,100.,1000.):
    Xs=2*np.arccosh(al*(1+3/(4*al*al))/2);g=2*np.log(al)+2*np.log(1+1/(4*al*al))
    print('alpha',al,'X* tadpole %.5f (2ln a=%.5f) neck %.5f'%(Xs,2*np.log(al),g))
    for h in (0.,.01,.1,1.):
      b=IB(Xs,h);HX=H(Xs)[0];tot=OmA(Xs,h)*HX;ls=[OmA_lev(Xs,h,n) for n in range(7)]
      bb,f=flux(g,h)
      print('  h=%-5g IB=%.5g  OmegaA/IB=%+.5f  levels0,1,2,3-6 /IB: %+.4g %+.4g %+.4g %+.4g | wall(v) term: bare %.4g ratio %+.4f'%(h,b,tot/b,ls[0]/b,ls[1]/b,ls[2]/b,sum(ls[3:])/b,bb,f/bb))
