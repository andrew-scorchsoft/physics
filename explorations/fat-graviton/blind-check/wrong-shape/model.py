"""Fourier-Bessel torque model, lengths in mm, masses g, torque fN m.
Torque amplitude at harmonic m between two N-fold hole patterns:
 N_m = 2 m (2pi)^2 G drho_a drho_p c_a c_p Int k dk R_a R_p V(k), c = sin(m beta/2)/(pi m/N)
 V Yukawa(range 1/kap) = e^{-al s}(1-e^{-al ta})(1-e^{-al tp})/al^3, al=sqrt(k^2+kap^2)
Off-centring by d multiplies the integrand by J0(k d) (n=0 term of translation), kept to order d^2.
Fat graviton: F=1/r^2 (1-e^{-a r})^3 => V = 1/r + sum_n c_n E2(n a r)/r, c=(-3,3,-1),
 E2(x)/r = Int_0^1 du e^{-n a r/u}/r : a continuous sum of Yukawas."""
import numpy as np, json, os
from scipy.special import jv, jvp
from scipy.interpolate import CubicSpline
G=6.6743e-11
HERE=os.path.dirname(os.path.abspath(__file__))
# pendulum foil 2, attractor foil 4 (thesis tables 4.1-4.6)
GEO={120:dict(N=120,rp=(13.0032,22.9971),ra=(13.0046,22.9980),bp=1.4915,ba=1.4895,tp=.05434,ta=.09860,mp=.65749,ma=1.19856,dp=.53e-3,da=.38e-3),
     18:dict(N=18,rp=(23.5052,25.9983),ra=(23.5062,25.9997),bp=9.9809,ba=9.9837,tp=.05413,ta=.09863,mp=.22402,ma=.40955,dp=1.6e-3,da=1.7e-3)}
RHOG=1.162e-3 # g/mm3
KC=np.unique(np.r_[np.geomspace(.35,600,360)])
def cumI(m,xmax,h=.02):
    x=np.arange(0,xmax+2*h,h); J=jv(m,x); f=x*J; fp=J+x*jvp(m,x)
    F=np.r_[0,np.cumsum(h*(f[1:]+f[:-1])/2+h*h*(fp[:-1]-fp[1:])/12)]
    return x,F,f,h
def ev(c,X):
    x,F,f,h=c; i=np.minimum((X/h).astype(int),len(x)-2); t=(X-x[i])/h
    # quintic not needed: cubic Hermite on F with derivative f
    return F[i]*(1+2*t)*(1-t)**2+f[i]*h*t*(1-t)**2+F[i+1]*t*t*(3-2*t)+f[i+1]*h*t*t*(t-1)
KF=np.arange(.35,600,.006)
class Pattern:
    def __init__(self):
        self.S=CubicSpline(KC,np.eye(len(KC)))(KF)  # fine x coarse
        self.c={m:cumI(m,26.1*600) for m in (18,54,120)}
        self.cache={}
    def weights(self,m,eps=0.,**ch):
        """coarse-node weights so that N_m = sum w_i V(kc_i)"""
        key=(m,round(eps,7),tuple(sorted(ch.items())))
        if key in self.cache: return self.cache[key]
        g=dict(GEO[120 if m==120 else 18]); g.update(ch); N=g['N']; l=m/N; c=self.c[m]; amp=[];R=[];lay=[]
        for q in 'pa':
            r0,r1=g['r'+q]; b=np.radians(g['b'+q])+2*np.arctan(2*eps/(r0+r1)); r0-=eps;r1+=eps
            area=N*b/2*(r1**2-r0**2); rho=g['m'+q]/(g['t'+q]*area)
            rg=g.get('rhog',RHOG)
            amp.append((rho-rg)*np.sin(m*b/2)/(np.pi*l)); lay.append(rg/(rho-rg))
            R.append((ev(c,KF*r1)-ev(c,KF*r0))/KF**2)
        w=np.full(len(KF),KF[1]-KF[0]); w[[0,-1]]/=2
        # G[m3/kg/s2]*g^2/mm -> N m : 1e-6 kg2 /1e-3 m ; ->fN m 1e15
        pref=2*m*(2*np.pi)**2*amp[0]*amp[1]*G*1e-3*1e15
        W=pref*((w*KF*R[0]*R[1])@self.S)
        self.cache[key]=(W,g,lay); return self.cache[key]
    def V(self,al,s,g,lay):
        """z-integral/alpha; al (...,nk), s (ns,) -> (ns,nk). Thin missing-glue layer of depth d at the near face."""
        fp=1-np.exp(-al*g['tp'])+lay[0]*al*g['dp']; fa=1-np.exp(-al*g['ta'])+lay[1]*al*g['da']
        return np.exp(-np.outer(s,al))*(fp*fa/al**3)
    def torque(self,m,s,kern,eps=0.,d2=None,**ch):
        """returns N(s) and -dN/d(d^2) coefficient (N2/4)"""
        W,g,lay=self.weights(m,eps,**ch); s=np.atleast_1d(s); out=np.zeros((2,len(s)))
        for kap,cf in kern:
            v=self.V(np.sqrt(KC**2+kap**2),s,g,lay)
            out[0]+=cf*(v@W); out[1]+=cf*(v@(W*KC**2))/4
        return out
_x,_w=np.polynomial.legendre.leggauss(40); U=(_x+1)/2; UW=_w/2
def newton(): return [(0.,1.)]
def yuk(lam): return [(1/lam,1.)]
def fat(L,c0=.914,p=3):
    from math import comb
    a=c0/L
    return [(n*a/u,comb(p,n)*(-1)**n*w) for n in range(1,p+1) for u,w in zip(U,UW)]
