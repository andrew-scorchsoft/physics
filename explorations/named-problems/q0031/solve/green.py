"""Averaged retarded Green function inside the light cone, two ways, and its late-time tail."""
import numpy as np, sys
from gnum import *; from gnum import C
from family import solve
from scipy.special import j1,k1
def data(L,free):
    b,a=solve(L,free); return np.array([float(x) for x in b])/6**.5,float(a)/6**.5
def F(s,b): V=C*s**4; return sum(x*np.exp(n*np.log(V+1e-300)-V-gammaln(n+1)) for n,x in enumerate(b))
YS=np.concatenate([np.linspace(0,1,2001)[1:],np.linspace(1,16,12001)[1:]])
def trap(f,x): return np.sum((f[...,1:]+f[...,:-1])/2*np.diff(x),-1)
def green(tau,b,a,zero=None):
    g=a+b@cutbasis(len(b)-1,YS); w=YS**2*g.imag/abs(g)**2
    # small-y values of Im g suffer cancellation: use series coefficient there
    out=np.array([-trap(w*j1(t*YS),YS)/t for t in tau])/(2*np.pi**2)
    if zero is not None:   # growing pair: residue of 1/g at Z0, (Z+m^2)^-1 <-> -m J1(m tau)/(4 pi tau)
        from scipy.special import jv
        G_=lambda Z:G(Z,b,a)[0]; e=1e-5; Z=zero
        for _ in range(30): d=(G_(Z+e)-G_(Z-e))/2/e; Z-=G_(Z)/d
        m=np.sqrt(-Z+0j); out=out+2*np.real(-m*jv(1,m*np.asarray(tau))/(4*np.pi*np.asarray(tau))/d); print("  zero",Z,"rest-frame rate",np.sqrt(Z).real)
    return out
def volterra(b,a,T,h):   # k=0 total: aphi+K0*phi=delta
    t=np.arange(0,T+h/2,h); x,w=np.polynomial.legendre.leggauss(500); K=np.zeros(len(t))
    for i,TT in enumerate(t[1:],1):
        S=min(TT,6.5); s=(x+1)*S/2; K[i]=4*np.pi*np.sum(w*S/2*s*F(s,b)*np.sqrt(np.maximum(TT*TT-s*s,0)))
    psi=np.zeros(len(t))
    for i in range(1,len(t)): psi[i]=(-K[i]/a-h*(K[1:i]@psi[i-1:0:-1]))/a
    return t,psi
if __name__=="__main__":
    for L,free,z in ((3,{},-25.384+3.795j),(5,{4:230,5:-80},None)):
        b,a=data(L,free); tau=np.linspace(.005,30,6000); g=green(tau,b,a,z); t,psi=volterra(b,a,24,.01)
        print("L",L,"check int d^3x G: formula vs time stepping")
        for T in (1,2,4,8,16,24):
            m=tau<T; f=4*np.pi*tau*np.sqrt(np.maximum(T*T-tau**2,0))*g; f=f[m]
            print("   t=%d"%T, trap(np.r_[f,0],np.r_[tau[m],T]), psi[int(round(T/.01))], " box:",-T)
        # tail: g=-Z+c Z^2 ln Z -> G ~ 32 c^2/(pi tau^6)
        n=np.arange(L+1); m2=.25*C**-2*np.sum(b*(n+1)); c=2*np.pi/12/16*m2/2
        print("   c=",c," tau^6 G / (32c^2/pi) at tau=10,15,20,25:",[round(float(green([T],b,a)[0]*T**6/(32*c*c/np.pi)),3) for T in (10,15,20,25)] if L==5 else "")
        print("   4pi int tau G dtau (should be -1: carries the massless light-cone pulse)",4*np.pi*trap(tau*g,tau)," int tau G^2 dtau",trap(tau*g*g,tau))
