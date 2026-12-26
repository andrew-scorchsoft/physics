"""Survivor states with regular couplings at phi=0: phi~b^2, K=1/Z=K0(1+O(phi)).  C/C_h=1+(H-h)G(z)+(h-1)(1-b)+..., G=1-z/(1+z^2m)^(1/2m), z=b/bq
Outputs all survival tests plus NEC, Z, scalar range, potential."""
import numpy as np, sympy as sp
from fk import BG
from fast import fdet
from prof import thermo
l,h,xi,um,l1,l2,wd,tail,lq,m=sp.symbols('l h xi um l1 l2 wd tail lq m')
S=lambda x:1/(1+sp.exp(-x));z=sp.exp(l-lq);G=1-z/(1+z**(2*m))**(1/(2*m))
c=1+(1+xi-h)*(G-G.subs(l,0))/(1-G.subs(l,0))+(h-1)*(1-sp.exp(l))
w=-c.diff(l)/c;u=um*S(4*(l-l1))*(tail+(1-tail)*S(-(l-l2)/wd));P=(h,xi,um,l1,l2,wd,tail,lq,m)
fs=[sp.lambdify((l,)+P,x,'numpy') for x in(u,u.diff(l),u.diff(l,2),w,w.diff(l),w.diff(l,2))]
def fun(**k):
    a=[float(k[str(x)]) for x in P];return lambda x:[f(x,*a)*np.ones_like(x) for f in fs]
def report(kw,l0=-13.):
    F=fun(**kw);e,g,v,x=thermo(F,l0,8000);b=BG(F,l0);b.setup(N1=4000,N2=800)
    k1=np.exp(-max(kw['l1'],kw['lq']));ks=np.exp(np.linspace(np.log(1e-5*k1),np.log(30*k1),60));d=fdet(b,ks)
    y=b.g[:-1];U_,_,_,W_,_,_=F(y);cc=np.exp(b.lc(y));lq_=b.logq(y);logK=np.log(cc*W_)+lq_-y
    phi=np.concatenate([[0],np.cumsum((np.sqrt(U_[1:])+np.sqrt(U_[:-1]))*np.diff(y))])
    f=b.f(y);J=b.R(y)/f;U=2*np.exp(2*lq_)*f*(-3+U_-J-W_*J/4)
    print({a:round(float(q),4) for a,q in kw.items()});print('  xi %.4f vB2 %.5f (fk %.5f) RN/GR %.4f claimB %s | Emin %.1e joint %.4f | finite-k: min det %.2e sign changes %d for k*b1 in [1e-5,30]'%(x,v,b.vB2,3/(4+x),'%.4f'%(.75*np.exp(-2*x/(3-x))) if x<3 else '-',e,g,d.min(),(d[1:]*d[:-1]<0).sum()))
    print('  min u %.1e min w %.1e | log q_h %.2f | Delta phi %.2f | Z/Z_UV at horizon e^%.2f, max e^%.2f min e^%.2f | U/L^-2: UV %.2f min %.3g max %.3g'%(U_.min(),W_.min(),lq_[-1],phi[-1],-(logK[-1]-logK[0]),-(logK-logK[0]).min(),-(logK-logK[0]).max(),U[0],U.min(),U.max()),flush=True)
if __name__=='__main__':
    for kw in(dict(h=1.3,xi=1.,um=2.9,l1=-5.,l2=-.75,wd=.15,tail=1e-3,lq=-4.,m=1.),dict(h=1.3,xi=1.,um=1.8,l1=-4.5,l2=-.6,wd=.15,tail=1e-3,lq=-3.5,m=2.),dict(h=1.3,xi=1.,um=1.6,l1=-4.5,l2=-.6,wd=.15,tail=1e-3,lq=-3.5,m=2.),
              dict(h=1.5,xi=2.,um=1.9,l1=-4.7,l2=-.5,wd=.15,tail=1e-3,lq=-4.,m=2.),dict(h=1.5,xi=2.,um=2.9,l1=-5.,l2=-.6,wd=.15,tail=1e-3,lq=-4.5,m=1.)):report(kw)
