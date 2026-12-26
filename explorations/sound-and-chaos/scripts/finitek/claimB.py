"""Claim-B type throats (all charge outside, u=d throat, neutral end): E-margin versus joint margin, and finite-k threshold in between"""
import numpy as np
from prof import fun,thermo
from fk import BG
clean=lambda d:np.where(abs(d)<1e-6,1e-6,d)
from fast import fdet
from pieces import best
def bis(ok,lo,hi,n=30):
    for _ in range(n):
        m=(lo+hi)/2
        if ok(m):lo=m
        else:hi=m
    return lo
for xi in(.3,1.,2.):
  a=xi/3;print('xi',xi,'claim-B bound %.4f'%(.75*np.exp(-2*a/(1-a))),'joint limit same family %.4f'%(.75*np.exp(-xi/(3+xi))))
  for l1 in(-6.,-15.,-40.):
    P=lambda z:fun(xi,um=3.,l1=l1,D=2.,l2=z,wd=.12,tail=3e-4,lq=l1);T=lambda z:thermo(P(z),l1-7,int(400*(7-l1)))
    zE=bis(lambda z:T(z)[1] is not None,-3.,0.4);zJ=bis(lambda z:(lambda g:g is not None and g>0)(T(z)[1]),-3.,zE)
    o=[]
    for z in(zJ-.02,zJ+.02,zE-.01):
        F=P(z);b=BG(F,l1-7);b.setup(N1=int(400*(7-l1)));qh=np.exp(b.logq(0.));kc=np.exp(-l1)
        ks=np.exp(np.linspace(np.log(1e-9),np.log(30),23));dt=clean(fdet(b,ks*kc))      # k in units of the charge scale 1/b1
        i=np.where(dt[1:]*dt[:-1]<0)[0];o.append((round(b.vB2,4),round(float(T(z)[1]),3),'k*b1~%s'%ks[i]))
    print('  l1',l1,'logq %.1f'%b.logq(0.),'vB2 at E-margin %.4f, at joint margin %.4f'%(T(zE)[2],T(zJ)[2]),o,flush=True)
