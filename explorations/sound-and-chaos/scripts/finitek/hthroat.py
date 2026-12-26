"""pieces-type smooth throats with inner charge c: H->h outside, h->1 near horizon: joint margin and finite-k at the margin"""
import numpy as np
from prof import fun,thermo
from fk import BG
from fast import fdet
from pieces import best
def bis(ok,lo,hi,n=26):
    for _ in range(n):
        m=(lo+hi)/2
        if ok(m):lo=m
        else:hi=m
    return lo
for xi in(1.,2.,5.):
  B=best(2,xi);hh=B[1]
  for l1 in(-5.,-10.,-25.):
    P=lambda z:fun(xi,um=3.,l1=l1,D=2.,l2=z,wd=.12,tail=3e-4,lq=l1,frac=np.log(hh)/np.log(1+xi));T=lambda z:thermo(P(z),l1-6,int(400*(6-l1)))
    zJ=bis(lambda z:(lambda g:g is not None and g>0)(T(z)[1]),-3.,.4)
    def okk(z,full=0):
        F=P(z);b=BG(F,l1-6);b.setup(N1=int(200*(6-l1)));kc=np.exp(-l1);ks=np.exp(np.linspace(np.log(1e-3),np.log(20),40));d=fdet(b,ks*kc);d=np.where(abs(d)<1e-7,1e-7,d)
        return (np.all(d>0)) if not full else (ks[np.where(d[1:]*d[:-1]<0)[0]],d.min())
    zK=bis(okk,-3.,zJ-1e-3,14)
    print('xi',xi,'h %.3f'%hh,'l1',l1,'pieces %.4f'%B[0],'vB2 at joint margin %.4f'%T(zJ)[2],' at joint+finite-k margin %.4f'%T(zK)[2],'k*b1 crossings just inside joint margin',okk(zJ-.01,1),flush=True)
