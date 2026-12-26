import numpy as np
from scipy.optimize import brentq,minimize_scalar
from prof import fun,thermo
from fk import BG
clean=lambda d:np.where(abs(d)<1e-6,1e-6,d)
from fast import fdet
def m(n,H):
    d=n+1;k=n-1;h=np.linspace(1,H,400001)[1:-1];return (h*d/(k*(H-h))+d/(h*((H-1)/H+k*(h-1)))).min()-1
for n in(2,3,4,5):print('n',n,'xi_c(pieces)=%.4f'%(brentq(lambda H:m(n,H),2,60)-1),' homogeneous threshold d/k=%.3f'%((n+1)/(n-1)))
xi=18.;hh=2.9
for l1 in(-5.,-10.):
  for l2 in(-2.,-1.,-.5,-.35):
    F=fun(xi,um=3.,l1=l1,D=2.,l2=l2,wd=.1,tail=1e-3,lq=l1,frac=np.log(hh)/np.log(1+xi));e,g,v,x=thermo(F,l1-7,6000)
    b=BG(F,l1-7);b.setup(N1=5000);ks=np.exp(-l1)*np.exp(np.linspace(np.log(1e-6),np.log(1e2),14));dt=clean(fdet(b,ks));print(l1,l2,'xi %.3f v %.4f RN %.4f'%(x,v,3/(4+x)),'E %.1e joint %s'%(e,g),'crossings',int((dt[1:]*dt[:-1]<0).sum()),'det0 %.1e'%dt[0],flush=True)
