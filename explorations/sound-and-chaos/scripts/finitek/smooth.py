import numpy as np,sys
from cma import cma
from prof import fun,thermo
from fk import BG
xi=float(sys.argv[1]);l0=float(sys.argv[2]);T=float(sys.argv[3]);m=float(sys.argv[4])
def par(x):
    return dict(um=3*np.exp(np.clip(x[0],-3,1)),l1=x[1],D=2.,l2=x[2],wd=.12+np.exp(np.clip(x[3],-5,.5)),tail=1/(1+np.exp(-x[4])),frac=1/(1+np.exp(-x[5])),lq=x[6],p=np.exp(np.clip(x[7],-.5,2.5)))
def ev(x):
    if not(l0+3<x[1]<0 and x[1]<x[2]<.5 and l0+2<x[6]<0):return 9,-1
    e,g,v,h=thermo(fun(xi,**par(x)),l0,900)
    if e<-1e-10 or g is None or not np.isfinite(g):return np.log(v),-1
    return np.log(v),g-m
x0=np.array([-.5,l0+4,-1.5,-1.5,-3,-.5,l0+4,1.4])
f,x=cma(ev,x0,.4,T,0);p=par(x);F=fun(xi,**p);e,g,v,h=thermo(F,l0,8000)
b=BG(F,l0);b.setup();qh=np.exp(b.logq(0.));ks=np.exp(np.linspace(np.log(1e-3),np.log(300*np.exp(-l0)/qh+30),40));dt=b.scan(ks*qh)
i=np.where(dt[1:]*dt[:-1]<0)[0]
print('xi %.4f'%h,'vB2 %.5f %.5f'%(v,b.vB2),'E %.2e'%e,'joint %.4f'%g,'cross',ks[i],'det',dt[[0,10,20,30]],{a:round(float(c),3) for a,c in p.items()},'logqh %.2f'%np.log(qh))
