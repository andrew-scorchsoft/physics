import numpy as np,sys
from reg import fun,report,thermo,BG,fdet
from cma import cma
xi=float(sys.argv[1]);T=float(sys.argv[2]);mg=float(sys.argv[3]);usek=int(sys.argv[4]);l0=-13.
sg=lambda x:1/(1+np.exp(-x))
def par(x):return dict(h=1+xi*sg(x[0]),xi=xi,um=3*np.exp(np.clip(x[1],-3,1)),l1=-7+6*sg(x[2]),l2=-3+3.3*sg(x[3]),wd=.12+np.exp(np.clip(x[4],-5,.5)),tail=1e-3+sg(x[5]),lq=-7+6*sg(x[6]),m=.75+3*sg(x[7]))
def ev(x):
    kw=par(x);F=fun(**kw)
    try:e,g,v,_=thermo(F,l0,1200)
    except Exception:return 9,-1
    if g is None or not np.isfinite(g) or not np.isfinite(v):return 9,-1
    if g<mg:return np.log(v),-1
    if usek:
        b=BG(F,l0,8001);b.setup(N1=1300,N2=250,tauh=11);k1=np.exp(-max(kw['l1'],kw['lq']));d=fdet(b,np.exp(np.linspace(np.log(1e-3*k1),np.log(25*k1),16)))
        if (d<-1e-8).any():return np.log(v),-1
    return np.log(v),1
x0=np.array([-.8,-2.,0.,0.,-1.5,-3.,0.,-1.])
print('start',ev(x0));f,x=cma(ev,x0,.5,T,0);print('usek',usek);report(par(x),l0)
