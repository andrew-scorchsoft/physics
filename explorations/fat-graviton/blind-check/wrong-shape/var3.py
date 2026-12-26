"""Geometry variations (thickness, glue), Yukawa crossing at alpha=1, off-centring variants, L grid check."""
import sys;sys.path.insert(0,sys.argv[1])
import fat as FM
from fat import *
FM.LS=np.r_[1.,12,20,24,28,30,32,34,36,40,45,52]*1e-3
def prof(N,T,**kw):
    f=Fit(N,**kw); r=f.fit(); c0=2*r.cost;p=r.x;c=[]
    for t in T: q=f.fit((t,),fix=(1.,),p0=p); p=q.x; c.append(2*q.cost)
    x=np.linspace(1,52,5101); y=CubicSpline(FM.LS*1e3,c)(x); i=y.argmin()
    return 'chi2N %.2f best %.1f limits %s'%(c0,x[i],[round(x[i+np.where(y[i:]>y[i]+lv)[0][0]],1) for lv in(6.17,3.84)])
base={}
for lab,ch in {'nominal':{}, 'thickness +1 sigma':{120:dict(tp=.05483,ta=.09932),18:dict(tp=.05470,ta=.09928),54:dict(tp=.05470,ta=.09928)},
   'glue 1.12':{m:dict(rhog=1.12e-3) for m in M},'no glue dips':{m:dict(dp=0.,da=0.) for m in M}}.items():
    N=Tab(newton(),ch);T=[Tab(fat(L),ch) for L in FM.LS]
    if lab=='nominal': base=(N,T)
    for tag,n in(('A',1.),('B',.987)): print(tag,lab,prof(N,T,prior=PR,norm120=n),flush=True)
N,T=base
for lab,o in {'offsets: early 0':np.array([[0,0],[0,0],[.003,-.026],[-.027,-.027]]),'offsets x1.2':OFF*1.2,'offsets x0.8':OFF*.8}.items():
    for tag,n in(('A',1.),('B',.987)): print(tag,lab,prof(N,T,prior=PR,norm120=n,off=o),flush=True)
pf={**PR,'x':(0,.015),'y':(0,.015)}
for tag,n in(('A',1.),('B',.987)): print(tag,'centre prior 15um',prof(N,T,prior=pf,norm120=n),flush=True)
# alpha=+1, -1 Yukawa limits
for tag,n in(('A',1.),('B',.987)):
    f=Fit(N,PR,norm120=n)
    for a in(1.,-1.):
        for lam in(.034,.038,.0386,.042,.046):
            Y1=Tab(yuk(lam)); r=f.fit((Y1,),free=(np.array([.3]),np.array([.3]))); c=2*f.fit((Y1,),fix=(a,)).cost
            print(tag,'alpha=%+g lam=%g dchi2=%.2f'%(a,lam*1e3,c-2*r.cost),end='; ')
        print()
