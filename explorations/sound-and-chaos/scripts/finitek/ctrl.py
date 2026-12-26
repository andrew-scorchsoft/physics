import numpy as np
from prof import fun,thermo
from fk import BG
from scipy.optimize import brentq
import sympy as sp
# RN with a tiny scalar
l,H,e,D=sp.symbols('l H e D');c=H-(H-1)*sp.exp(l);w=(H-1)*sp.exp(l)/c;u=e*sp.exp(2*D*l)
fs=[sp.lambdify((l,H,e,D),z,'numpy') for z in(u,u.diff(l),u.diff(l,2),w,w.diff(l),w.diff(l,2))]
ks=np.exp(np.linspace(np.log(1e-3),np.log(100),20))
for h in(1.3,2,4,20):
    F=lambda x:[g(x,h,1e-3,2.)*np.ones_like(x) for g in fs]
    b=BG(F,-7.);b.setup();b.A=tuple(z[:,:4,:4] for z in b.A);b.B=tuple(z[:,:4,:4] for z in b.B);b.Cn=tuple(z[:,:4,:4] for z in b.Cn)
    st=b.start;b.start=lambda k:tuple(z[:4,:2] for z in st(k));dt=b.scan(ks);print('RN xi',h-1,b.H-1,'vB2',b.vB2,3/(4+h-1),'joint','','pred',(h-1)/h+h-1,'det range',dt.min(),dt.max())
# marginality: joint g=0 versus det(k->0)=0
for kw in(dict(lq=-3.),dict(lq=-3.,frac=.3),dict(lq=-3.,um=2.)):
    G=lambda z:thermo(fun(1.,l2=z,**kw),-9.,12000)[1]
    def Dt(z):
        b=BG(fun(1.,l2=z,**kw),-9.);b.setup(N1=5000,N2=1400);return b.det(1e-5*np.exp(b.logq(0.)))
    lo,hi=-1.4,-.95
    print(kw,'l2: joint=0 at',brentq(G,lo,hi,xtol=1e-6),' det(k->0)=0 at',brentq(Dt,lo,hi,xtol=1e-6),flush=True)
