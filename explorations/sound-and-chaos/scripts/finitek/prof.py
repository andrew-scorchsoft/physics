import numpy as np, sympy as sp
from fk import BG
from joint import minform,form
l=sp.symbols('l');P=sp.symbols('um l1 D l2 wd tail A1 lq A2 p')
um,l1,D,l2,wd,tail,A1,lq,A2,p=P
S=lambda x:1/(1+sp.exp(-x))
ux=um*S(2*D*(l-l1))*(tail+(1-tail)*S(-(l-l2)/wd));wx=A1*sp.exp(l-lq)*S(-(l-lq))**(p+1)+A2*sp.exp(l)*S(3-l*0)/S(3)
_f=[sp.lambdify((l,)+P,z,'numpy') for z in(ux,ux.diff(l),ux.diff(l,2),wx,wx.diff(l),wx.diff(l,2))]
def fun(xi,um=3.,l1=-3.,D=2.,l2=-1.,wd=.2,tail=.02,frac=0.,lq=None,p=4):
    """frac = share of log H carried by near-horizon charge"""
    lH=np.log(1+xi);A2=frac*lH;lq=l1 if lq is None else lq
    A1=(1-frac)*lH*p/(1-(1+np.exp(-lq))**-p) if False else (1-frac)*lH*p
    a=(um,l1,D,l2,wd,tail,A1,lq,A2,p);return lambda x:[g(x,*a)*np.ones_like(x) for g in _f]
def thermo(F,l0,N=6000):
    """returns lowest E eigenvalue sign info and joint minimum g (mu=1), predicted n(xi'-xi)/(1+xi)"""
    x=np.r_[np.linspace(l0,-.02,N),-.02*np.linspace(1,0,400)[1:]**2]
    u,_,_,w,_,_=F(x);H=np.exp(np.trapezoid(w,x)+w[0])
    e0,g,de,c0,z=minform(x,u,w,2,H);return e0[0],g,de/4,H-1
if __name__=='__main__':
    import sys
    ks=np.exp(np.linspace(np.log(1e-3),np.log(3e2),24))
    for l2 in(-2.6,-2.0,-1.6,-1.4,-1.2,-1.0,-.8,-.6):
        F=fun(1.,l2=l2,lq=-3.);e,g,v,xi=thermo(F,-9.);b=BG(F,-9.);b.setup();qh=np.exp(b.logq(0.));dt=b.scan(ks*qh)
        i=np.where(dt[1:]*dt[:-1]<0)[0]
        print('l2',l2,'xi %.4f'%xi,'vB2 %.4f %.4f'%(v,b.vB2),'Emin %.2e'%e,'joint',g,'crossings k/qh',ks[i],'det0 %.2e'%dt[0],'qh %.2f'%qh,flush=True)
