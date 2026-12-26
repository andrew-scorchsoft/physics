"""Fat graviton profile chi2(L) and variations. Usage: python -I fat.py DIR [quick]"""
import sys,time,numpy;sys.path.insert(0,sys.argv[1])
from fitlib import *
from scipy.optimize import brentq
LS=np.r_[1.,np.arange(4,40,4),np.arange(40,125,5),np.arange(130,201,10)]*1e-3
PR=dict(s=(.00305,.0014),eps=(.0002,.0004),g=(1.,.0047),x=(0,.004),y=(0,.003))
def tabs(ch={},kfun=fat): return Tab(newton(),ch),[Tab(kfun(L),ch) for L in LS]
def profile(N,T,**kw):
    f=Fit(N,**kw); c=[];r0=f.fit(); cn=2*r0.cost; p=r0.x
    ps=[]
    for t in T: r=f.fit((t,),fix=(1.,),p0=p); p=r.x; c.append(2*r.cost); ps.append(p)
    c=np.array(c); sp=CubicSpline(LS*1e3,c); x=np.linspace(0.001,200,40001); y=sp(x); i=y.argmin(); o=[]
    for lv in(6.17,3.84):
        j=np.where(y[i:]>y[i]+lv)[0]; o.append(x[i+j[0]] if len(j) else np.nan)
    return cn,x[i],cn-y[i],o,c,r0.x,ps
def line(lab,q): print('%-34s chi2N %.2f  Lbest %5.1f drop %.2f  L95(6.17) %.1f  L95(3.84) %.1f'%(lab,q[0],q[1],q[2],*q[3]),flush=True)
if __name__=='__main__':
    t=time.time(); N,T=tabs(); print('tables',time.time()-t)
    for lab,n in(('A stated geometry',1.),('B thesis-matched 120w',.987)):
        q=profile(N,T,prior=PR,norm120=n); line(lab,q)
        print(list(zip((LS*1e3).round().astype(int).tolist(),(q[4]-q[0]).round(2).tolist())))
        k=int(np.argmin(abs(LS*1e3-q[3][0]))); print(' params Newton',q[5].round(5),' at L=%.0f'%(LS[k]*1e3),q[6][k].round(5))
    pv=lambda **k:{**PR,**k}
    V=[('no s0 prior',dict(prior=pv(s=(.00305,.1)))),('s0 prior centre 3.9 (screen only)',dict(prior=pv(s=(.0039,.0014)))),('s0 prior centre 4.05 (fig)',dict(prior=pv(s=(.00405,.0014)))),
     ('s0 prior centre 0',dict(prior=pv(s=(0.,.0014)))),('no scale prior',dict(prior=pv(g=(1.,.1)))),('scale 1.012*.. (.9882)',dict(prior=pv(g=(.98814,.0047)))),
     ('no run offsets',dict(off=OFF*0)),('ds x0 ',dict(dsfac=0.)),('ds x2',dict(dsfac=2.)),('eps sigma 1.5um',dict(prior=pv(eps=(.0002,.0015)))),
     ('drop s<50 table',dict(mask=S0>.05)),('drop s<60 table',dict(mask=S0>.06)),('drop s<70 table',dict(mask=S0>.07)),('no late runs',dict(mask=grp<3)),('no mid runs',dict(mask=grp!=2)),('only late',dict(mask=grp==3)),
     ('120w only',dict(h=(0,))),('18+54',dict(h=(1,2))),('120+18',dict(h=(0,1)))]
    for lab,kw in V:
        for tag,n in(('A',1.),('B',.987)): line(tag+' '+lab,profile(N,T,**{**dict(prior=PR,norm120=n),**kw}))
    print(time.time()-t)
