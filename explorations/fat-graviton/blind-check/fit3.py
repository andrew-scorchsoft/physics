import sys,os,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from fat3 import *
LS=np.r_[20,35,np.arange(45,130,4),np.arange(130,200,10),np.arange(200,301,20)]*1e-3
PR=dict(s=(.00305,.0014),eps=(.0002,.0004),g=(1.,.0047),x=(0,.004),y=(0,.003))
def scan(T,N,f):
    r0=f.fit(); c0=2*r0.cost;p=r0.x;c=[]
    for t in T: r=f.fit((t,),fix=(1.,),p0=p);p=r.x;c.append(2*r.cost)
    return c0,np.array(c),r0
def lims(c0,c):
    x=np.linspace(LS[0]*1e3,LS[-1]*1e3,28001); y=CubicSpline(LS*1e3,c)(x); i=y.argmin(); mn=min(y[i],c0)
    o=[]
    for lv in(6.17,3.84):
        j=np.where((y>mn+lv)&(x>=x[i]))[0]; o.append(x[j[0]] if len(j) else np.nan)
    return x[i],c0-y[i],o
def line(lab,c0,c): b,d,o=lims(c0,c); print('%-32s chi2N %.2f  best L>0 at %5.1f, improvement %6.3f  L95: %.1f (6.17) %.1f (3.84)'%(lab,c0,b,d,*o),flush=True)
def build():
    return Tab(newton()),[Tab3(L) for L in LS]
if __name__=='__main__':
    t=time.time(); N,T=build(); print('tables',round(time.time()-t,1))
    for tag,n in(('A',1.),('B',.987)):
        f=Fit(N,PR,norm120=n); c0,c,r=scan(T,N,f); line(tag+' main',c0,c)
        print('  ',[(round(L*1e3),round(x-c0,2)) for L,x in zip(LS,c)])
        m,_=f.model(r.x); pa=dict(zip(('s','eps','g','x','y'),zip(r.x,f.pr[:,1])))
        fe=Fit(N,pa,norm120=n,Yd=m); a0,a,_=scan(T,N,fe); line(tag+' expected, no signal',a0,a)
        for i in(4,7,10,13):
            q=f.fit((T[i],),free=(np.array([0.]),np.array([.5])),p0=r.x); C=np.linalg.inv(q.jac.T@q.jac); print('   L=%g amplitude of deviation (theory=1) %.2f +- %.2f'%(LS[i]*1e3,q.x[5],C[5,5]**.5))
    pv=lambda **k:{**PR,**k}
    V=[('no s0 prior',dict(prior=pv(s=(.00305,.1)))),('s0 centre 3.9',dict(prior=pv(s=(.0039,.0014)))),('s0 centre 0 (table literal)',dict(prior=pv(s=(0.,.0014)))),
     ('no run offsets',dict(off=OFF*0)),('offsets x0.8',dict(off=OFF*.8)),('offsets x1.2',dict(off=OFF*1.2)),('no scale prior',dict(prior=pv(g=(1.,.1)))),
     ('eps sigma 1.5',dict(prior=pv(eps=(.0002,.0015)))),('ds x0',dict(dsfac=0.)),('ds x2',dict(dsfac=2.)),
     ('drop s<50',dict(mask=S0>.05)),('drop s<60',dict(mask=S0>.06)),('drop s<70',dict(mask=S0>.07)),
     ('no early',dict(mask=grp>1)),('no mid',dict(mask=grp!=2)),('no late',dict(mask=grp<3)),('only late',dict(mask=grp==3)),('120w only',dict(h=(0,))),('18+54',dict(h=(1,2)))]
    for lab,kw in V:
        for tag,n in(('A',1.),('B',.987)):
            c0,c,_=scan(T,N,Fit(N,**{**dict(prior=PR,norm120=n),**kw})); line(tag+' '+lab,c0,c)
    g=np.arange(.965,1.0151,.0025); S=[scan(T,N,Fit(N,PR,norm120=n)) for n in g]; x=np.linspace(g[0],g[-1],2001)
    line('120w level free',CubicSpline(g,[q[0] for q in S])(x).min(),CubicSpline(g,np.array([q[1] for q in S]))(x).min(0))
    print(round(time.time()-t,1))
