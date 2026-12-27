"""Random search: how far can a negative-energy vacuum bubble shrink? r''= sum of bumps, r'(inf)=1 exactly (mu=0) ."""
from bub import *
from multiprocessing import Pool
bump=lambda x:np.where(np.abs(x)<1,np.exp(1-1/np.maximum(1e-12,1-np.minimum(1,x*x))),0.)
xs=np.linspace(-1,1,20001);I=np.trapezoid(bump(xs),xs)
def mk(par):
    c,w,am=par
    def r(l): return sum(a*bump((l-ci)/wi) for ci,wi,a in zip(c,w,am))
    return r
def draw(rng):
    q0=rng.uniform(-.3,.45);w0=10**rng.uniform(-1.,.5)
    k=rng.integers(2,4);c=[0.];w=[w0];am=[q0]
    pos=w0*rng.uniform(.3,1.);tot=q0*w0*I/2
    amps=rng.uniform(.3,3.,k);
    dr=np.zeros(k);dr[0]=rng.uniform(.8,3.)
    if k==3: dr[1]=rng.uniform(-1.5,1.)
    dr[-1]=1-tot-dr[:-1].sum()
    for j in range(k):
        wi=10**rng.uniform(-1,.3) if j==0 else 10**rng.uniform(-.5,.6)
        ci=pos+wi;c.append(ci);w.append(wi);am.append(dr[j]/(wi*I));pos=ci+wi*rng.uniform(.5,2)
    return c,w,am
def init(par,L=60.):
    rp=mk(par);y0=[1.,0.,0.,1.];br=sorted(set([0.,L]+[max(0,c-w) for c,w in zip(*par[:2])]+[c+w for c,w in zip(*par[:2])]))
    for p,q in zip(br[:-1],br[1:]):
        if q-p<1e-9: continue
        def g(l,y):
            r,p_,f,g_=y;k=rp(l);return [p_,k,g_,-(2*p_/r*g_+(2*k/r-(1-p_*p_)/r**2)*f)]
        so=solve_ivp(g,[p,q],y0,method='RK45',rtol=1e-8,atol=1e-10,max_step=(q-p)/10)
        if (so.y[2][1:]<=0).any() or (so.y[0]<.05).any() or (so.y[1]<-.9).any(): return None
        y0=list(so.y[:,-1])
    r,p,f,g_=y0;fr=g_/p;return 2*r*(1-p*p)/2-fr*r*r/(f+fr*r)
def ev(par,N=700,L=7.,tm=3.):
    h=L/N;x=(np.arange(N)+.5)*h
    R,F,E=data(mk(par),x,[max(0,c-w) for c,w in zip(*par[:2])]+[c+w for c,w in zip(*par[:2])]+[60.])
    if (F<=0).any(): return None
    o,y=run(R,F,x,tm,rec=8);q=[v for v in o if v[0]!='blowup']
    rb=np.array([v[2] for v in q]);j=int(np.nanargmin(rb));return rb[j],q[j][1],rb[-1],any(v[4] for v in q),q[j][5],o[-1][0]=='blowup'
def work(seed):
    rng=np.random.default_rng(seed);out=[];cnt=0
    for _ in range(700):
        par=draw(rng)
        try:E=init(par)
        except Exception: E=None
        if E is None or not(-30<E<30): continue
        if E>0 and rng.random()>.15: continue
        try:r=ev(par)
        except Exception as e: r=None
        if r: out.append((E,)+r+(par,))
    return out
if __name__=='__main__':
    import pickle
    with Pool(4) as p: res=sum(p.map(work,range(16)),[])
    pickle.dump(res,open('search.pkl','wb'))
    neg=[r for r in res if r[0]<0];pos=[r for r in res if r[0]>0]
    print("negative E:",len(neg)," positive:",len(pos))
    print("neg: trapped",sum(r[4] for r in neg)," blowups",sum(r[6] for r in neg)," shrank initially",sum(r[1]<.9999 for r in neg))
    print("pos: trapped",sum(r[4] for r in pos)," collapse",sum(r[1]<.2 for r in pos))
    for r in sorted(neg,key=lambda r:r[1])[:15]: print("E=%.3f rb_min=%.4f tau=%.3f end=%.3f trapped=%s con=%.1e blow=%s"%r[:7],[np.round(v,3).tolist() for v in r[7]])
