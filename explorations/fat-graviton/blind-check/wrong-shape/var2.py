"""Extra variations on fat.py: expected (Asimov/toys) sensitivity, free 120w level, thickness, amplitude fit."""
import sys;sys.path.insert(0,sys.argv[1])
from fat import *
N,T=tabs(); t=time.time()
for lab,n in(('A',1.),('B',.987)):
    f=Fit(N,PR,norm120=n); r=f.fit(); m,_=f.model(r.x)
    # Asimov: data = model exactly, priors centred on the fit
    pa=dict(zip(('s','eps','g','x','y'),zip(r.x,f.pr[:,1])))
    q=profile(N,T,prior=pa,norm120=n,Yd=m); line(lab+' expected (Newton-exact data)',q)
    for L in(.025,.03,.035,.04):
        t1=Tab(fat(L)); r1=f.fit((t1,),free=(np.array([0.]),np.array([.5])),p0=r.x); C=np.linalg.inv(r1.jac.T@r1.jac); print('  L=%g um, best amplitude of the fat-graviton term (theory=1): %.2f +- %.2f'%(L*1e3,r1.x[5],C[5,5]**.5))
    rng=np.random.default_rng(1); o=[]
    s_all=np.sqrt(E**2+(DS[:,None]*f.model(r.x)[1])**2)
    from contextlib import nullcontext
    k=[i for i,L in enumerate(LS) if .015<=L<=.066]; LSk=LS[k]
    for j in range(12):
        ff=Fit(N,{a:(r.x[i]+rng.normal()*f.pr[i,1],f.pr[i,1]) for i,a in enumerate(('s','eps','g','x','y'))},norm120=n,Yd=m+rng.normal(size=m.shape)*s_all)
        c0=2*ff.fit().cost; c=np.array([2*ff.fit((T[i],),fix=(1.,),p0=r.x).cost for i in k]); x=np.linspace(15,65,1001); y=CubicSpline(LSk*1e3,c)(x); b=min(c0,y.min()); g=np.where((y>b+6.17)&(x>x[y.argmin()]))[0]; o.append(x[g[0]] if len(g) else 99)
    print('  toys: 6.17 limits',np.sort(o).round(1)); print(time.time()-t,flush=True)
class F120(Fit):  # 120w level floating with a prior: folded in through the overcut-like extra parameter
    pass
for sig in(.004,.013,1.):
    # profile 120w level on a grid with penalty
    best=[]
    for n in np.arange(.965,1.0151,.0025):
        f=Fit(N,PR,norm120=n); p=PR and None; pen=((n-1)/sig)**2
        r0=f.fit(); c=[]; p=r0.x
        for tt in T[:16]: r=f.fit((tt,),fix=(1.,),p0=p); p=r.x; c.append(2*r.cost+pen)
        best.append([2*r0.cost+pen]+c)
    b=np.array(best); g=np.arange(.965,1.0151,.0025); pr=np.array([CubicSpline(g,b[:,i])(np.linspace(g[0],g[-1],2001)).min() for i in range(b.shape[1])])
    x=np.linspace(1,75,7401); y=CubicSpline(LS[:16]*1e3,pr[1:])(x); i=y.argmin(); print('120w level free, sigma',sig,'chi2N %.2f best L %.1f drop %.2f limits'%(pr[0],x[i],pr[0]-y[i]),[round(x[i+np.where(y[i:]>y[i]+lv)[0][0]],1) for lv in(6.17,3.84)],flush=True)
print(time.time()-t)
