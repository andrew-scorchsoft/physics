from sol import *
from scipy.interpolate import interp1d
Nx,Ny=int(sys.argv[1]),int(sys.argv[2]); t=time.time();g=mk(Nx,Ny);p=Prob(g,1);u=ads(g)
u0=None
for a in(2.,4.,5.,5.7,6.25):
    u1,q,a,ok=p.newton(u if u0 is None else u+(u-u0)*0,2.,a,tol=1e-8); d=diag(g,u1,2,a); print('EM a',a,ok,len(p.hist),'K',d['K'],d['yK'],'xi2',d['xi2'],round(time.time()-t));u=u1
save(f'em625_{Nx}_{Ny}',g,u,2.,6.25)
# branch switch: fix mean of Q7
X,Y=g.xg.astype(float),g.yg.astype(float)
tu=np.zeros((7,g.n));tu[6]=1; ref=u.copy()
u[6]=0.01*(1-Y**2)
m=0.01*float((1-Y**2).mean())
for m in(1e-3,0.1,0.5):
    if m>1e-3: u=u.copy();u[6]*=m/mo
    u,q,a,ok=p.newton(u,2.,6.27 if m==1e-3 else a,par='a',tan=(tu,0.),ref=(ref*0,0.),ds=m,tol=1e-8);mo=m
    d=diag(g,u,q,a);print('hair mean',m,ok,'a',float(a),'O2',d['O2'],'K',d['K'],len(p.hist),flush=True)
save(f'h0_{Nx}_{Ny}',g,u,2.,a)
