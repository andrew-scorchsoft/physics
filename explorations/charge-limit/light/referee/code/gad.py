# AdS-reference gauge with adaptive clustering. args: state par target h0 pre Nx Ny tmax
from sol import *
fn,par,tg,h,pre,Nx,Ny,tmax=sys.argv[1:9];tg,h,tmax=float(tg),float(h),float(tmax);Nx,Ny=int(Nx),int(Ny)
u,q,a,sp=load(fn);g=mk(*sp);lam=q/2 if par=='q' else a;t=time.time()
def pk(g,u,f=1):
    v=u[f].reshape(g.nx,g.ny).astype(float);i=np.unravel_index(v.argmax(),v.shape);return v[i],float(g.X.x[i[0]]),float(g.Y.x[i[1]])
def grid(g,u):
    P=pk(g,u);P=P if P[0]>1.2 else (1.2,0,.83); return mk(Nx,Ny,(0.,min(.1,.35/P[0]**.8)),(round(P[2]+.002,4),max(min(.03,.17/P[0]),.0008)))
G=grid(g,u);prev=None;cur=(lam,interp(g,u,G));first=True
while True:
    b=cur[0] if first else cur[0]+h; 
    if (b-tg)*np.sign(h)>0: b=tg
    gs=cur[1] if prev is None else cur[1]+(cur[1]-prev[1])*LD((b-cur[0])/(cur[0]-prev[0]))
    p=Prob(G,1);v,_,_,ok=p.newton(gs,2*b if par=='q' else q,b if par=='a' else a,tol=1e-7,maxit=9)
    if not ok:
        print(f'   no convergence at {par}={b:.6f} (step {h})',flush=True);h/=2
        if abs(h)<(4e-5 if par=='q' else 4e-3) or time.time()-t>tmax: break
        continue
    Q,A=(2*b,a) if par=='q' else (q,b);k=Kpeak(G,v,Q,A);P=pk(G,v);P4=pk(G,v,3)
    print(f"AdS-gauge {G.spec[2]} {G.spec[3]} q/qW {Q/2:.6f} a {A:.4f} maxQ2 {P[0]:.3f} 1/Q2 {1/P[0]:.5f} y {P[2]:.4f} maxQ4 {P4[0]:.2f} K {k[0]:.1f} O2 {k[3]:.5f} xi2 {k[2]:.1e} it {len(p.hist)} t {time.time()-t:.0f}",flush=True)
    save(pre,G,v,Q,A)
    if b==tg or time.time()-t>tmax: break
    if first: first=False;cur=(b,v);continue
    N=grid(G,v);prev=(cur[0],interp(G,cur[1],N));cur=(b,interp(G,v,N));G=N
    if len(p.hist)<=4: h*=1.4
