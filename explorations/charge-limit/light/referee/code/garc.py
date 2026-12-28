# AdS-reference gauge, arclength in q at fixed a, with recentred/clustered grid. args: state a-prefix Nx Ny dx dy steps dq0
from sol import *
fn,pre,Nx,Ny,dx,dy,ms,dq0=sys.argv[1:9];Nx,Ny,ms=int(Nx),int(Ny),int(ms);dx,dy,dq0=float(dx),float(dy),float(dq0)
u,q,a,sp=load(fn);g0=mk(*sp)
def pk(g,u,f):
    v=u[f].reshape(g.nx,g.ny).astype(float);i=np.unravel_index(v.argmax(),v.shape);return v[i],float(g.X.x[i[0]]),float(g.Y.x[i[1]])
c=round(pk(g0,u,1)[2]+.002,4);g=mk(Nx,Ny,(0.,dx),(c,dy));u=interp(g0,u,g);p=Prob(g,1);t=time.time()
def rep(u,q):
    k=Kpeak(g,u,q,a);P=pk(g,u,1);P4=pk(g,u,3);J=g.metric if 0 else None
    print(f"a {a} q/qW {q/2:.6f} maxQ2 {P[0]:.4f} y {P[2]:.4f} maxQ4 {P4[0]:.3f} x {P4[1]:.3f} K {k[0]:.1f} O2 {k[3]:.6f} xi2 {k[2]:.1e} it {len(p.hist)} t {time.time()-t:.0f}",flush=True)
u,_,_,ok=p.newton(u,q,a,tol=1e-7);assert ok;rep(u,q)
v,_,_,ok=p.newton(u,q-2*dq0,a,tol=1e-7);assert ok;rep(v,q-2*dq0);H=[(u,q),(v,q-2*dq0)];ds=None
for it in range(ms):
    du=H[-1][0]-H[-2][0];dl=H[-1][1]-H[-2][1];nm=float(np.sqrt((du**2).sum()/g.n+dl**2));ds=nm if ds is None else ds
    tan=((du/LD(nm)).astype(float),dl/nm)
    v,q1,_,ok=p.newton(H[-1][0]+tan[0]*LD(ds),H[-1][1]+tan[1]*ds,a,par='q',tan=tan,ref=H[-1],ds=ds,tol=1e-7,maxit=8)
    if not ok:
        ds/=2;print('  cut',ds,p.hist[-1][:2],flush=True)
        if ds<1e-5: break
        continue
    H=[H[-1],(v,float(q1))];rep(v,float(q1));save(pre,g,v,float(q1),a);n=len(p.hist);ds*=1.5 if n<=4 else .7 if n>=7 else 1
