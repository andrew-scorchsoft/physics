# AdS-reference gauge: track peak of Q2, Q4 on axis as (a,q) moves; adaptive y-centre. args: state path('a'|'q') list Nx Ny dx dy prefix
from sol import *
fn,par,ls,Nx,Ny,dx,dy,pre=sys.argv[1:9];Nx,Ny=int(Nx),int(Ny);dx,dy=float(dx),float(dy)
u,q,a,sp=load(fn);g0=mk(*sp);t=time.time()
def pk(g,u,f):
    v=u[f].reshape(g.nx,g.ny).astype(float);i=np.unravel_index(v.argmax(),v.shape);return v[i],float(g.X.x[i[0]]),float(g.Y.x[i[1]])
c=round(pk(g0,u,1)[2] if pk(g0,u,1)[0]>1.2 else 0.82,3);g=mk(Nx,Ny,(0.,dx),(c,dy));u=interp(g0,u,g);p=Prob(g,1);H=[]
for b in [float(s) for s in ls.split(',')]:
    Q,A=(2*b,a) if par=='q' else (q,b); 
    gs=u if len(H)<2 else H[-1][1]+(H[-1][1]-H[-2][1])*LD((b-H[-1][0])/(H[-1][0]-H[-2][0]))
    v,_,_,ok=p.newton(gs,Q,A,tol=1e-7,maxit=10)
    if not ok: print('FAIL',b,p.hist[-1]);break
    k=Kpeak(g,v,Q,A);P=pk(g,v,1);P4=pk(g,v,3);H.append((b,v));H=H[-2:];u=v
    print(f"AdS-gauge {g.spec} q/qW {Q/2:.5f} a {A} maxQ2 {P[0]:.4f} at {P[1]:.3f},{P[2]:.4f} maxQ4 {P4[0]:.3f} at {P4[1]:.3f} K {k[0]:.1f} O2 {k[3]:.6f} xi2 {k[2]:.1e} it {len(p.hist)} t {time.time()-t:.0f}",flush=True)
    save(f'{pre}_{par}{b}',g,v,Q,A)
