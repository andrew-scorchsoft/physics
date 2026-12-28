# The paper's set-up as published: x,y on unit square, AdS reference, plain Chebyshev NxN. Continue in a at q_W, then lower q at fixed a.
from sol import *
Nx,Ny=int(sys.argv[1]),int(sys.argv[2]);step=float(sys.argv[3]);targets=[float(s) for s in sys.argv[4].split(',')];Tmax=float(sys.argv[5])
T=np.load(BASE+'/state/Otrue.npz');t=time.time()
u,q,a,sp=load('mw_a8.05');g=mk(Nx,Ny);p=Prob(g,1);u,_,_,ok=p.newton(interp(mk(*sp),u,g),2.,8.05,tol=1e-6);assert ok
sols={};H=[(8.05,u)];out=[]
def gmaxK(u,q,a): d=diag(g,u,q,a);return d['K'],d['xi2'],d['O2'],d['yK']
for b in [8.2,8.35,8.5,8.6,8.7,8.8,8.9,9.,9.1,9.2,9.3,9.4,9.5,9.6,9.7,9.8,9.9,10.,10.1,10.2,10.3,10.5,10.75,11.]:
    gs=H[-1][1] if len(H)<2 else H[-1][1]+(H[-1][1]-H[-2][1])*LD((b-H[-1][0])/(H[-1][0]-H[-2][0]))
    v,_,_,ok=p.newton(gs,2.,b,tol=1e-6,maxit=12)
    if not ok: print(f'{Nx}x{Ny} q_W: NO CONVERGENCE at a={b}');break
    k=gmaxK(v,2.,b);H=[H[-1],(b,v)];sols[b]=v;print(f'{Nx}x{Ny} q_W a {b} O2 {k[2]:.5f} maxK {k[0]:.1f} y {k[3]:.3f} xi2 {k[1]:.1e}',flush=True)
    if k[1]>1e4 or b>=max(targets)+1e-9 and Tmax<0: break
if Tmax<0: sys.exit()
for a in targets:
    if a not in sols: continue
    H=[(1.,sols[a])];k=gmaxK(sols[a],2.,a);L_=[(1.,k[0],k[1])]
    for j in range(1,400):
        f=1-step*j;gs=H[-1][1] if len(H)<2 else 2*H[-1][1]-H[-2][1]
        v,_,_,ok=p.newton(gs,2*f,a,tol=1e-6,maxit=12)
        if not ok: break
        k=gmaxK(v,2*f,a);L_.append((f,k[0],k[1]));H=[H[-1],(f,v)]
        if k[1]>1e4 or time.time()-t>Tmax: break
    L_=np.array(L_);print(f'--- {Nx}x{Ny} a={a}: last converged q/qW {L_[-1,0]:.4f} fail at {f:.4f} ({"nonconv" if not ok else "stopped"}); maxK first {L_[0,1]:.0f} last {L_[-1,1]:.0f}')
    for lim in(1e-2,1.,1e9):
        M=L_[L_[:,2]<lim]
        if len(M)>4:
            for n in(4,8):
                s=np.polyfit(M[-n:,0],1/M[-n:,1],1);print(f'   xi2<{lim:g}: down to q {M[-1,0]:.4f} K {M[-1,1]:.0f}; linear 1/K extrap (last {n}) q_min={-s[1]/s[0]:.4f}',flush=True)
    np.savetxt(BASE+f'/state/paper_{Nx}_{Ny}_a{a}.dat',L_)
    print(f'   t {time.time()-t:.0f}',flush=True)
