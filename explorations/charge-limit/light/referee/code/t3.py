from sol import *
Nx,Ny=int(sys.argv[1]),int(sys.argv[2]); al=[float(s) for s in sys.argv[3].split(',')]; fn=sys.argv[4] if len(sys.argv)>4 else f'h0_{Nx}_{Ny}'
u,q,a,spec=load(fn); g0=mk(*spec); g=mk(Nx,Ny); 
if tuple(spec)!=(Nx,Ny,None,None): u=interp(g0,u,g)
p=Prob(g,1); t=time.time(); pr=None
if len(sys.argv)<=4: u,q,a,ok=p.newton(u,2.,a,tol=1e-8)
pr=(u,a)
hist=[(a,u)]
for b in al:
    # predictor: linear/quadratic extrapolation in a
    gs=hist[-1][1] if len(hist)<2 else hist[-1][1]+(hist[-1][1]-hist[-2][1])*(LD(b)-hist[-1][0])/(LD(hist[-1][0])-hist[-2][0])
    if len(hist)==1 and b>a and len(sys.argv)<=4:
        gs=u.copy(); gs[6]*=np.sqrt((b-6.2625)/(a-6.2625))
    u1,q,b1,ok=p.newton(gs,2.,b,tol=1e-7); d=diag(g,u1,2.,b); 
    print(f"a {b} ok {ok} it {len(p.hist)} O2 {d['O2']:.4f} K {d['K']:.2f} at x={d['xK']:.3f} y={d['yK']:.4f} xi2 {d['xi2']:.1e} t {time.time()-t:.0f}",flush=True)
    if not ok: print(p.hist);break
    save(f'qw_a{b}_{Nx}_{Ny}',g,u1,2.,b); hist.append((b,u1))
