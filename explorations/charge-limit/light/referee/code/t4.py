# regrid a state: in out Nx Ny cx cy ; solve at same (q,a)
from sol import *
def ev(s): return None if s=='-' else tuple(float(v) for v in s.split(','))
def regrid(fn,out,Nx,Ny,cx,cy,q=None,a=None,tol=1e-7):
    u,q0,a0,sp=load(fn);g0=mk(*sp);g=mk(Nx,Ny,cx,cy);t=time.time();p=Prob(g,1)
    u,q,a,ok=p.newton(interp(g0,u,g),q0 if q is None else q,a0 if a is None else a,tol=tol);d=diag(g,u,q,a)
    print(f"{out} {g.spec} q/qW {float(q)/2:.6f} a {float(a):.4f} ok {ok} it {len(p.hist)} O2 {d['O2']:.5f} K {d['K']:.3f} at {d['xK']:.4f} {d['yK']:.4f} xi2 {d['xi2']:.1e} gm {p.hist[-1][2]} t {time.time()-t:.0f}",flush=True)
    if ok: save(out,g,u,q,a)
    return ok
if __name__=='__main__':
    v=sys.argv; regrid(v[1],v[2],int(v[3]),int(v[4]),ev(v[5]),ev(v[6]))
