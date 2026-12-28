# solve target (q,a) from state on a chosen grid w/ chosen reference; args state out qfrac a Nx Ny cx cy ref
from sol import *
from t4 import ev
def run(fn,out,qf,a,Nx,Ny,cx,cy,rf,vb=1,tol=1e-8):
    u,q0,a0,sp=load(fn);g0=mk(*sp);g=mk(Nx,Ny,cx,cy);t=time.time()
    if rf=='ads': pass
    else:
        ur,_,_,sr=load(rf); g.setref(interp(mk(*sr),ur,g))
    p=Prob(g,vb);u,q,a,ok=p.newton(interp(g0,u,g),2*qf if qf else q0,a or a0,tol=tol);k=Kpeak(g,u,q,a)
    print(f"{out} {g.spec} ref {rf} q/qW {q/2:.5f} a {a} ok {ok} it {len(p.hist)} O2 {k[3]:.6f} K {k[0]:.3f} y {k[1]:.4f} maxxi2 {k[2]:.1e} t {time.time()-t:.0f}",flush=True)
    if ok: save(out,g,u,q,a)
    return ok
if __name__=='__main__':
    v=sys.argv;run(v[1],v[2],float(v[3]),float(v[4]),int(v[5]),int(v[6]),ev(v[7]),ev(v[8]),v[9])
