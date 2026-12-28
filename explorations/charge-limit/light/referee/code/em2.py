# Einstein-Maxwell K(a): global max on grid as well as on-axis peak
from sol import *
fn='em625_36_40';u,q,a,sp=load(fn);g0=mk(*sp);g=mk(40,110,(0.,.15),(.8,.08));u=interp(g0,u,g);p=Prob(g,1);H=[]
for b in [6.25,6.5,6.75,7,7.2,7.4,7.5,7.6,7.7,7.8,7.85,7.9,7.95,8.0,8.02,8.04]:
    gs=u if len(H)<2 else H[-1][1]+(H[-1][1]-H[-2][1])*LD((b-H[-1][0])/(H[-1][0]-H[-2][0]))
    v,_,_,ok=p.newton(gs,2.,b,tol=1e-7,maxit=12)
    if not ok: print('FAIL',b);break
    k=Kpeak(g,v,2.,b);d=diag(g,v,2.,b);print(f"EM a {b} Kaxis {k[0]:.1f} y {k[1]:.3f} Kmax {d['K']:.1f} at {d['xK']:.3f},{d['yK']:.3f} |Phi| {abs(float(np.abs(v[6]).max())):.1e} xi2 {k[2]:.1e}",flush=True);H=(H+[(b,v)])[-2:];u=v
