# Phi=0: K(a) for the Einstein-Maxwell branch, resolved grid with re-referencing
from sol import *
fn='em625_36_40';u,q,a,sp=load(fn);g0=mk(*sp);g=mk(40,90,(0.,.15),(.78,.08));u=interp(g0,u,g);p=Prob(g,1);H=[]
for b in [6.5,7,7.4,7.6,7.8,7.9,7.95,8.0,8.02,8.04]:
    gs=u if len(H)<2 else H[-1][1]+(H[-1][1]-H[-2][1])*LD((b-H[-1][0])/(H[-1][0]-H[-2][0]))
    v,_,_,ok=p.newton(gs,2.,b,tol=1e-7,maxit=12)
    if not ok: print('FAIL',b);break
    k=Kpeak(g,v,2.,b);print(f'EM a {b} K {k[0]:.1f} y {k[1]:.3f} xi2 {k[2]:.1e}',flush=True);H=(H+[(b,v)])[-2:];u=v;g.setref(v)
