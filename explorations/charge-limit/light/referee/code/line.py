from sol import *
fn,pre=sys.argv[1:3];qs=[float(s) for s in sys.argv[3].split(',')]
u,q,a,sp=load(fn);g=mk(*sp);rf=sys.argv[4]
g.setref(None if rf=='ads' else u if rf=='self' else loadr(fn) if rf=='same' else interp(mk(*load(rf)[3]),load(rf)[0],g))
p=Prob(g,1);H=[(q,u)];t=time.time()
for f in qs:
    Q=2*f;gs=H[-1][1] if len(H)<2 else H[-1][1]+(H[-1][1]-H[-2][1])*LD((Q-H[-1][0])/(H[-1][0]-H[-2][0]))
    u,_,_,ok=p.newton(gs,Q,a,tol=1e-7)
    if not ok: print('FAIL at',f,p.hist[-1]);break
    k=Kpeak(g,u,Q,a);H.append((Q,u));print(f"a {a} q/qW {f:.5f} K {k[0]:.3f} y {k[1]:.4f} O2 {k[3]:.6f} xi2 {k[2]:.1e} it {len(p.hist)} t {time.time()-t:.0f}",flush=True);save(f'{pre}_q{f}',g,u,Q,a)
