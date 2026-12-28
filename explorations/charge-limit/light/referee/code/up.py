# continue in a at fixed q on mapped grid: start-state, prefix, a-list
from sol import *
fn,pre=sys.argv[1:3]; al=[float(s) for s in sys.argv[3].split(',')]
u,q,a,sp=load(fn);g=mk(*sp);
if len(sys.argv)>4: g.setref(u if sys.argv[4]=='self' else loadr(fn))
p=Prob(g,1);t=time.time();H=[(LD(a),u)]
for b in al:
    def go(b):
        gs=H[-1][1] if len(H)<2 else H[-1][1]+(H[-1][1]-H[-2][1])*(LD(b)-H[-1][0])/(H[-1][0]-H[-2][0])
        u1,_,_,ok=p.newton(gs,q,b,tol=1e-7); 
        if ok: H.append((LD(b),u1))
        return ok
    st=b-float(H[-1][0]); 
    while abs(float(H[-1][0])-b)>1e-12:
        c=float(H[-1][0])+st
        if (c-b)*np.sign(st)>-1e-9: c=b
        if not go(c):
            st/=2; print('  halve',st,p.hist[-1],flush=True)
            if abs(st)<2e-3: sys.exit('stuck')
    u=H[-1][1];k=Kpeak(g,u,q,b);print(f"q/qW {q/2:.5f} a {b} O2 {k[3]:.4f} K {k[0]:.2f} y {k[1]:.4f} xi2 {k[2]:.1e} it {len(p.hist)} t {time.time()-t:.0f}",flush=True)
    save(f'{pre}_a{b}',g,u,q,b); H=H[-3:]
