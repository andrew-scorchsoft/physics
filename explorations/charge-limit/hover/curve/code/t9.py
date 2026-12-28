from hv import *
fn=sys.argv[1]; G0,q0,a0,z0=load(fn)
for kw in eval(sys.argv[2]):
    p=dict(R=G0.R,N=16,M=16); p.update(kw); t=time.time(); G=build(**p); q,a,zh,ok=newton(G,transfer(G0,q0,G),a0,z0,verbose=0); X=G.xi(q)
    print(kw,ok,'%.9f %.7f'%(a,zh),{k:float('%.0e'%v) for k,v in X.items()},'t%.0f'%(time.time()-t),flush=True); save(G,q,a,zh,f'x_R{G.R:.6g}.pkl')
