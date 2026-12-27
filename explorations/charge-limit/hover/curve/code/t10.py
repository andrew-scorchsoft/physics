from hv import *
fn=sys.argv[1]; G0,q0,a0,z0=load(fn)
for kw in eval(sys.argv[2]):
    N=kw.pop('N'); fz=kw.pop('fixz',False); p=auto(G0.R,N); p.update(kw); t=time.time(); G=build(**p); q={nm:evalpts(G0,q0,e) for nm,e in G.els.items()}
    q,a,zh,ok=newton(G,q,a0,z0,verbose=0,maxit=20,cap=.5,fixz=fz); X=G.xi(q); m=sorted(X,key=X.get)[-3:]
    print(N,kw,fz,ok,'%.8f %.7f'%(a,zh),{k:float('%.0e'%X[k]) for k in m},'hole%.1e'%max(v for k,v in X.items() if k[0] in 'TAN'),'t%.0f'%(time.time()-t),flush=True)
    if ok: save(G,q,a,zh,f'y_R{G.R:.6g}_N{N}.pkl')
