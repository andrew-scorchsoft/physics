# continuation in R on the refined-corner grid
from hv import *
N=int(sys.argv[1]); G0,q0,a0,z0=load(sys.argv[2]); kw=eval(sys.argv[3]); hist=[]; qs=[None,None]
for R in map(float,sys.argv[4:]):
    f0=G0.R
    while True:
        p=auto(R,N); p.update(kw); t=time.time(); G=build(**p); same=all(G.par[k]==G0.par[k] for k in ('s2','s3','s4','psm','ka','kb','N')) and all(abs(G.cb[i]-G0.cb[i])<1e-9 for i in range(len(G.cb)))
        q=transfer(G0,q0,G) if same else {nm:evalpts(G0,q0,e) for nm,e in G.els.items()}
        if len(hist)>1: (r1,a1,z1),(r2,a2,z2)=hist[-2:]; f=(R-r2)/(r2-r1); ag,zg=a2+f*(a2-a1),z2+f*(z2-z1)
        else: ag,zg=a0*np.sqrt((R*R*84+60)/(G0.R**2*84+60)),z0
        if len(hist)>1 and same and qs[0] is not None:
            qq=transfer(qs[1],qs[0],G); f=(R-G0.R)/(G0.R-qs[1].R); q={k:q[k]+f*(q[k]-qq[k]) for k in q}
        q,a,zh,ok=newton(G,q,ag,zg,verbose=0,maxit=16,cap=.5); 
        if ok: break
        print('fail',R,flush=True); R=(R+G0.R)/2
        if abs(R/G0.R-1)<.01: sys.exit()
    X=G.xi(q); m=max(X,key=X.get); print(f'{R:.6g} {a:.8f} {zh:.7f} {X[m]:.1e} {m} hole:{max(v for k,v in X.items() if k[0] in "TAN"):.1e} c={a*a-84*R*R:.4f} t{time.time()-t:.0f}',flush=True)
    save(G,q,a,zh,f'h_R{R:.6g}_N{N}.pkl'); qs=[q0,G0] if same else [None,None]; G0,q0,a0,z0=G,q,a,zh; hist.append((R,a,zh))
