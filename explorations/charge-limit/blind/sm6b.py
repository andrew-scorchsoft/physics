from pde import *; from t3 import ax; from ir import scale_sol
import pickle
for a0 in (.72,.8):
  nz,ny,De,q=16,24,6,6.; s1,E=scale_sol(a0,q,De,nz); 
  for m in (3,4):
    s=S2(nz,ny,De,q,m); A=s.ads()
    for R0 in (3,30,300):
        g=np.repeat(np.where(np.isinf(s.R),1.,1/(1+R0/np.maximum(s.R,1e-12))),nz); U=A.copy()
        for f in range(nf): U[f]=A[f]+g*(np.tile(E[f],ny)-A[f])
        U[5]=np.repeat(s.frac,nz)*(U[5]/np.maximum(1e-9,g)*g+(1-g)*a0)
        U[:,s.uv]=A[:,s.uv]
        r=s.solve(U,a0,itmax=25)
        if r is None: print(a0,m,R0,'no convergence',flush=True); continue
        i=s.info(r[0],a0); ph=ax(s,r[0][6]); print('De 6 q=qW smooth a',a0,'m',m,'R0',R0,'xi2 %.1e Kmax %.1f'%(i['xi2'],i['K'].max()),'max Phi',ph.max(),'IR',ph[-1],flush=True); break
