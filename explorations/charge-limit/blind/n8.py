# published-type profile mu=a(1+r^2)^(-4) (n=8), Delta=2: horizon behaviour of R_kk
from pde import *; from t3 import ax; from ir import frame
import sys,pickle
nz,ny=int(sys.argv[1]),int(sys.argv[2]); q=2.;s=S2(nz,ny,2,q,1,prof=lambda R:(1+R*R)**-4.); U=s.ads()
for a in (1,2.5,4,5,6,6.4): 
    r=s.solve(U,a); 
    if r is None: print('bare fail',a); break
    U=r[0]
print('bare to',a,'xi2',s.info(U,a)['xi2'],flush=True)
# hairy
i=6*s.M+ (ny//3)*nz+nz-1; RR=s.R[ny//3]
for am in (.15,.3):
    V=U.copy(); V[6]=am*s.Z*np.repeat(np.exp(-np.minimum(s.R,30)**1),nz); V[6][s.dir]=0
    r=s.solve(V,6.4,extra=(i,.7*V.flat[i]),itmax=40)
    if r and np.abs(r[0][6]).max()>1e-3: break
print('hairy a',None if r is None else r[1])
if r:
    while r and r[1]<6.8 : 
        r2=s.solve(r[0],r[1],extra=(i,r[0].flat[i]+.05),itmax=20)
        if r2 is None: break
        r=r2; print(' a',r[1],'Phi max',np.abs(r[0][6]).max(),flush=True)
    U,a=r; inf=s.info(U,a); print('final a',a,'xi2',inf['xi2'],'Kmax',inf['K'].max(),'K IR',inf['K'].reshape(ny-1,nz-1)[-1])
    P,T,d=frame(s,U,a); P=P.reshape(ny-1,nz-1); gtt=-(d['g'][0,0]).reshape(ny-1,nz-1)
    R=s.R[1:]; ph=ax(s,U[6])[1:]; A=ax(s,U[5])[1:]
    # R_kk for unit-energy ray = P * R^2 (P computed at eta=1 with E=1 local; E/eta) ; lambda ~ 1/R
    print('R, R_kk(near axis), R_kk(z mid), Phi*R, p*R'); 
    for k in range(0,ny-1,2): print('%.4g %.5g %.5g %.5g %.5g'%(R[k],P[k,-1]*R[k]**2,P[k,nz//2]*R[k]**2,ph[k]*R[k],A[k]*R[k]))
