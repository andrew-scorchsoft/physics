# smooth-profile hairy solutions, adaptive continuation in a
from pde import *; from t3 import ax; from ir import scale_sol,frame
import sys,time,pickle
De=int(sys.argv[1]);q=float(sys.argv[2]);a0=float(sys.argv[3]);a1=float(sys.argv[4]);nz,ny=int(sys.argv[5]),int(sys.argv[6]);m=float(sys.argv[7]);h=float(sys.argv[8])
s1,E=scale_sol(a0,q,De,nz); s=S2(nz,ny,De,q,m); A=s.ads(); U=A.copy(); g=np.repeat(s.frac**2,nz)
for f in range(nf): U[f]=A[f]+g*(np.tile(E[f],ny)-A[f])
U[5]=np.repeat(s.frac,nz)*np.tile(E[5],ny)
def rep(U,a,E):
    i=s.info(U,a); ph=ax(s,U[6]); J=np.argmax(i['K'].reshape(ny-1,nz-1).max(1))+1
    P,T,d=frame(s,U,a); Px=np.array([P.reshape(ny-1,nz-1)[k,-1] for k in range(ny-1)]); F2=i['d']['F2']
    kie=s1.info(E,a)['K'].max()
    k2=ph>0
    print('De',De,'q',q,'a %.4f'%a,nz,ny,'xi2max %.1e'%i['xi2'],'Kmax %.2f at R=%.3g; Kmax scale-inv %.2f'%(i['K'].max(),s.R[J],kie),'max Phi_ax %.4f IR %.4f'%(ph.max(),ph[-1]),'negF2max %.3f'%(-F2).max(),flush=True)
    pickle.dump((U,a,q,De,nz,ny,m,E),open('sm_D%d_q%g_%d_%d_a%.3f.pkl'%(De,q,nz,ny,a),'wb'))
r=s.solve(U,a0,itmax=30)
if r is None: print('initial fail'); sys.exit()
U=r[0]; a=a0; rep(U,a,E); Up=None
while a<a1-1e-9:
    an=min(a1,a+h); e=s1.solve(E,an); g=U if Up is None else U+(U-Up)*(an-a)/(a-ap)
    r=s.solve(g,an,itmax=12) if e else None
    if r is None or np.abs(r[0][6]).max()<.05:
        h/=2
        if h<2e-3: print('stopped at a=',a,'1D ok' if e else '1D failed'); break
        continue
    Up,ap=U,a; U=r[0];a=an;E=e[0]; rep(U,a,E); h*=1.25
