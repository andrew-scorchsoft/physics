from sc import *
Nx,Nt,Lam=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]); 
G=Grid(Nx,Nt,Lam); mu=lambda r:(1+r*r)**(-4.); u=np.zeros((6,G.nx,G.nt)); u[[0,1,2,4]]=1; hist=[]
for a in [0.001,.5,1,1.5,2,2.5,3,3.5,4,4.5,5,5.5,6,6.3,6.6,6.8,6.95]:
    if len(hist)>=3:
        (a0,u0),(a1,u1),(a2,u2)=hist[-3:]
        g=u0*(a-a1)*(a-a2)/((a0-a1)*(a0-a2))+u1*(a-a0)*(a-a2)/((a1-a0)*(a1-a2))+u2*(a-a0)*(a-a1)/((a2-a0)*(a2-a1))
    elif len(hist)==1: g=u.copy(); g[5]*=a/hist[0][0]
    else: g=u
    u,xi,st=solve(G,a,mu,g,verb=False); hist.append((a,u))
    if not st<1e-6: print('fail',a,st); break
    if a in(.5,3,5,6,6.95): print(a,xi,trap(G,u))
from numpy.polynomial import chebyshev as Ch
np.set_printoptions(precision=1,linewidth=200)
for k in range(6):
    cx=np.abs(Ch.chebfit(2*G.X-1,u[k],G.nx-1)).max(1); 
    y=np.concatenate([G.yh,-G.yh]); ct=np.abs(Ch.chebfit(y,np.concatenate([u[k].T,(-1 if k==33 else 1)*u[k].T]),2*G.nt-1)).max(1)[::2]
    print('TABFSa'[k],'X',cx[::3],'th',ct)
