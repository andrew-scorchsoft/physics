import time;from bvp import *;from shoot import *
D_.setp(8,1.02,1e-12);o=D_.triple(.25,.36,0.75*8,.95*8,45);print(o)
tr=D_.traj(o[0],o[2]);t=time.time()
for n,a,L in ((16,.3,1e6),(24,.3,1e8),(30,.2,1e10)):
    T=np.log1p(L/a);s=Sol(8,a,np.linspace(0,T,int(T/0.8)+1),n)
    if n==16: u,q=from_shoot(s,tr,8,1.02)
    else: u,q=S.interp(s),S.q
    S=s.solve(u,q,'q',8*1.02,verb=n==16);print(S and S.info(),time.time()-t)
