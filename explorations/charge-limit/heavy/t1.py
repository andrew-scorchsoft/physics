from fd2 import *; import time
y=ygrid(61); g=G2(20,y,2,2.); U=g.ads(); a=1.
t=time.time(); r=g.newton(U,1.,verb=1); print('time',time.time()-t); U=r[0]
print(g.diag(*r))
for a in (2.5,4,5,6,6.4): r=g.newton(U,a); U=r[0]; print(g.diag(*r),flush=True)
np.savez('bare_t.npz',U=U)
