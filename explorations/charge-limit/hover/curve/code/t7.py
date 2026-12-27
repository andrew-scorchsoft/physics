from modes import *
np.set_printoptions(linewidth=170,precision=4,suppress=True)
R=.3; M=16; l,v,psi=modes(R,M)
for lam in (0,-1,1):
  for k in np.where(np.abs(l-lam)<1e-3)[0]:
    u=v[:,:,k].real; u=u/np.abs(u).max(); print(l[k]); print(u[::4].T)
