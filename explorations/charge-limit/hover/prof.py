import cProfile,pstats
from track import *
g,U=load('s675_seed.pkl'); g.setref(U); t0=time.time(); R,d,c=g.F(U,True); print('F+jac',time.time()-t0); t0=time.time(); X=g.btsolve(c,np.stack([R.ravel()]*3,1)); print('solve',time.time()-t0); t0=time.time(); g.dF(U,'z0'); print('dF',time.time()-t0)
