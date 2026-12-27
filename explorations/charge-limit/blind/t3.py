from pde import *; from deep import P,start,deep
import numpy as np
from numpy.polynomial import polynomial as Po
def ax(s,f,ny=1): # extrapolate to z=1 by Lagrange on Radau nodes, last y row
    x=s.zz; w=[np.prod([(1-x[j])/(x[i]-x[j]) for j in range(len(x)) if j!=i]) for i in range(len(x))]; return f.reshape(-1,s.nz)@np.array(w)
if __name__=='__main__':
  # proper gauge reference at a=1, q=2, De=2
  p=P(60,2); L,a,r=start(p,2.); X=r[0]
  X=p.newton(X,2.,r[2],cond=(np.eye(5*p.n)[4*p.n],0.,.3))
  for a in np.linspace(X[2],1.0,8)[1:]: X=p.newton(X[0],2.,a)
  d=p.diag(X[0],2.); print('proper gauge: Phi0 %.8f K0 %.6f'%(d['phi0'],d['Kax']), 'vev',d['vevr'])
  for nz in (16,24,32):
    s=S2(nz,1,2,2.); U=s.dirvals(.1)
    for a in (.1,.4,.6): U=s.solve(U,a)[0]
    U[6]=.3*s.Z; i=6*s.M+s.nz-1; r=s.solve(U,.68,extra=(i,.28)); 
    for a in np.linspace(r[1],1.0,6)[1:]: r=s.solve(r[0],a)
    U=r[0]; inf=s.info(U,1.); w=np.r_[0,inf['K']]
    q6z=lag(s.zz)[0]@U[6]
    print(nz,'DeTurck: Phi0 %.8f'%ax(s,U[6])[0],'xi2 %.1e'%inf['xi2'],'K last',inf['K'][-1],'K0 extrap',np.polynomial.chebyshev.Chebyshev.fit(inf['z'][-9:],inf['K'][-9:],7)(1.),'vev',q6z)
