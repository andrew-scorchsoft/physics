# point-charge IR solution: f=rho^2-1-2M/rho-Q^2/rho^2, electric flux Q over AdS2, S1 smooth. a=Q
import numpy as np
from scipy.linalg import eig
from numpy.polynomial import chebyshev as Ch
def cheb(N):
    x=np.cos(np.pi*np.arange(N+1)/N); c=np.r_[2,np.ones(N-1),2]*(-1)**np.arange(N+1)
    X=np.tile(x,(N+1,1)).T; dX=X-X.T; D=np.outer(c,1/c)/(dX+np.eye(N+1)); D-=np.diag(D.sum(1)); return D,x
def lam(r0,Delta,N=50):
    Q2=r0**2*(1+2*r0-3*r0**2); m2=Delta*(Delta-3); TM=r0**3-r0-Q2/r0
    D,x=cheb(N); z=(x+1)/2; D=2*D   # z=r0/rho in [0,1]
    # chi = z^Delta g(z). operator (1/rho^2)(rho^2 f chi')' - m2 chi + lam/rho^2 chi=0 ; d/drho=-(z^2/r0)d/dz
    F=(1-z**2/r0**2-TM*z**3/r0**3-Q2*z**4/r0**4)   # f=rho^2 F
    dF=-2*z/r0**2-3*TM*z**2/r0**3-4*Q2*z**3/r0**4
    # rho^2 f chi' = -(r0^3/z^2) F chi_z ;  eq: (z^2/r0^2)(z^2/r0) d/dz[(r0^3/z^2)F chi_z] = z^4 d/dz[F chi_z/z^2]
    # z^2(F chi'' + F' chi') -2 z F chi' - m2 chi + lam z^2/r0^2 chi=0 ; chi=z^D g
    d=Delta
    A2=z**2*F; A1=2*d*z*F+z**2*dF-2*z*F; A0=d*(d-1)*F+d*z*dF-2*d*F-m2
    # divide by z: A0 = O(z^2)
    with np.errstate(all='ignore'):
        a2=z*F; a1=2*d*F+z*dF-2*F; a0=np.where(z>0,(d*(d-3)*(F-1)+d*z*dF)/np.where(z>0,z,1),0)
    L=np.diag(a2)@D@D+np.diag(a1)@D+np.diag(a0); B=-np.diag(z/r0**2)
    w=eig(L,B,right=False); w=w[np.isfinite(w)]; w=w[abs(w.imag)<1e-7].real
    return Q2,w[abs(w)<1e4].min()
r=(3+33**.5)/12
print('a_max',np.sqrt(r**2*(1+2*r-3*r**2)))
print('pure AdS check',lam(1-1e-9,2.0)) 
if __name__=="__main__":
  for De in (1.01,1.5,2,3,4,6,10,20):
      for N in (40,60):
          Q2,l=lam(r,De,N); print(De,N,'lam',round(l,5),'qmin/qW',np.sqrt((l+.25)/Q2)/De)
