"""1) Law 4's force between two slow particles of species 1 with species 2 ABSENT, in 3+1 dimensions:
      V(r) = -(lam/m1^2) int dtau 2 D(sqrt(r^2+tau^2))^2,  D = m K1(mR)/(4 pi^2 R)   (:phi2^2: two-point function, imaginary time)
   compared with the closed forms at short and long range.
2) One atom holding both species: lattice model, contact J, bound state; J has a non-zero average there, and a
   mix J - c J' has none but still kicks scattering states.
"""
import numpy as np
from scipy.integrate import quad
from scipy.special import kn
def V(r,m):
    f=lambda t:2*(m*kn(1,m*np.hypot(r,t))/(4*np.pi**2*np.hypot(r,t)))**2
    return -2*quad(f,0,np.inf,epsabs=0,epsrel=1e-10,limit=400,points=None)[0]
for r in (0.01,0.1,1,3,6,12):
    print(f"m2 r={r}: V m1^2/lam = {V(r,1):.4e}   short form {-1/(16*np.pi**3*r**3):.4e}   long form {-np.exp(-2*r)/(16*np.pi**2.5*r**2.5):.4e}")
N=201;x=np.arange(N)-N//2
H=2*np.eye(N)-np.eye(N,k=1)-np.eye(N,k=-1); H[N//2,N//2]-=1.0
E,U=np.linalg.eigh(H); g=U[:,0]
J=np.diag((x==0)*1.);Jp=np.diag((abs(x)==1)*.5)
a=g@J@g;b=g@Jp@g; Jt=J-a/b*Jp
print("bound energy",E[0],"second",E[1],"<J> in the atom",a,"tuned:",g@Jt@g)
k=[i for i in range(1,N) if abs(U[N//2,i])>1e-6][5]
print("size of tuned operator between scattering states:",abs(U[:,k]@Jt@U[:,k]),"untuned",abs(U[:,k]@J@U[:,k]))
# relativistic packet: random mass shift dm = xi c, phase xi c T m/E(p); loss of purity to first order in lam
for v in (1e-3,1e-2,0.3):
    p=np.linspace(-6*v,6*v,2001);w=np.exp(-p*p/(2*v*v));w/=w.sum();f=1/np.sqrt(1+p*p)
    print(f"atom packet with velocity spread {v}: Var(m/E) = {(w*f*f).sum()-(w*f).sum()**2:.3e}  (chance of being changed = lam c^2 T^2 x this)")
