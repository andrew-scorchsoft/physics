"""Does G13-type growth need boosts, and does it come and go with G23-type glow?
(A) 0+1 dimensions: an oscillator whose mass is inserted at Poisson points. No space, so no boosts.
(B) 1+1 dimensions: a quantum field in white mass noise, keeping only modes |k|<Lam in one frame.
    Growth rate by two routes: the renewal root, and the largest eigenvalue of the covariance equations.
    First-order glow (pairs' quanta per unit length and time) is kappa*F0^2."""
import numpy as np
from scipy.optimize import brentq
rng=np.random.default_rng(1)
print("(A) kicked oscillator, m=1, free motion between kicks x -> v -= (m^2/rho) x at rate rho")
for rho in (1.,4.,16.):
    s=max(np.roots([1,0,4,-2/rho]).real)          # s(s^2+4m^2)=2m^4/rho
    # check: exact second-moment matrix for Poisson kicks, from the kick matrix itself
    A=np.array([[0,1],[0,0.]]); K=np.array([[1,0],[-1/rho,1]])
    I=np.eye(2); L=np.kron(A,I)+np.kron(I,A)+rho*(np.kron(K,K)-np.eye(4))
    ev=max(np.linalg.eigvals(L).real)
    # Monte Carlo of the mean square at mt=6*rho^.5
    T=8.; n=200000; x=np.zeros(n); v=np.ones(n); t=np.zeros(n); alive=np.ones(n,bool)
    while alive.any():
        dt=rng.exponential(1/rho,n); dt=np.where(alive,np.minimum(dt,T-t),0); x+=v*dt; t+=dt
        alive&=t<T-1e-12; v-=np.where(alive,x/rho,0)
    from scipy.linalg import expm
    ex=(expm(L*T)@np.array([0,0,0,1.]))[0]
    print(f" rho={rho:4.0f}: rate of mean square {s:.5f} (root)  {ev:.5f} (matrix);  <x^2>(T=8) exact {ex:.3f}  MC {np.mean(x**2):.3f}")
print("(B) 1+1, m=1, kappa=m^4/rho=1, modes |k|<Lam in one frame")
m=1.;kap=1.
print("   Lam   growth(root)  growth(eig)   glow kappa*F0^2")
for Lam in (0.01,0.1,1,10,100,1e3,1e4,1e6):
    f=lambda s: kap*2/(2*np.pi*s)*2*(np.arctan(2*Lam/np.sqrt(s*s+4*m*m))/(2*np.sqrt(s*s+4*m*m)))-1
    s=brentq(f,1e-9,10)
    # Gauss-Legendre in u, k=sinh u
    U=np.arcsinh(Lam);x,w=np.polynomial.legendre.leggauss(120);u=(x+1)*U/2;w=w*U/2
    k=np.sinh(u);wk=2*w*np.cosh(u)/(2*np.pi);E2=1+k*k;n=len(k)
    ev=np.nan
    if Lam<=100:
        M=np.zeros((3*n,3*n))
        for i in range(n):
            M[i,n+i]=2;M[n+i,2*n+i]=1;M[n+i,i]=-E2[i];M[2*n+i,n+i]=-2*E2[i];M[2*n+i,:n]+=kap*wk
        ev=max(np.linalg.eigvals(M).real)
    F0=np.arcsinh(Lam)/(2*np.pi)
    print(f"{Lam:8.2g}  {s:.6f}     {ev:.6f}     {kap*F0**2:.4f}")
c=.5; print(" no cut-off, G13 Theorem 1(iii): sigma =",np.sqrt(2*(np.sqrt(1+c*c/4)-1)))
