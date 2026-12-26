"""Rung 1. Free massless scalar field, 3+1, ordinary vacuum. Observer u has its own reading.
Smearing: Gaussian of width s in time and space in u's own frame, same centre for all.
A. overlap C(r) of two observers' readings: closed form against direct momentum integral.
B. E_i = "reading no bigger for i than for o": chances, two ways.
C. whole-number count N=(Q^2+P^2)/k-1/2: mean, and check on [Q,P] by numerical integral.
"""
import numpy as np
from scipy import integrate, stats, special
cdf=lambda z: 0.5*(1+special.erf(z/np.sqrt(2)))   # accepts complex z
rng=np.random.default_rng(1)
def C(r): return 1.0 if r<1e-9 else 2*np.arctan(np.tanh(r/2))/np.sinh(r)
print("A. C(r)=gd(r)/sinh r  vs 2-D momentum integral (p, cos)")
for r in (0.5,np.log(3),2,4):
    c,s=np.cosh(r),np.sinh(r)
    f=lambda p,x: p*np.exp(-p*p*(1+(c-s*x)**2))      # f_o f_u on shell, u.p=p(c-s x)
    num=integrate.dblquad(f,-1,1,0,40,epsabs=1e-11,epsrel=1e-10)[0]/2*4  # normalise: C(0)=1
    print(f"  r={r:.4f}  closed {C(r):.8f}  integral {num:.8f}")
print("B. three observers at 120 degrees; T_u=|phi(f_u)|; E_i=[T_i<=T_o]")
for v in (0.6,0.81,0.9,0.99,0.9999):
    h=np.arctanh(v); cij=np.cosh(h)**2+0.5*np.sinh(h)**2; rij=np.arccosh(cij)
    a,b=C(h),C(rij)
    S=np.array([[1,a,a,a],[a,1,b,b],[a,b,1,b],[a,b,b,1]])
    z=rng.standard_normal((4_000_000,4))@np.linalg.cholesky(S).T
    K=(np.abs(z[:,1:])<=np.abs(z[:,:1])).sum(1)
    mc=np.bincount(K,minlength=4)/len(K)
    both=(np.abs(z[:,1])<=np.abs(z[:,0]))&(np.abs(z[:,2])<=np.abs(z[:,0])); 
    # second method. given phi_o=y the three are Gaussians with common part: x_i=a y+ sqrt(b-a^2) g + sqrt(1-b) e_i
    q=np.sqrt(complex(b-a*a)) ; w=np.sqrt(1-b)   # q imaginary when b<a^2: analytic continuation
    y,wy=np.polynomial.hermite_e.hermegauss(60); wy=wy/wy.sum()
    t,wt=np.polynomial.legendre.leggauss(200); yy=(t+1)*4.5; wyy=wt*4.5*2*stats.norm.pdf(yy)
    pc=cdf((yy[:,None]-a*yy[:,None]-q*y)/w)-cdf((-yy[:,None]-a*yy[:,None]-q*y)/w)
    m=lambda k:(wyy[:,None]*wy*pc**k).sum().real
    p1,p2,p3=m(1),m(2),m(3)
    qd=[1-3*p1+3*p2-p3,3*(p1-2*p2+p3),3*(p2-p3),p3]
    print(f"  v={v}: mean K MC {K.mean():.4f} quad {3*p1:.6f};  P(1 and 2) MC {both.mean():.4f} quad {p2:.4f};"
          f"  P(K=0..3) MC {np.round(mc,4)} quad {np.round(qd,4)}")
print("C. oscillator reading: Q=phi(f), P=phi(df/dt); k=<[Q,P]>/i; nu=sqrt(QQ PP)/k; mean N=nu-1/2")
qq=integrate.quad(lambda p:p*np.exp(-2*p*p),0,30)[0]; pp=integrate.quad(lambda p:p**3*np.exp(-2*p*p),0,30)[0]
k=2*integrate.quad(lambda p:p*p*np.exp(-2*p*p),0,30)[0]
nb=np.sqrt(qq*pp)/k-0.5
print(f"  mean N = {nb:.8f}; exact 1/sqrt(pi)-1/2 = {1/np.sqrt(np.pi)-.5:.8f}; P(N=n)=(1-x)x^n, x={nb/(1+nb):.6f}")
