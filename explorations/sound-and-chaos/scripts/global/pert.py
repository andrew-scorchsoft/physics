# small-charge linear coupling: sign of D=delta((n-1)H+d)-2nd at O(Q^4k^2) vs Delta
import numpy as np
from scipy.integrate import solve_bvp,quad
from mpmath import mp
def D(n,Dl,M=60):
    d=n+1; m2=Dl*(Dl-d)
    # Galerkin/collocation: phi=b^Dl * poly in s=b^... use weak form with basis b^{Dl+j}, plus particular powers b^{2n+j}
    # phi solves (b^-n(1-b^d)phi')'-m2 phi b^{-n-2}= b^{n-2}/2 (Q^2k=1), regular at 1. Power series: phi=sum over particular c_j b^{2n+jd}+A*hom
    P=[1/(2*(2*n*(2*n-d)-m2))]; e=[2*n]
    H=[1.0]; h=[Dl]; N=200000
    # recursion: a_{j+1}[E(E-d)-m2]=a_j*e(e)  with E=e+d ; from -(b^{-n} b^d phi')' term: e*(e) b^{e-1}
    import itertools
    E0=2*n; j=np.arange(N); 
    def ser(e0,a0):
        ee=e0+d*j[:-1]; ra=ee*ee/((ee+d)*ee-m2); return a0*np.concatenate([[1],np.cumprod(ra)])
    ap=ser(2*n,P[0]); ah=ser(Dl,1.0)
    # log divergence at b=1: a_j ~ c/j ; cancel
    A=-ap[-1]/ah[-1]*1.0
    # match exponents: a_j ~ c/(e_j)
    A=-(ap[-1]*(2*n+d*(N-1)))/(ah[-1]*(Dl+d*(N-1)))
    # D/(1)= -d int b^{n+2}phi'^2 + int phi[(n-1)b^{n-2}-2n b^{2n-1}]
    x,w=np.polynomial.legendre.leggauss(200); x=(x+1)/2; w=w/2; b=x; J=np.arange(20000)
    def val(bb,der):
        ep=2*n+d*J; eh=Dl+d*J
        if der: return np.sum(ap[:20000]*ep*bb**(ep-1.)+A*ah[:20000]*eh*bb**(eh-1.))
        return np.sum(ap[:20000]*bb**ep+A*ah[:20000]*bb**eh)
    f=np.array([val(t,0) for t in b]); g=np.array([val(t,1) for t in b])
    return np.sum(w*(-d*b**(n+2)*g*g+f*((n-1)*b**(n-2.)-2*n*b**(2*n-1.)))), np.sum(w*d*b**(n+2)*g*g)
for n,L in((2,(.55,.7,.9,.999,1.1,1.4,1.7,2.1,2.5,3.3,5.3)),(4,(2.6,2.8,2.99,3.01,3.3,4.2,5.3,7.7))):
    for Dl in L: a,bb=D(n,Dl); print('n',n,'Delta',Dl,'D/(Q2k)^2 %.3e  relative to d int b^{n+2}phi^2: %.3f'%(a,a/bb))
