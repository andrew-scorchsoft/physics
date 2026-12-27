# g(Z)=a+4pi Z^{-1/2} sum b_n C^n/n! int s^{4n+2} e^{-C s^4} K1(sqrt Z s) ds ; C=pi/24
import numpy as np
from scipy.special import kv,gammaln,digamma,gamma
from scipy.optimize import linprog
C=np.pi/24
xg,wg=np.polynomial.legendre.leggauss(1200)
def quad(N):
    smax=((60+4*N)/C)**.25; s=.5*smax*(xg+1); w=.5*smax*wg
    P=np.array([np.exp(n*np.log(C*s**4)-gammaln(n+1)-C*s**4) for n in range(N+1)])
    return s,w,P
def basis(N,Z):
    s,w,P=quad(N); r=np.sqrt(np.asarray(Z,complex)+0j)
    K=kv(1,np.outer(r,s)); return 4*np.pi/r[:,None]*((K*(w*s**2))@P.T)   # (Z,n)
def setup(N):
    n=np.arange(N+1)
    # small Z: K1(z)/... z^-1 K1(rs)/r ~ 1/(Z s)+ (s/2) ln(r s/2)+ s/4(2gamma-1) ...
    # const part: moments: int s^{4n+1}: finite -> 1/Z pole coefficient; int s^{4n+3}: log term & const
    s,w,P=quad(N)
    m1=P@(w*s); m3=P@(w*s**3); m5=P@(w*s**5); l3=P@(w*s**3*np.log(s)); l5=P@(w*s**5*np.log(s))
    # K1(z)=1/z+(z/2)ln(z/2)+(z/4)(2g-1)+(z^3/16)ln(z/2)+(z^3/32)(2g-5/2)
    # g=a+4pi[ m1/Z + (1/2)(ln(r/2)m3+l3)+... + Z/16(ln(r/2) m5+l5)+...]
    return m1,m3,m5,l3,l5
if __name__=='__main__':
    # check minimal 4D: a=-4/sqrt6, b=4/sqrt6 (1,-9,16,-8)
    N=3;b=4/np.sqrt(6)*np.array([1,-9,16,-8]);a=-4/np.sqrt(6)
    m1,m3,m5,l3,l5=setup(N); print([float(x@b) for x in(m1,m3,m5)],a+4*np.pi*.5*(l3@b),4*np.pi/16*(l5@b))
    for Z in(.01,.1): print(Z,a+basis(N,[Z])@b)
