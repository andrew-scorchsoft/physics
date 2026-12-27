import numpy as np
from scipy.special import j1,y1,gammaln,digamma,gamma
from scipy.optimize import linprog
import sys
C=np.pi/24
xg,wg=np.polynomial.legendre.leggauss(3000)
smax=(150/C)**.25; s=(xg+1)*smax/2; w=wg*smax/2
V=C*s**4
def basis(L,ys):
    # columns n: 4pi/n! int V^n e^-V s^2 (pi/2y)(Y1+iJ1)
    n=np.arange(L+1)
    F=np.exp(n[:,None]*np.log(V)[None]-V[None]-gammaln(n+1)[:,None])*(s**2*w)[None]
    out=np.empty((len(ys),L+1),complex)
    for i,y in enumerate(ys):
        k=(np.pi/(2*y))*(y1(y*s)+1j*j1(y*s))
        out[i]=4*np.pi*F@k
    return out
def eqs(L):
    n=np.arange(L+1)
    r=np.exp
    A=np.array([r(gammaln(n+(k+1)/2)-gammaln(n+1)) for k in range(3)]+[r(gammaln(n+1.5+0)-gammaln(n+1))*0+r(gammaln(n+1.5)-gammaln(n+1))*digamma(n+1.5)])
    rhs=np.array([0,0,0,2*(-1)*2/np.pi*16*C**1.5])
    # a = -(2*pi/(16C)) * sum b_n psi(n+1)   [N=1: a + 2 pi/(16 C) sum=0]
    av=-(2*np.pi/(16*C))*digamma(n+1)
    return A,rhs,av
if __name__=="__main__":
    A,rhs,av=eqs(3); b=np.linalg.solve(A,rhs); print("min b*sqrt6/4",b*np.sqrt(6)/4,"a*sqrt6/4",av@b*np.sqrt(6)/4)
