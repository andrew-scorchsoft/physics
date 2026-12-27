"""Referee: retarded Green function of the averaged L=5 operator, by inverse Hankel transform of Im(1/g),
checked against direct Neumann iteration in momentum space, and the volume-only growth constant."""
import numpy as np
from scipy.special import j1
from r1_zeros import gcut,gz,L5,BD,fam4,s as sw,ws as wsw,w,pi
xg,wg=np.polynomial.legendre.leggauss(40)
e=np.concatenate([[0],np.geomspace(1e-4,1,30),np.linspace(1,16,60)[1:]]); h=(e[1:]-e[:-1])/2; m=(e[1:]+e[:-1])/2
X=(m[:,None]+h[:,None]*xg).ravel(); W=(h[:,None]*wg).ravel()
def G(tau,op):
    q=(1/gcut(X,*op)).imag
    return np.array([np.sum(W*X*X*j1(X*t)*q) for t in tau])/(-2*pi**2)/tau
if __name__=="__main__":
    a,b=L5; q=(1/gcut(X,*L5)).imag
    print("int tau G dtau = -1/4pi ?", np.sum(W*X*q)/(-2*pi**2), -1/(4*pi))
    tt=np.array([.01,.5,1,1.5,2,2.5,3,4,5,6,8,10,15,20,30,50]); print("G(tau):"); print(np.c_[tt,G(tt,L5)])
    print("k0/ a: -b0/a^2 (short-time value) =",-b[0]/a**2)
    ee=np.concatenate([np.linspace(0,8,33),np.geomspace(8,200,40)[1:]]); hh=(ee[1:]-ee[:-1])/2; mm=(ee[1:]+ee[:-1])/2
    x2,w2=np.polynomial.legendre.leggauss(12); T=(mm[:,None]+hh[:,None]*x2).ravel(); WT=(hh[:,None]*w2).ravel()
    g=G(T,L5)
    # check transform back at a point off the cut
    from scipy.special import kv
    for Z in (1.,4+3j): 
        r=np.sqrt(Z+0j); print("round trip",1/a+4*pi/r*np.sum(WT*g*T*T*kv(1,r*T)),1/gz(Z,*L5))
    for Tm in (4,8,20,200):
        I=np.sum((WT*T*g*g)[T<Tm]); print("Tmax",Tm,"int tau G^2 =",I," coefficient 1/2|a| sqrt(4pi I) =",.5*abs(a)*np.sqrt(4*pi*I))
    np.savez("G_L5.npz",T=T,WT=WT,g=g,a=a)
    # exact volume-only growth exponent gamma of rms (homogeneous): eps a^2 4pi/q int tau^2 G^2 K1(q tau)=1, rms rate q/2
    from scipy.optimize import brentq
    for eps in (1e-4,1e-3,.01,.03,.1,.3,1.):
        f=lambda Q: eps*a*a*4*pi/Q*np.sum(WT*T*T*g*g*kv(1,Q*T))-1
        Q=brentq(f,1e-6,60); print("eps",eps,"rms rate per l_k",Q/2,"/sqrt(eps)",Q/2/eps**.5," per l:",Q/2*eps**.25)
