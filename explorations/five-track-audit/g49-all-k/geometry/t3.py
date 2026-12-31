"""k=2: integrate the density from the quotient formula over centred moduli space -> 3/2.
Radial: metric measure from the ADHM quotient itself; k=2 is cohomogeneity one, density depends on |x| only."""
import numpy as np
from geom import *; from t2 import pf_density
s=Sp(2)
def cell(r):
    # volume form dV/dr by finite differences of invariant map q -> horizontal lift, at x=(r,0); coordinates = separation in C^2
    h=1e-5*max(1,r)
    f=lambda q: point(s,[(q[0]/2,q[1]/2),(-q[0]/2,-q[1]/2)])
    q0=np.array([r,0],complex);y=f(q0);L,G,H,_,_=s.geometry(y)
    J=[]
    for d in ([h,0],[1j*h,0],[0,h],[0,1j*h]): J.append(H@(f(q0+np.array(d))-f(q0-np.array(d)))/(2*h))
    vol=abs(np.linalg.det(np.array(J)))
    R=s.curv(y)[0]
    return vol*pf_density(R)/(2*np.pi)**2, vol
from numpy.polynomial.legendre import leggauss
x,w=leggauss(40);tot=0
# r=e^u ; q-space C^2/Z2 : area S^3 /2 = pi^2
a,b=np.log(2e-3),np.log(60.)
for xi,wi in zip(x,w):
    u=(b-a)/2*xi+(a+b)/2;r=np.exp(u);tot+=wi*(b-a)/2*cell(r)[0]*np.pi**2*r**4
print('int e over centred k=2 space =',tot)
