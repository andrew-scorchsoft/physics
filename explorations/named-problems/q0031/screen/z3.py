import numpy as np
from chk import solve_b
from scipy.special import kv
from scipy.optimize import root
from math import factorial
C=np.pi/24; a3,b3=solve_b(3,{})
x,w=np.polynomial.legendre.leggauss(150); s=(x+1)*3;w=3*w;V=C*s**4
F=sum(float(bb)*V**n/factorial(n) for n,bb in enumerate(b3))*np.exp(-V)*s**2*w
gg=lambda Z: float(a3)+4*np.pi/np.sqrt(Z)*(F*kv(1,np.sqrt(Z)*s)).sum()
c=min((abs(gg(X+1j*Y)),X,Y) for X in np.arange(-60,12,1.) for Y in np.arange(1,40,1.) if abs(X+1j*Y)>4)
r=root(lambda v:[gg(v[0]+1j*v[1]).real,gg(v[0]+1j*v[1]).imag],c[1:]); print(c,r.x,r.fun)
