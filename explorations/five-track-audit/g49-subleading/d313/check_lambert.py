"""Independent D311 test. Integrate normalised Lambert weights without theta recurrence."""
from math import factorial, pi, exp
import numpy as np
from scipy.integrate import quad
from scipy.special import zeta

def moment(m,l):
    q=exp(-pi*l)
    n=np.arange(2, max(6, int(115/(pi*l))+3),dtype=float)
    v=n**3*np.exp(-pi*l*(n-1))/(1-np.exp(-2*pi*l*n))
    return np.sum(v*(n**(2*m-2)-1))/(1/(1-q*q)+np.sum(v))
def approx(m):
    def lead(m):
        p=2*m+2
        return factorial(p-1)*(1-2.**(-p))*zeta(p)/pi**p
    cut=.04
    low=lead(m)/lead(1)*cut**2/2-cut**(2*m)/(2*m)
    high=quad(lambda l:l**(2*m-1)*moment(m,l),cut,48,epsabs=1e-12,epsrel=1e-12)[0]
    return (low+high)*2*(2*pi)**(2*m)/factorial(2*m)
N=500
coeff=[0,1]+[0]*(N-1)
for n in range(1,N):
    for j in range(8+8*(n%2==0)):
        for k in range(N,n,-1):
            coeff[k]-=coeff[k-n]
L=sum(coeff[k]/k**10 for k in range(1,N+1))
theory=[0,28*pi**4*zeta(3)/15,2600*zeta(6)*zeta(3),32004*zeta(8)*zeta(3),
        (4519200*zeta(10)*zeta(3)+2580480*L)/17]
for m,T in enumerate(theory,1):
    C=approx(m)
    assert abs(C-T)<1e-10*max(1,T),(m,C,T)
    print(2*m,C,T)
for m in (8,12,16,20,24):
    c=approx(m)*m/(2*16**m)
    print('first threshold ratio',m,c)
assert abs(c-1)<1e-5
