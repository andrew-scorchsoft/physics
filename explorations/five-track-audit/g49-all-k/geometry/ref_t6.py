"""(a) lower bound V_0>=c_k|w|^4 : minimise V_0/|w|^4 for k=1,2,3 ; (b) Z_1 closed form ; (c) chi(K_{k-1}) by Moebius ; (d) negative control for (c)"""
import numpy as np
from scipy.optimize import minimize
c=lambda a,b:a@b-b@a;dg=lambda a:a.conj().T;f2=lambda a:(abs(a)**2).sum()
def V(y,k):
    n=k*k;y=y.reshape(-1);X=[]
    for m in range(10):
        a=y[m*n:(m+1)*n].reshape(k,k);X.append((a+a.T)/2+1j*(a-a.T)/2)
    r=y[10*n:];I=r[:k]+1j*r[k:2*k];J=r[2*k:3*k]+1j*r[3*k:]
    for m in range(4): X[m]=X[m]-np.trace(X[m])/k*np.eye(k)
    B1=X[0]+1j*X[1];B2=X[2]+1j*X[3];v=0
    R=.5*(c(B1,dg(B1))+c(B2,dg(B2))+np.outer(I,I.conj())-np.outer(J.conj(),J));C=c(B1,B2)+np.outer(I,J)
    v=f2(R)+f2(C)
    for a in range(4,10):
        for b in range(a+1,10): v+=f2(c(X[a],X[b]))
        for m in range(4): v+=f2(c(X[a],X[m]))
        v+=f2(X[a]@I)+f2(J@X[a])
    return v/(f2(I)+f2(J))**2
rng=np.random.default_rng(0)
for k in (1,2,3):
    b=min(minimize(V,rng.normal(size=10*k*k+4*k),args=(k,),method='L-BFGS-B',options=dict(maxiter=400,maxfun=10**5)).fun for _ in range(6 if k<3 else 2));print('min V0/|w|^4 k',k,b,' 1/(4k)=',1/4/k)
# (b) Z_1 = 2^3 C^-2 * C^8 |w|^8 * (pi/C)^3|w|^-6 * exp(-C|w|^4/4)
from scipy.integrate import quad
I=quad(lambda r:2*np.pi**2*r**3*r**2*np.exp(-r**4/4),0,20)[0]
print('Z_1 (C=1, d^4w=real) =',8*np.pi**3*I,' SWY 2^6 pi^5.5 =',64*np.pi**5.5,' ratio',64*np.pi**5.5/(8*np.pi**3*I))
from fractions import Fraction as Fr
from math import factorial
from sympy.utilities.iterables import partitions
from sympy import npartitions
for k in range(1,11):
    t=Fr(0);bad=Fr(0)
    for p in partitions(k):
        n=sum(p.values());w=Fr((-1)**(n-1)*factorial(n-1));u=Fr(1)
        for a,m in p.items(): w=w*int(npartitions(a))**m/factorial(m);u=u/factorial(m)
        t+=w;bad+=Fr((-1)**(n-1)*factorial(n-1))*u          # control: punctual fibre chi set to 1 (=Sym^k instead of Hilb^k)
    s=sum(Fr(1,d) for d in range(1,k+1) if k%d==0);print(k,'chi(K)=',k**4*t,'k^3 sigma1',k**3*sum(d for d in range(1,k+1) if k%d==0),'/k^4=',t,t==s,'control(Sym)',k**4*bad)
