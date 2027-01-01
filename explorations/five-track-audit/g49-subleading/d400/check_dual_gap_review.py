"""Positive gapless measure matching even the leading charge-one datum.
The existence proof uses exact rational exponential enclosures, not the numerical root.
"""
from fractions import Fraction as Q
from math import factorial,pi
import numpy as np
from scipy.optimize import brentq

def sieve(N):
    mu=np.ones(N+1,dtype=int)
    prime=np.ones(N+1,dtype=bool)
    prime[:2]=False
    for p in range(2,N+1):
        if prime[p]:
            prime[p*p::p]=False
            mu[p::p]*=-1
            if p*p<=N:mu[p*p::p*p]=0
    mu[0]=0
    return mu

N=100000
mu=sieve(N)
# Use π enclosure and Taylor theorem for exact upper bound on F1(1).
pi_lo=Q(314159,100000);pi_hi=Q(314160,100000)
def exp_minus(a):
    v=sum((-a)**j/Q(factorial(j)) for j in range(19))
    err=a**19/Q(factorial(19))
    return v-err,v+err
upper=Q(1,100) # strict tail bound
for q in range(1,101):
    m=int(mu[q])
    if m>0:upper+=exp_minus(pi_lo/q**2)[1]/q**2
    if m<0:upper-=exp_minus(pi_hi/q**2)[0]/q**2
assert upper<Q(-1662,10000)
L=Q(1,10)
Fzero_lo=6/pi_hi**2;Fzero_hi=6/pi_lo**2
D=pi_hi**5/90
assert Fzero_lo>Q(60,100) and Fzero_hi<Q(62,100) and D<Q(7,2)
assert Fzero_lo-D*L>0
d_lo=pi_lo/3-L
assert d_lo>0
ratio_hi=L*(Fzero_hi+D*L)/d_lo
assert ratio_hi<Q(104,1000)
assert upper < -ratio_hi
print("exact positive low-M integral and F1(1) negative bound",float(upper), "ratio <=",float(ratio_hi))
# Continuous F1 by absolutely and uniformly convergent sum, so IVT.
ns=np.arange(1,N+1,dtype=float)
coeff=mu[1:]/ns**2
F=lambda m:float(np.dot(coeff,np.exp(-pi*m/ns**2)))
I=lambda ell:float(np.dot(mu[1:]/pi,-np.expm1(-pi*ell/ns**2)))
ell=float(L);d=pi/3-ell
H=lambda m:I(ell)+d*F(m)
# Exact truncation error of each F <= 1/N, each I(ell)<=ell/N.
err=(ell+d)/N
assert H(.4395)>err+1e-8 and H(.4401)<-err-1e-8
root=brentq(H,.4395,.4401)
G2=lambda m:I(2*ell)/2+I(ell/2)+d*(F(2*m)+.5*F(m/2))
# A numerical illustration with analytic tail and derivative caps.
# |G2'| <= d*(2+1/4)*πζ(4) < d*2.25*3.5.
err2=(1.5*ell+1.5*d)/N+d*2.25*3.5*.0006
assert G2(root)+err2+1e-8<0
assert 0<root<1
print("numerical root",root,"k2 increment/pi",G2(root),"including conservative interval error cap",err2)
print("gapless tree+log+charge-one counterexample PASS")
