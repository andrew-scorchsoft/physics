from fractions import Fraction as F
from math import gcd,isqrt
# Exact integer Ramanujan via divisor Möbius formula.
def mu(n):
    k=2;sg=1
    while k*k<=n:
        if n%k==0:
            n//=k;sg=-sg
            if n%k==0:return 0
            while n%k==0:n//=k
        k+=1
    return -sg if n>1 else sg

def R(q,k):return sum(d*mu(q//d) for d in range(1,q+1) if q%d==0 and k%d==0)
vals={}
def L(z):
    if 0<=z<=F(1,4):return z*(1-16*z*z)**4
    # at most one disjoint translated bump below current construction
    n=(2*z.numerator+z.denominator)//(2*z.denominator)
    t=z-n
    if n>=1 and abs(t)<=F(1,8):return vals.get(n,F(0))*(1-64*t*t)**4
    return F(0)
for n in range(1,301):
    k=n+1
    vals[n]=-sum((F(R(q,k),q*q)*L(F(k,q*q)-1) for q in range(2,isqrt(k-1)+1)),F(0))
    assert L(F(n))==vals[n]
    assert abs(vals[n])<=F(203,1000)*(n+1)
for k in range(2,302):
    total=sum((F(R(q,k),q*q)*L(F(k,q*q)-1) for q in range(1,isqrt(k-1)+1)),F(0))
    assert total==0
assert any(vals.values())
print('exact recursively constructed seed leading coefficients vanish k=1..301; nonzero bumps:',sum(x!=0 for x in vals.values()))
