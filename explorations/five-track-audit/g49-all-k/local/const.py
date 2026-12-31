import sympy as s
C=s.symbols('C',positive=True);pi=s.pi;R=s.Rational
def volSU(k): # Tr tt=delta ; Macdonald
    r=s.sqrt(k)*(2*pi)**(k-1)            # maximal torus
    return r*s.prod([2*pi*s.Integer(1)*1 for _ in range(k*(k-1)//2)])*2**0/s.prod([s.factorial(j) for j in range(1,k)])
print('VolSU2',s.simplify(volSU(2)),'(expected 2^{5/2}... =4 sqrt2 pi^2)', 'VolSU3',s.simplify(volSU(3)),'(sqrt3 (2pi)^5/2)')
for k in (1,2,3,4):
    V=volSU(k)/k; VU=2*pi*s.sqrt(k)*V
    swy=s.Integer(2)**(3*k*k+6*k-3)*pi**(R(9,2)*k*k+2*k-1)*C**R(3*k*k,2)*s.sqrt(k)*V
    mine=(16*pi*C)**R(3*k*k,2)*2**(2*k)*s.Integer(2)**(-3*k*k)*VU*pi**(3*k*k)*(16*pi**2)**(k-1)
    B6=(pi/C)**R(9*k*k,2)*(2*C)**(8*k*k)*C**(2*k-2)*(16*pi**2)**(k-1)*s.Integer(2)**(-6*k)*VU
    c4=s.Integer(2)**(-5*k*k+8*k)*C**(-2*k*k-2*k+2)
    print(k,'mine/SWY',s.simplify(mine/swy),' B6 as printed/SWY',s.simplify(B6/swy),' B6*(C.4 prefactor)/SWY',s.simplify(B6*c4/swy),' prefactor',s.simplify(swy))
from math import gcd
sig=lambda n:sum(d for d in range(1,n+1) if n%d==0)
def P(n,mx=None):
    mx=n if mx is None else mx
    if n==0: yield []; return
    for a in range(min(n,mx),0,-1):
        for r in P(n-a,a): yield [a]+r
print('chi(Kummer)=k^3 sigma1 from cycle/log formula:',[ (k,sum((-1)**(len(p)-1)*s.factorial(len(p)-1)*s.prod([s.npartitions(a) for a in p])/s.prod([s.factorial(p.count(x)) for x in set(p)]) for p in P(k))*k**4==k**3*sig(k)) for k in range(1,11)])
