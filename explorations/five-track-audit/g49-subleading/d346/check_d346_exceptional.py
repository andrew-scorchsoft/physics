import sympy as sp
import mpmath as mp
from fractions import Fraction as F
mp.mp.dps=45
# SWY physical DD auxiliary is constant, not mixed stretched h.
h=sp.symbols('h', positive=True)
L,S=sp.symbols('L S', positive=True)
x=sp.symbols('x', nonnegative=True)
assert sp.limit((sp.exp(-L*x)-sp.exp(-S*x))/x,x,0)==S-L
# All cut cells (2^m terms) restore full product exactly before t limit.
for m in [1,2,3,4]:
    a=sp.symbols('a:'+str(m)); b=sp.symbols('b:'+str(m))
    from itertools import product
    cells=sum(sp.prod((a[i]-b[i]) if bits[i]==0 else b[i] for i in range(m)) for bits in product([0,1], repeat=m))
    assert sp.expand(cells-sp.prod(a))==0
# Heat-stub point variance in physical d=4,6 dimensions.
for d in [4,6,10]:
    for ell in [mp.mpf('0.4'),mp.mpf('1.7')]:
        f=lambda p: p**(d-3)*mp.exp(-ell*p*p)*2*mp.pi**(mp.mpf(d)/2)/mp.gamma(mp.mpf(d)/2)/(2*mp.pi)**d
        ans=mp.quad(f,[0,1,mp.inf]); exact=(4*mp.pi)**(-mp.mpf(d)/2)*ell**(1-mp.mpf(d)/2)/(mp.mpf(d)/2-1)
        assert abs(ans/exact-1)<mp.mpf('1e-40')
# Finite-cut variation removes exactly one denominator and improves log threshold.
for d,nu in [(4,2),(6,3)]:
    for mass in [mp.mpf('1e-2'),mp.mpf('1e-5')]:
        # m is mass, denominator p²+m².
        C=2*mp.pi**(mp.mpf(d)/2)/(mp.gamma(mp.mpf(d)/2)*(2*mp.pi)**d)
        edge=lambda p: -mp.expm1(-(p*p+mass*mass))/(p*p+mass*mass)
        joined=mp.quad(lambda p: C*p**(d-1)*mp.exp(-2*(p*p+mass*mass))*edge(p)/(p*p+mass*mass)**(nu-1), [0,mass,1,mp.inf])
        bound=C/(4) # use e^-2p² p^(d-1-2(nu-1))=e^-2p² p
        assert 0<joined<bound
# D3 localized separable scalar seagull exact positivity/no pole.
alpha=sp.symbols('alpha', positive=True)
C=sp.symbols('C', positive=True)
assert sp.simplify(1-alpha*C/(1+alpha*C)-1/(1+alpha*C))==0
# General protected relation from #169 (not just second difference).
n=sp.symbols('n', integer=True, nonnegative=True)
a,p,l,e0,e1,e2,c,b=sp.symbols('a p l e0 e1 e2 c b')
y=lambda n:a+p*n+l/sp.Integer(n+1)
sol=sp.solve([y(0)+e0,y(1)+e1],(a,l)); assert sp.simplify(y(2).subs(sol)+e2-(2*p+3*e2-4*e1+e0)/3)==0
assert sp.simplify((2*p+3*e2-4*e1+e0).subs({e0:8*b-6*c,e1:8*b-7*c,e2:8*b-8*c})-2*(p-c))==0
# Intermediate moving shell test; sharp h tail scaling t^b with rho=t/s.
for b,p in [(F(3,2),0),(0,-1),(2,-3),(F(5,2),-1)]:
    t=mp.mpf('0.001'); H=mp.mpf('0.3'); b=mp.mpf(b.numerator)/b.denominator
    lam=b-3-p
    exact=t**b/3+t**(3+p)*((H**lam-t**lam)/lam if lam else mp.log(H/t))
    val=t**3*mp.quad(lambda h:h*h*max(h,t)**(b-6)*(t/max(h,t))**p,[0,t,H])
    assert abs(val/exact-1)<mp.mpf('1e-35')
print('All checks passed: finite-cut corners, dimension-dependent threshold, localized rank-one sign, protected e_n relation and weighted tail.')
