"""D383: exact spin/connection and density tests; numerical finite kernel check."""
from itertools import product, combinations
from collections import Counter
import sympy as s
import mpmath as m

def dot(a,b): return sum(x*y for x,y in zip(a,b))
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def phase(a,b): return sum(a[i]*b[j] for i in range(5) for j in range(i))
spins=list(product((-1,1),repeat=5))
rr=[a for a in spins if a.count(-1)%2==0]
for chir in (0,1):
    op=[(0,0,*a) for a in product((-1,1),repeat=3) if a.count(-1)%2==chir]
    for r,v in combinations(op,2):
        target=tuple(-x for x in add(r,v))
        assert sum(abs(z) for z in target)==2 and target[:2]==(0,0)
        coeff=Counter(); phases=set()
        for a in rr:
            b=tuple(x-y for x,y in zip(target,a))
            if b not in rr: continue
            assert dot(a,b)==-3
            assert dot(r,target)==-2
            assert dot(r,tuple(x-y for x,y in zip(a,b)))%4==0
            power=dot(r,tuple(x-y for x,y in zip(a,b)))//4
            sign=-(b[0]*b[1])
            coeff[power]+=sign
            # Cocycles of the four neutral spin operators, dividing out
            # the RR field-strength tensor's own vector cocycle.
            chain=[r,a,b,v]
            phases.add(sum(phase(chain[i],chain[j]) for i in range(4) for j in range(i+1,4))-phase(a,b))
        assert len(phases)==1
        assert coeff[1]==coeff[-1] and coeff[0]==-2*coeff[1]
        assert abs(coeff[1])==2
        assert sum(coeff.values())==0
        assert abs(sum(c*(-1)**abs(k) for k,c in coeff.items()))==8

m.mp.dps=40
for Q in map(m.mpf, ('-0.35','0','0.4','0.9','1.3')):
    a=1-Q/2
    integral=m.quad(lambda u:m.expm1((a-1)*m.log(u))/(1-u),[0,m.mpf('.5'),1])
    exact=-m.euler-m.digamma(a)
    assert abs(integral-exact)<m.mpf('1e-13')
    for eps in (m.mpf('1e-2'),m.mpf('1e-3')):
        angular=m.quad(lambda f:m.tan(f/2)*m.expm1(-Q*m.log(m.sin(f/2))),[0,m.pi/2,m.pi-eps])
        assert abs(angular-exact)<2*eps**2
assert abs(m.diff(lambda Q:-m.euler-m.digamma(1-Q/2),0)-m.pi**2/12)<m.mpf('1e-35')

x,y,b,G,B,F=s.symbols('x y b G B F',real=True)
d=s.Function('d')(x,y)
U=lambda f: y*(s.diff(f,x)+s.I*s.diff(f,y))
V=lambda f: y*(s.diff(f,x)-s.I*s.diff(f,y))
L=lambda f: U(V(f))-s.I*V(f)
assert s.simplify(L(d)-y**2*(s.diff(d,x,2)+s.diff(d,y,2)))==0
Q1=s.exp(2*s.pi*s.I*x-2*s.pi*y)
assert s.simplify(L(Q1))==0
assert s.simplify(L(Q1*(1+b/y**s.Rational(1,2)))/Q1-b*(2*s.pi*s.sqrt(y)+s.Rational(3,4)/s.sqrt(y)))==0
assert s.simplify((B**2/2+B*G+G**2/2).subs(G,F-B)-F**2/2)==0
# Two protected normalized row moments and a surviving third one. H
# average of exp(-Hr) = (1/2)^3 for gamma(shape=3, rate=r).
def moment(n):
    return s.simplify(sum(c*s.factorial(n+1+k)/2**(n+2+k) for k,c in enumerate([3,-6,2]))/(8*s.gamma(s.Rational(3,2)+n)))
expected=[0,0,1/(40*s.sqrt(s.pi)),3/(70*s.sqrt(s.pi)),1/(21*s.sqrt(s.pi))]
for n,e in enumerate(expected): assert s.simplify(moment(n)-e)==0,(n,moment(n),e)
print("RR spin enumeration, finite kernel, ordered connection, WZ shift and density moments pass")
