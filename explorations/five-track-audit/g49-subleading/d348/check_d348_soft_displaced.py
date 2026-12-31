from fractions import Fraction as F
from itertools import product
from collections import defaultdict
import sympy as s
import mpmath as mp

sp=[tuple(F(a,2) for a in t) for t in product([-1,1],repeat=5) if t.count(-1)%2==0]
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def coc(a,b):return sum(a[i]*b[j] for i in range(5) for j in range(i))
def phase(*seq):return sum(coc(a,b) for i,a in enumerate(seq) for b in seq[i+1:])
for axis in range(2,5):
    e=tuple(int(i==axis) for i in range(5))
    for r in [(F(1,2),F(-1,2),0,0,0),(F(-1,2),F(1,2),0,0,0)]:
        for u in [e,neg(e)]:
            a=add(r,u);res=defaultdict(int)
            for A,B in product(sp,repeat=2):
                if add(A,B)!=neg(u):continue
                assert (phase(neg(r),A,B,a)+coc(u,r)-phase(neg(r),r)-coc(A,B))%2==0
                res[dot(A,a),dot(B,a)]+=1 if B[0]!=B[1] else -1
            assert dict(res)=={(-F(1,2),-F(1,2)):-4,(-1,0):2,(0,-1):2}
print('All six normal directions: −4,+2,+2 reflection counts.')

zeta,Q,alpha,C,delta=s.symbols('zeta Q alpha C delta',nonzero=True)
q,p,xx=s.symbols('q p x',real=True)
phi=s.pi-delta
term=s.I*zeta/(s.pi*alpha)*s.tan(phi/2)*s.exp(s.I*zeta*phi/s.pi)
res=s.limit(delta*term,delta,0)
assert s.simplify(res-2*s.I*zeta*s.exp(s.I*zeta)/(s.pi*alpha))==0
pref=-s.pi*alpha/(8*C)
# Canonical mixed mass h=x²/8, pure charge translation x_phys=π√(α/2)x.
a=s.pi*s.sqrt(alpha/2); phase=s.exp(s.I*q*a*xx)
expected=-s.diff(xx**2/8,xx)*s.diff(phase,xx)/C
assert s.simplify((pref*res).subs(zeta,q*a*xx)-expected)==0
realres=s.simplify((res+res.subs(zeta,-zeta))/2)
assert s.simplify(realres+2*zeta*s.sin(zeta)/(s.pi*alpha))==0
print('DD residue normalisation and sign matches retained SWY translation current.')

# Stable finite part via subtracting 1/(π−φ) globally, then analytic constant log π.
mp.mp.dps=55
for q in [mp.mpf('-.4'),mp.mpf('0'),mp.mpf('.4')]:
    for zz in [mp.mpf('.1'),mp.mpf('.03'),mp.mpf('.01')]:
        # α′=1, p²=−Q
        e=lambda th:mp.sin(th/2)**(-q)
        f=lambda th:e(th)*(-q*mp.cos(zz*th/mp.pi)-zz/mp.pi*mp.sin(zz*th/mp.pi)*mp.tan(th/2))
        rr=-2*zz*mp.sin(zz)/mp.pi
        cutoff=mp.mpf('1e-17')
        raw=mp.quad(f,[0,mp.pi/2,mp.pi-cutoff])+rr*mp.log(cutoff)
        stable=mp.quad(lambda th:f(th)-rr/(mp.pi-th),[0,mp.pi/2,mp.pi-mp.mpf('1e-23')])+rr*mp.log(mp.pi)
        assert abs(raw-stable)<mp.mpf('1e-15')
        coincident=-q*mp.beta((1-q)/2,mp.mpf('.5'))
        assert abs(stable-coincident)<20*zz**2
# Q=0: finite part of φ tan(φ/2) is zero.
cutoff=mp.mpf('1e-10')
integ=mp.quad(lambda th:th*mp.tan(th/2),[0,mp.pi/2,mp.pi-cutoff])+2*mp.pi*mp.log(cutoff)
assert abs(integ)<mp.mpf('1e-8')
print('Uniform finite-part scaling and angular-subtracted small-ζ zero passed.')
