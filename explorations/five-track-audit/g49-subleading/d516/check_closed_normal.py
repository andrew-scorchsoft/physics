"""Finite ghost/coupling and Gaussian cutoff checks; not a full physical matching proof."""
from fractions import Fraction as F
import itertools
import sympy as s
t=s.Symbol('t')
NS=1+10*t+t*t
NSNS=s.Poly(s.expand((1+t)*NS**2),t)
assert [NSNS.nth(i) for i in range(6)]==[1,21,122,122,21,1]
NSR_image=s.Poly(16*(t+t*t)*NS,t)
assert [NSR_image.nth(i) for i in range(1,5)]==[16,176,176,16]
# The c0^- G BPZ pairing of two tilde duals has sum 5. The two
# canonical insertions have same sum by duality.
for p in [NSNS,NSR_image]:
    pairs=[(a,5-a) for a in range(6) if p.nth(a) and p.nth(5-a)]
    assert all(p.nth(a)==p.nth(b) for a,b in pairs)
assert [(a,5-a) for a in range(2,4)]==[(2,3),(3,2)]
# Possible nonzero X0 images by actual n and c0 (D474,D497).
def lift(n,c0,p0=True):
    return (c0 and n in (0,1)) or (not p0 and n==0)
# all semirelative p0 tilde RR c0 cases at most one c0
for n,m in itertools.product(range(8),repeat=2):
    for a,b in [(False,False),(True,False),(False,True)]:
        assert not(lift(n,a) and lift(m,b))

# Coupling exponent e=2 genus-2+b, inverse closed BPZ gives +2.
components=[]
for genus in range(4):
    for b in range(5):
        typ='sphere' if genus==b==0 else 'closed higher' if b==0 else 'disk' if (genus,b)==(0,1) else 'annulus' if (genus,b)==(0,2) else 'boundary higher'
        components.append((typ,2*genus-2+b,b))
low=set()
for i,j in itertools.product(components,repeat=2):
    if not (i[2] or j[2]):continue # charge-one needs boundary
    e=i[1]+j[1]+2
    if e<=0:low.add((tuple(sorted((i[0],j[0]))),e))
assert low=={(('disk','sphere'),-1),(('annulus','sphere'),0),(('disk','disk'),0)}
assert all(e+2>=1 for _,e,b in components if b)
assert all(e+2>=0 for _,e,b in components if not b)
# Remaining coefficient has ghost1-r and odd parity. Costs in half-integer
# units of weight, even fields reusable, odd generators at most once.
# W,chi,D,lambda,mu,c and conjugates; enough copies to attain minima.
# tuple (gh, parity, 2*weight). c has cost zero but nilpotent.
gens=[(0,0,2)]*4+[(0,0,2)]*6+[(0,0,4)]*3+[(0,1,3)]*16+[(1,1,0)]
gens += [(-1,1,6)]*10+[(-1,1,4)]*3+[(-1,0,5)]*16+[(-2,0,8)]
states={(0,0,0)}
for gh,par,w in gens:
    old=states.copy()
    maxocc=1 if par else (6//w if w else 1)
    for q,p,k in old:
        for n in range(1,maxocc+1):
            if k+n*w<=6:states.add((q+n*gh,(p+n*par)%2,k+n*w))
mins=[min(k for q,p,k in states if q==1-r and p==1) for r in range(3)]
assert mins==[0,3,4]
assert [F(k-r,2) for r,k in enumerate(mins)]==[0,1,1]

# Common Gaussian packet norm and centre integration. d-dimensional
# e^{-m |x|²/(2R²)} has integral (2π/m)^{d/2} R^d.
R=s.Symbol('R',positive=True)
p=s.pi
def vol(d,m):return (2*p/s.Integer(m))**(d//2)*R**d
norm=vol(10,2)
assert norm==p**5*R**10
assert s.simplify(1/norm)==1/(p**5*R**10)
assert s.simplify(vol(4,1)/norm)==4/(p**3*R**6)
assert s.simplify(vol(10,3)/norm)==s.Rational(2,3)**5
# Sphere convolution rhohat(u)rhohat(v)rhohat(-u-v):
# exponent -(u²+v²+(u+v)²)/2; one-dimensional covariance.
A=s.Matrix([[2,1],[1,2]])
Ai=A.inv()
assert Ai==s.Matrix([[s.Rational(2,3),-s.Rational(1,3)],[-s.Rational(1,3),s.Rational(2,3)]])
# 10 dimensions, E||u||²=20/3. A first-degree analytic residue has an
# O(R^-1) absolute bound by Cauchy-Schwarz; quadratic example exact O(R^-2).
assert 10*Ai[0,0]==s.Rational(20,3)
assert s.simplify((10*Ai[0,0]/R**2)*vol(10,3)/norm)==s.Rational(640,729)/R**2
print('PASS ordinary MSV p0 ghost-range and G image, Euler/weight census, Gaussian volume and sphere cutoff estimates')
