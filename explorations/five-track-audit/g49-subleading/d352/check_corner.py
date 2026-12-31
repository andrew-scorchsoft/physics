import sympy as s
from itertools import product
u,v,a=s.symbols('u v a', real=True)
x,y,z=s.symbols('x y z')
bc=(x-y)*(x-z)*(y-z)
D0=s.diff(bc,y).subs({x:u,y:u,z:v})
Di=s.diff(bc,z).subs({x:u,y:v,z:v})
assert s.simplify(D0+(u-v)**2)==0
assert s.simplify(Di+(u-v)**2)==0
# Equal NS norms; R relative spin sign and crossing of odd spin through
# a one-c versus two-c block compensate in the unraised BPZ norm.
C=s.symbols('C',nonzero=True)
assert s.simplify(D0*(-1)*(-C)/(u-v)**2-Di*C/(u-v)**2)==0
# Each placement needs the ordinary three-c and eta-dxi double pole,
# with picture factors -1,+1 and the mixed spin/twist simple pole.
P=(u-v)*(u-a)*(v-a)
for eta,ordinary in [(u,v),(v,u)]:
    result=P/(u-v)*(ordinary-a)**(-1)*(eta-a)/(eta-a)**2
    assert s.cancel(result)==1
# Pure DD GSO zero weight from -1/2 base after c1.
# All other modes raise level by at least one (or c0 zero weight).
levels=[(kind,1+g+c0) for kind,g in [('beta',-1),('psi',0),('gamma',1)] for c0 in (0,1)]
assert [q for q,g in levels if g==0]==['beta']
assert [q for q,g in levels if g==1]==['beta','psi']
assert [q for q,g in levels if g==2]==['psi','gamma']
# Ramond ground canonical ghost degrees.
rg=[1+n+c0 for n,c0 in product(range(4),(0,1))]
assert rg.count(1)==1 and rg.count(2)==2
assert {(i,j) for i,j in product(set(rg),repeat=2) if i+j==3}=={(1,2),(2,1)}
assert (-1-1-1)!=-2 and (-1-1-2)!=-2
# The simple-pole χλ fusion has a nonzero generic odd level-one profile.
# Realized by weights from 5 bosonized fermion pairs, f picks opposing charge.
f=s.Matrix([1,0,0,0,0]); sp=s.Matrix([-s.Rational(1,2),s.Rational(1,2),-s.Rational(1,2),s.Rational(1,2),-s.Rational(1,2)])
assert f.dot(sp)==-s.Rational(1,2)
assert all(abs(c)==s.Rational(1,2) for c in sp+f)
t=s.symbols('t'); phi=s.symbols('phi1'); H=s.Matrix(s.symbols('H1:6'))
l=-phi/2+s.I*(f-sp).dot(H)
E=s.exp(t*l)
assert s.expand(s.series(E-E.subs(t,-t),t,0,2).removeO())==s.expand(2*t*l)
assert l!=0
# 4⊗4 has no invariant singlet: sum of same-chirality SO6 spin weights nonzero.
S=[s.Matrix([s.Rational(c,2) for c in w]) for w in product((-1,1),repeat=3) if s.prod(w)==1]
assert len(S)==4 and all(a+b!=s.zeros(3,1) for a,b in product(S,repeat=2))
# actual outer and inner dimensions, picture counts
assert -3+3==0 and -3+2+3==2 and 0+2+1==3
assert -2-(-1-1-1)==1 and -2-(-s.Rational(1,2)-s.Rational(1,2)-1)==0
assert -2-(-s.Rational(3,2)-s.Rational(1,2)-1-1)==2
print('all cluster grading, pairing, distance and odd-level checks passed')
# Direct b-ghost contraction of the actual level-one outer test Z.
b=s.symbols('b')
def c3(ps):
    x,y,z=ps
    return (x-y)*(x-z)*(y-z)
def b4(ps):
    return sum((-1)**i*c3(ps[:i]+ps[i+1:])/(y-p) for i,p in enumerate(ps))
g0=s.diff(b4([u,b,v,a]),b).subs(b,u)
gi=s.diff(b4([u,v,b,a]),b).subs(b,v)
G=s.factor(g0-gi)
assert s.cancel(G+(u-a)*(v-a)*(u-v)**3/((y-u)**2*(y-v)**2))==0
E=s.cancel(G*(y-u)**2*(y-v)**2*(y-a)**4)
assert s.cancel(E/(2*(y-a)**3)-s.diff(E/(y-a)**2,y)/4)==0
C=s.cancel(3*E/(2*(y-a)**4)-s.diff(E/(y-a)**3,y)/2)
assert s.cancel(C+(u-a)*(v-a)*(u-v)**3)==0
shape=s.cancel(C/(u-v)**2/(u-a)**2/(v-a)**2)
assert s.cancel(shape+(u-v)/(u-a)/(v-a))==0
assert shape.subs({u:0,v:1,a:-1})==s.Rational(1,2)
print('independent exterior level-zero cancellation and level-one nonzero Wick checks passed')
# Inner c∂η∞ vertical representative: retain inverse-map derivative.
L,bvar=s.symbols('L bvar')
ker=-L**2/(L-bvar)**2+2*L/(L-bvar)
assert s.cancel(ker-(1-bvar**2/(L-bvar)**2))==0
assert s.limit(L**2*(ker-1),L,s.oo)==-bvar**2
assert s.limit(L**2*s.diff(ker,bvar),L,s.oo)==-2*bvar
assert s.limit(L**2*s.diff(ker,bvar,2).subs(bvar,0),L,s.oo)==-2
t=s.symbols('t');z0=a+t;w0=a-t
f=1/(v-a)-1/(v-w0)
Gi=s.factor(f*(-2*w0)-(-a*a+w0*w0)/(v-w0)**2)
assert s.cancel(Gi-t**2*(-3*a+2*t+v)/(v-a)/(v-a+t)**2)==0
Fi=s.factor((v-w0)**2/((z0-u)*(u-w0))*Gi)
Di=s.factor(Fi-Fi.subs(t,-t))
assert s.cancel(Di-4*t**3/(v-a)/(t*t-(u-a)**2))==0
print('inner level-one vertical pairing representative passed')
