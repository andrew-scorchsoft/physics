"""D381. Exact algebra and normalisations for SURFACE.md. Python 3 + SymPy."""
from functools import lru_cache
from itertools import product, combinations
from pathlib import Path
import sys
import sympy as s

here = Path(__file__).resolve().parent
directory = here.parent / "d371"
sys.path.insert(0, str(directory))
import check_descent as d

I, pi, Q = s.I, s.pi, s.Rational
def exact(z):
    assert s.simplify(z) == 0, z

# All eight zero-divergence operations on the same graded cyclic action.
for A,t in product(range(4),range(2)):
    op = d.charge(A,t)
    assert all(not any(k in word for word in z) for k,z in op.items())
    for action in [d.V,d.Sh,d.D(0,0),d.D(0,1),d.D(1,1)]:
        d.check(d.derive(op,action),{},"invariance")
    for B,C in d.pairs:
        rhs = d.add(((2*t-1)*int(A==B),d.l(t,C)), (-(2*t-1)*int(A==C),d.l(t,B)))
        d.check(d.derive(op,d.X(B,C)),rhs,"central Z")
    for u,B in product(range(2),range(4)):
        rhs = d.add((8*(2*t-1)*int(A==B),d.D(u,t)))
        d.check(d.derive(op,d.l(u,B)),rhs,"central l")
print("Eight full actions and all central restrictions OK.")

# Independently recover the four-variation coefficient for the trace square.
# Work with the abelian restriction of the free words.
def keep_central(op):
    return {k:d.cyclic(v) for k,v in op.items() if k[0] in ("X","l","D")}
w = d.mul(d.c,d.c)
for op in reversed(d.Q):
    w = d.derive(keep_central(op),w)
d.check(w,d.add((64,d.con(d.D,d.D))),"central width")

pauli = [s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-I],[I,0]]),s.diag(1,-1)]
e = I*pauli[1]
kr = s.kronecker_product
S = [kr(e,s.eye(2)),kr(pauli[2],e),kr(pauli[0],e),
     I*kr(e,pauli[0]),I*kr(s.eye(2),e),I*kr(e,pauli[2])]
pairs = list(combinations(range(4),2))
Smat = s.Matrix([[a[i,j] for a in S] for i,j in pairs])
J = s.Matrix(6,6,lambda i,j: s.LeviCivita(*pairs[i],*pairs[j]))
assert Smat.T*J*Smat == -2*s.eye(6)
x = s.Matrix(s.symbols("x:6",real=True))
sq = (x.T*x)[0]
z = Smat*x
exact(z[0]*z[5]+x[1]**2+x[4]**2)
# det of the mixed mass block for a non-axis transverse displacement
exact((2*sum((x[i]*S[i] for i in range(6)),s.zeros(4))).det()-16*sq**2)
der = Smat.T.inv()*x
exact((der.T*J*der)[0]/2+sq/4)
alpha2 = I/(4*s.sqrt(2))
assert alpha2**2 == -Q(1,32)
assert alpha2**(-2) == -32

# The Fourier convention and sign of the Gaussian auxiliary.
p,b,c = eta = s.symbols("p b c",real=True)
v,w,t = s.symbols("v w t",real=True)
Dh = s.sqrt(2)*s.Matrix([[p+I*b,-c],[-c,-p+I*b]])
qnorm = p*p+b*b+c*c
N = alpha2*s.Matrix([[v+I*w,-t],[-t,-v+I*w]])
src = -2*sum((-1)**(i+j)*N[i,j]*Dh[1-i,1-j] for i,j in product(range(2),repeat=2))
exact(src-I*(p*v+b*w+c*t))
exact(Dh.det()+2*qnorm)
exact((s.eye(2)-I*sum((eta[j]*pauli[j] for j in range(3)),s.zeros(2))).det()-1-qnorm)
print("Sampler spin, massive determinant, trace-square descent and Fourier signs OK.")

# Repeated transfers as an exterior recurrence. Left derivations on the
# inserted product give the signs for all 105 possible matchings.
A,B,C = s.symbols("A B C")
D = s.Matrix([[A,B],[B,C]])
K = s.zeros(4)
for (i,j), y in zip(pairs, x):
    K[i,j],K[j,i] = y,-y
mat = kr(D.adjugate(),K)
@lru_cache(None)
def recur(occupied):
    if len(occupied)==8:
        return s.Integer(1),1
    i = min(set(range(8))-set(occupied))
    terms = 0
    count = 0
    for j in set(range(8))-set(occupied)-{i}:
        new = (i,j)+occupied
        sign = (-1)**sum(a>b for a,b in combinations(new,2))
        pf,n = recur(tuple(sorted(new)))
        terms += sign*mat[i,j]*pf
        count += n
    return terms,count
pf,count = recur(())
assert count==105
assert s.expand(pf-D.det()**2*((x.T*J*x)[0]/2)**2)==0
conv = (-32)/(16*alpha2**2*8**4*4)
assert conv == Q(1,256)
print("All 105 pairings and q^4 F = (q^2/256) Delta_x^2 B OK.")

u,q,a = s.symbols("u q a",positive=True)
def lap(expr):
    return 4*u*s.diff(expr,u,2)+12*s.diff(expr,u)
F1 = 4*pi**2*s.diff(1/(u**2+q),u,4)
B1 = 64*pi**2*u**2/(u**2+q)
exact(q**4*F1-conv*q**2*lap(lap(B1)))
# Compact C^4 polynomial interpolation on 1<=|x|<=2 for the boundary sign.
j = s.Symbol("j")
fade = 1-630*s.integrate(j**4*(1-j)**4,(j,0,(u-1)/3))
for order in range(5):
    assert s.diff(fade,u,order).subs(u,1)==int(order==0)
    assert s.diff(fade,u,order).subs(u,4)==0
shell = pi**3*s.integrate(s.expand(lap(lap(u*fade))),(u,1,4))/2
assert shell==-48*pi**3
def gaussian(n):
    return s.gamma(n+Q(3,2))/(4*pi**2*a**(n+Q(3,2)))
def compensate(n):
    return s.simplify(Q(7,2)*gaussian(n)-a*gaussian(n+1))
assert compensate(2)==0
assert compensate(3)==-105/(64*pi**Q(3,2)*a**Q(9,2))
R = s.diff(3/s.sqrt(pi*a),a,4)
LHS = a*s.diff(R,a)+Q(7,2)*R
RHS = -conv*shell*compensate(3)
exact(RHS/LHS-pi**2/64)
print("Charge-one local equation, compact shell, compensation and B factor OK.")

# Power arithmetic only. Geometric hypotheses and noncompact estimates are analytic.
assert -14+12 == -2
assert -8+12-6 == -2 and -8+Q(3,2)+Q(21,2)-6 == -2
assert -6+12-4-2==0
for cost in [2,Q(5,2),3,Q(3,2)]:
    assert -6+cost+Q(3,2)<0

k,C,alpha,V,s1,s2 = s.symbols("k C alpha V s1 s2",positive=True)
N = k*k-1
Z = 2**(3*k*k+6*k-3)*pi**(9*k*k/2+2*k-1)*s.sqrt(k)*V*s1/k
L = 2**(3*N)*pi**(9*N/2)*V
U = L*s2/k**2
Ak = Z/(16*pi*k)**Q(3,2)
Bk = pi**2/64*(64*pi**2)**k*U
exact(Bk/Ak-s2/s1)
exact(k**3*k**(-4)*k-1)
def moment(n):
    return (16*k*C)**Q(n,2)*s.gamma(Q(n+3,2))/s.gamma(Q(3,2))
H = pi**2*alpha*(s2/s1)*moment(1)/(8*k*C)
flip = -4*pi**2*alpha*(s2/s1)*moment(1)/(2*moment(2))
exact(flip+Q(2,3)*H)
exact(2*pi**2*alpha*(s2/s1)*moment(3)/(8*k*C)**2-8*H)
assert (s2/s1).subs({s2:5,s1:3})==Q(5,3)
assert (U/L).subs({k:2,s2:5})==Q(5,4)
print("Boundary vs pure units, arithmetic and two-bulk normal-flip relation OK.")

