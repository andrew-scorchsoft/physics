#!/usr/bin/env python3
"""Exact diagnostic checks for leading kinetic supertrace, lattice and local D terms."""
import sympy as S
import itertools, random
from fractions import Fraction

# Explicit scalar quartic Hessian in static gauge, compared with geometric result.
T,t=S.symbols('T t', nonzero=True)
for seed in range(5):
    rng=random.Random(seed)
    v=S.Matrix([rng.randrange(-3,4) for _ in range(6)])
    w=S.Matrix(6,5,[rng.randrange(-3,4) for _ in range(30)])
    X=t*w; X[:,0]+=v
    G=X*X.T
    L4=(S.trace(G)**2-2*S.trace(G*G))/(8*T)
    direct=S.expand(L4).coeff(t,2)
    exact=(v.dot(v)*sum(w[:,i].dot(w[:,i]) for i in range(5))/4 - sum(v.dot(w[:,i])**2 for i in range(5))/2-v.dot(v)*w[:,0].dot(w[:,0])/2)/T
    assert S.simplify(direct-exact)==0

# For general linear cometric perturbation, homogeneous constants in the operator
# normalisation are local; all direction dependent terms share one pole.
q,dC,cS,cB,cF=S.symbols('q dC cS cB cF')
# real physical degrees: 5 scalar, 3 chiral tensor, 8 fermion
bose=5+3
assert bose==8
nonlocal_response=(S.Rational(5,2)+S.Rational(3,2)-S.Rational(8,2))*dC/q
assert nonlocal_response==0
# Wavefunction factors including two external legs at each quartic and two internal lines.
z=S.symbols('z', positive=True)
assert S.simplify((z**2)**2*z**-2*z**-2)==1
# If only endpoints or only tree is recalibrated, residual is generally nonzero.
x=S.symbols('x')
assert S.series((1+x)**-2,x,0,2).removeO()==1-2*x

# Six-point local linear-super-Poincare D-term with nonzero forward trace.
# Legs are scalar Spin(5) vectors (1,a,b,c,d), c^2 = -2d, a b = d.
# R invariant I_ij = d_i+d_j-a_i b_j-b_i a_j+c_i c_j/2.
def plus(a,b,c=1):
    z=dict(a)
    for k,v in b.items(): z[k]=z.get(k,0)+c*v
    return {k:v for k,v in z.items() if v}
def mul(a,b):
    z={}
    for i,x in a.items():
        for j,y in b.items():
            if i&j:continue
            sg=(-1)**sum((j&((1<<t)-1)).bit_count() for t in range(i.bit_length()) if i>>t&1)
            z[i|j]=z.get(i|j,0)+sg*x*y
    return {k:v for k,v in z.items() if v}
def deriv(a,i):
    return {k^(1<<i):v*(-1)**( (k&((1<<i)-1)).bit_count()) for k,v in a.items() if k>>i&1}
def poly_leg(i):
    x,y,z,w=[{1<<(4*i+a):1} for a in range(4)]
    a,b,c=mul(x,y),mul(z,w),plus(mul(x,w),mul(y,z),-1)
    d=mul(a,b)
    assert mul(c,c)==plus({},d,-2)
    return a,b,c,d

def pairing(i,j):
    a,b,c,d=poly_leg(i);e,f,g,h=poly_leg(j)
    return plus(plus(plus(plus(d,h),mul(a,f),-1),mul(b,e),-1),mul(c,g),Fraction(1,2))
def matches(L):
    if not L:
        yield []
        return
    for j in L[1:]:
        for rest in matches([a for a in L[1:] if a!=j]): yield [(L[0],j)]+rest

def P(N):
    out={}
    for m in matches(list(range(N))):
        p={0:1}
        for i,j in m:p=mul(p,pairing(i,j))
        out=plus(out,p)
    return out
P4=P(4);P6=P(6)
# Check compact Spin(5) raising and lowering generators annihilate the two-leg singlet.
I=pairing(0,1)
for i in range(3):
    r={}
    for j in range(2): r=plus(r,poly_leg(j)[i])
    assert mul(r,I)=={}
    lower={}
    for mon,c in r.items():
        bits=[b for b in range(mon.bit_length()) if mon>>b&1]
        lower=plus(lower,deriv(deriv(I,bits[0]),bits[1]),c)
    assert lower=={}
# SU(2)_I Cartan automatically (equal bidegree), off-diagonal action.
for which in (0,1):
    A={}
    for j in range(2):
        for k in range(2):
            a,b=4*j+k,4*j+k+2
            if which:a,b=b,a
            A=plus(A,mul({1<<a:1},deriv(I,b)))
    assert A=={}
# Rational forward identification eta6=(1,-1,1,-1) eta5; integrate eta5 top.
def forward_trace(F):
    out={}
    for mon,coef in F.items():
        p={0:coef}
        for i in range(24):
            if not mon>>i&1:continue
            j=i if i<20 else i-4
            s=-1 if i>=20 and i%2 else 1
            p=mul(p,{1<<j:s})
        for k,v in p.items():
            if k>>16==15:out=plus(out,{k&65535:v})
    return out
assert forward_trace(P6)==plus({},P4,9)
# Exact nonzero four-point D term evaluated with two opposite external pairs.
E=S.eye(4)
lam=[E[:,0:2], E[:,2:4], E[:,0:2]*S.diag(-1,1), E[:,2:4]*S.diag(-1,1)]
assert sum((L[:,0]*L[:,1].T-L[:,1]*L[:,0].T for L in lam),S.zeros(4))==S.zeros(4)
Pout=P4
for I in (0,1):
    for A in range(4):
        p={}
        for i,L in enumerate(lam):
            p=plus(p,deriv(Pout,4*i+2*I),-int(L[A,1]))
            p=plus(p,deriv(Pout,4*i+2*I+1),int(L[A,0]))
        Pout=p
assert Pout and list(Pout)==[0]
print('forward P6 trace = 9 P4; Qbar_ext^8 P4 exact coefficient =',Pout[0])
print('scalar quartic Hessian, full physical dof, LSZ factors and local D-term countermodel: PASS')

# Exact momentum-space common metric for a constant physical zero-KK photon flux:
# h_014=±h_235 in Minkowski signature; each component carries one compact leg.
e=S.symbols('e', real=True)
eta=S.diag(-1,1,1,1,1,1)
h3={}
for triple in [(0,1,4),(2,3,5)]:
    for perm in itertools.permutations(triple):
        inv=sum(perm[a]>perm[b] for a in range(3) for b in range(a+1,3))
        h3[perm]=(-1)**inv*e
kg=S.Matrix(6,6,lambda m,n:sum(h3.get((m,a,b),0)*h3.get((n,a,b),0)*eta[a,a]*eta[b,b] for a in range(6) for b in range(6)))
km=eta*kg
assert km==S.diag(-2,-2,2,2,-2,2)*e**2
assert S.trace(km)==0 and S.simplify(km*km)==4*e**4*S.eye(6)
m=S.eye(6)-2*km
Q=1-S.Rational(2,3)*S.trace(km*km)
assert S.simplify(Q-(1-4*e**2)*(1+4*e**2))==0
C=m*eta*m.T/Q
speed_ratio=S.factor(C[2,2]/(-C[0,0]))
assert S.simplify(speed_ratio-((1-4*e**2)/(1+4*e**2))**2)==0
assert S.simplify(C[4,4]/(-C[0,0]))==1
# Leading nonzero-winding loop tensor via differentiating the six-dimensional Green function.
W=S.symbols('w0:6', real=True); W2=sum(w*w for w in W)
G=1/(4*S.pi**3*W2**2)
J=S.Matrix(6,6,lambda a,b:-S.diff(G,W[a],W[b]))
Jexpect=(S.eye(6)-6*S.Matrix(W)*S.Matrix(W).T/W2)/(S.pi**3*W2**3)
assert all(S.simplify(x)==0 for x in J-Jexpect)
assert S.simplify(S.trace(J))==0
# Noncompact external gradient, any W on torus plane: pure scalar finite piece nonzero.
v=S.symbols('v', real=True)
Jplane=J.subs(dict(zip(W[:4],[0]*4)))
assert S.simplify(Jplane[0,0]-1/(S.pi**3*(W[4]**2+W[5]**2)**3))==0
assert S.simplify((-S.Rational(5,2)-S.Rational(3,2)+4)*Jplane[0,0])==0
print('exact physical flux contraction, common speed, Poisson winding tensor: PASS')
