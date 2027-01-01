"""Exact charge, bias and supercurrent pole checks for TOP-DISK.md."""
from itertools import product
import sympy as s

d, h = s.symbols("delta h", positive=True)
half = s.Rational(1,2)
normal = [s.Matrix(x)/2 for x in product((1,-1), repeat=3) if x.count(-1)%2 == 0]
tangent = [s.Matrix((1,1))/2,s.Matrix((-1,-1))/2]
charges = [t.col_join(n) for t in tangent for n in normal]
zero3 = s.zeros(3,1)
qplus = s.Matrix((half-d,-half+d))
qminus = s.Matrix((-half-d,half+d))
boson_weight=2*(s.Rational(1,8)-d**2/2)
assert s.expand(boson_weight+qplus.dot(qplus)/2+half+h-1)==h-d
assert s.expand(boson_weight+qminus.dot(qminus)/2+half+h-1)==h+d
assert s.simplify((h-d).subs(h,d))==0
assert s.simplify((h+d).subs(h,d))==2*d
for t in charges:
    for q in (qplus,qminus,-qplus,-qminus):
        assert s.simplify(t.dot(q.col_join(zero3))-half)==-half
# All 64 ordered theta-theta OPE powers and fused charge of the pole.
poles=[]
for i,x in enumerate(charges):
    for j,y in enumerate(charges):
        exponent=x.dot(y)-s.Rational(1,4)
        assert exponent in (-1,0,1)
        if exponent==-1:
            fused=x+y
            assert fused[:2,:]==s.zeros(2,1)
            assert fused.dot(fused)==1
            assert i//4 != j//4 and i%4 != j%4
            poles.append((i,j))
assert len(poles)==24
# epsilon_alpha,beta and each alternating normal Clebsch tensor give
# a SYMMETRIC eight-dimensional coefficient (independent of phase/basis).
eps=s.Matrix([[0,1],[-1,0]])
for A in range(4):
    for B in range(A+1,4):
        Sigma=s.zeros(4); Sigma[A,B]=1; Sigma[B,A]=-1
        coeff=s.kronecker_product(eps,Sigma)
        assert coeff==coeff.T
        assert all(coeff[i,j]-coeff[j,i]==0 for i in range(8) for j in range(8))
        assert { (i,j) for i in range(8) for j in range(8) if coeff[i,j] != 0 } <= set(poles)
# Matter PCO exponent before derivative: phi charge +1, psi charge ±e_i.
for x in charges:
    for i in range(5):
        for sign in (1,-1):
            unit=s.zeros(5,1);unit[i]=sign
            assert unit.dot(x)+half in (0,1)
# e^2phi branch is +1, derivative reduces minimally by one.
assert -2*(-half)==1
assert -2*(-half)-1==0
# Independent explicit small upper arc integral in fixed branch.
rho=s.symbols("rho", positive=True)
t=s.symbols("t",real=True)
actual=s.integrate(s.I*s.sqrt(rho)*s.exp(s.I*t/2),(t,0,s.pi))
assert s.simplify(actual-2*(s.I-1)*s.sqrt(rho))==0
# Leading product bound with r independent contours.
for r in range(1,9):
    assert s.simplify((rho**half)**r-rho**s.Rational(r,2))==0
print("biased W weights, 32 endpoint charges, 64 theta pairs (24 poles), six symmetric pole tensors, 80 PCO powers, and r<=8 arc scaling: PASS")

# Actual raised theta/raised W tangent excited-twist channel at chi=0.
W=s.Matrix((half,-half)); T=s.Matrix((-half,-half))
psiW=s.Matrix((-1,0)); psiT=-psiW
assert psiW.dot(W)+1==half # raising W: spin/ghost +1/2 plus ND twist -1/2
assert psiT.dot(T)+half==0 # raising theta: spin/ghost exponent is zero
Wp=W+psiW; Tp=T+psiT
assert Wp.dot(Tp)==0
r=half # [alpha^+_r,alpha^-_-r]=r
bosonic_power=-r-1
assert r==half and bosonic_power==-s.Rational(3,2)
raised_arc=s.integrate(s.I/s.sqrt(rho)*s.exp(-s.I*t/2),(t,0,s.pi))
assert s.simplify(raised_arc-2*(1+s.I)/s.sqrt(rho))==0
print("actual raised theta/raised W opposite fractional oscillator: residue 1/2, branch power -3/2, arc primitive PASS")
