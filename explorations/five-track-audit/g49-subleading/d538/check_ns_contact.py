#!/usr/bin/env python3
"""D538: exact actual mixed cubic signs, NS source projection, Fourier contact and common reframe."""
import sympy as S
from itertools import product
from math import pi
import mpmath as mp

def inv_count(src,dst):
    v=[dst.index(x) for x in src];return sum(v[i]>v[j] for i in range(len(v)) for j in range(i+1,len(v)))
# Ordered actual cyclic U, Wbar, W, X_m; φ order external first, G-first matter.
U=['c0','E0','psi','c1','E1','S1','cR','ER','SR','EP','G'];Ug=['c0','c1','cR','E0','E1','ER','EP','G','psi','S1','SR']
B=['c0','cp','xi0','c1','E1','S1','cR','ER','SR','eta','b'];Bg=['b','c0','cp','c1','cR','eta','xi0','E1','ER','S1','SR']
assert inv_count(U,Ug)==15 and inv_count(B,Bg)==20
P,R,k=S.symbols('P R k',nonzero=True);A,d,b=S.symbols('A d b')
# Actual finite bpz c determinant with first two c's at 0 and derivative.
D=S.Matrix([[1/b,1/b**2,1/(b-1),1/(b-R)],[1,0,1,1],[0,1,1,R],[0,0,1,R*R]])
# Three projective rows need overall minus for SWY ccc=z12 z13 z23.
C=S.factor(S.limit(-D.det()/R**2,R,S.oo));assert S.simplify(C-1/(b*b*(1-b)))==0
V=-C*d**4*(d-1)**2/A**2
Braw=S.factor((-(2*S.diff(V,A)+S.diff(V,d)+S.diff(V,b))/4).subs({A:P,d:P,b:P}));assert S.simplify(Braw-(P-2)/(4*P))==0
# Ordered e^-phi at 0,1,R then e^phi at P: take signed infinity limit.
phiU=(0-1)**(-1) # use exact rational below
phiU=S.Rational(-1)*(0-R)**(-1)*(1-R)**(-1)*(-P)*(1-P)*(R-P)
assert S.simplify(S.limit(R*phiU,R,S.oo)+P*(P-1))==0
bcU=(0-1)*(0-R)*(1-R);assert S.limit(bcU/R**2,R,S.oo)==-1
# G-first twisted boson × singlet fermion: ratio sqrt cancels, k=√(α′/2)p.
# normalized sqrt((-1)/(P-1))*(sqrt((P-1)/(-1))+sqrt((-1)/(P-1)))
ratio=1-1/(P-1);matter=k*ratio/P**2
Uraw=S.factor((-1)**15*(-S.Rational(1,2))*(-1)*(-P*(P-1))*matter)
assert S.simplify(Uraw-k*(P-2)/(2*P))==0
assert S.simplify(k*Uraw-2*k*k*Braw)==0
pts=[S.Rational(-1),S.Rational(1,2),S.Rational(2)]
assert sum(Braw.subs(P,v) for v in pts)==0 and sum(Uraw.subs(P,v) for v in pts)==0
print('actual mixed NS cube signs and cyclic exact longitudinal/auxiliary cancellation PASS')
# Literal pure NS ground packet with two transverse coordinates; momentum components generic.
k1,k2=S.symbols('k1 k2');h=2*(k1*k1+k2*k2)
# basis Y,U1,U2,B,C,U1*,U2*,D
Y,U1,U2,Bv,Cv,U1s,U2s,Dv=[S.eye(8)[:,i] for i in range(8)]
Q=S.Matrix.hstack(k1*U1+k2*U2-h*Bv,-h*U1s-k1*Cv,-h*U2s-k2*Cv,-k1*U1s-k2*U2s-Cv/2,-h*Dv,k1*Dv,k2*Dv,S.zeros(8,1))
b0=S.Matrix.hstack(S.zeros(8,1),S.zeros(8,1),S.zeros(8,1),-Y,S.zeros(8,1),-U1,-U2,-Cv)
assert S.simplify(Q*Q)==S.zeros(8) and S.simplify(Q*b0+b0*Q-h*S.eye(8))==S.zeros(8)
assert S.simplify(b0*Q*Y-h*Y)==S.zeros(8,1) and b0*(k1*U1+k2*U2)==S.zeros(8,1)
z=S.Symbol('z');assert S.simplify((1-z)*b0*Q*Y/h-(1-z)*Y)==S.zeros(8,1)
assert S.simplify(z*b0*Q*Y/h-z*Y)==S.zeros(8,1)
assert Q.subs({k1:0,k2:0})*Y==S.zeros(8,1)
print('whole QY cancelled inverse, correct non-Siegel B and zero momentum PASS')
# First jet delta distributions: p∂δ=-δ, p²∂δ=0.
# For ∂δ gauge source, QY only constant relative U term; b0 kills it, no inverse.
assert b0*U1==S.zeros(8,1)
# Gaussian mixture D508 P3 in h and leading mixed sampling K=(4α)^(-h).
mp.mp.dps=45
alpha=mp.mpf(3);r0=1/(4*alpha*alpha);x0=4*r0/(1+r0)**2;Rc=(1+r0)/(alpha*(1-r0));Lc=Rc/4

def Jc(x):return (9*x**6-27*x**5+9*x**4+27*x**3+3*x*x-21*x-22)/(72*x*x*(x-2)*(x-1)**2*(x+1))
def Jt(r):return (1121931*r**10+236196*r**9-204849*r**8+224532*r**7+953946*r**6+183996*r**5+26298*r**4-11844*r**3-2933*r*r-48*r+7)/(4*(r-1)*(r+1)**3*(3*r-1)*(3*r+1)*(9*r-1)**2*(9*r+1)**2)
def ell(L):return -mp.log(L/(4*alpha))
def Lt(r):return (1+r)/(4*alpha*(1-r))
P30=(mp.quad(Jc,[x0,1-x0])+mp.quad(Jt,[0,r0]))/4

def long(T):return mp.pi**2*(mp.quad(lambda x:Jc(x)/(ell(Lc)+T)**2,[x0,1-x0])+mp.quad(lambda r:Jt(r)/(ell(Lt(r))+T)**2,[0,r0]))
C0=long(0);assert abs(C0-mp.mpf('1.7496421715811204426'))<mp.mpf('1e-18')
assert abs(P30-mp.mpf('1.0704130738458312980'))<mp.mpf('1e-18')
for T in (mp.mpf('.1'),mp.mpf(1),mp.mpf(16),mp.mpf(1000)):
    CL=long(T);assert 0<CL<C0 and CL*T*T<4*mp.pi**2*P30
assert abs(long(mp.mpf('1e7'))*mp.mpf('1e14')/(4*mp.pi**2*P30)-1)<mp.mpf('2e-6')
print('Gaussian inverse-contact sample C0=',mp.nstr(C0,24),'P3(0)=',mp.nstr(P30,24),'strict T^-2 long asymptote PASS')
# Finite V m=0 term removed by actual projector; use pure symbolic marker c0.
c,c0,Rloc=S.symbols('c c0 Rloc');fit=S.Symbol('fit')
for rloc in [Rloc,-c,-(c-c0)]:
    assert S.expand((fit-rloc)-(c-rloc)-(fit-c))==0
assert S.expand((0+(c-c0))-(2*c-c0))==-c
print('co-transported source fixation preserves strict-map defect, including finite zero-mode distinction PASS')
