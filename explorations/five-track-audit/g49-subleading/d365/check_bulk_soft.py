#!/usr/bin/env python3
"""D365 scalar connection, canonical bulk propagator transport and mixed IR powers."""
import sympy as s
I=s.I; b,y=s.symbols('b y',positive=True); P2=s.symbols('P2',nonzero=True)
# L3=−b φ(∂a)^2. Two T external (δφ,δa)=(-i,1)/√2.
# q1²=q2²=0: q1·q2=P²/2, q1·P=q2·P=P²/2.
phiT=-I/s.sqrt(2); aT=1/s.sqrt(2)
Jphi=2*b*aT*aT*(P2/2)
Ja=2*b*phiT*aT*(-P2/2)*2
assert s.simplify(Jphi/P2)==b/2 and s.simplify(Ja/P2)==I*b
T=s.symbols('T')
assert s.diff(b*(aT*T)**2/2,T,2)==b/2 and s.diff(-b*(phiT*T)*(aT*T),T,2)==I*b
print('ordinary-coordinate scalar cubic cancelled propagator equals normal-coordinate shift')
# Same-chirality sigma tangent metric norm zero, TT graviton source vanishes.
v=s.Matrix([phiT,aT]); assert (v.T*v)[0]==0
# Hyperbolic Riemann normal metric g=I−b² T² vv^T/3 along null complex tangent.
N=v*v.T; assert N*N==s.zeros(2)
g=s.eye(2)-b*b*T*T*N/3; inv=s.eye(2)+b*b*T*T*N/3
E=s.eye(2)+b*b*T*T*N/6
assert (g*inv).applyfunc(s.simplify)==s.eye(2)
assert (E.T*g*E).applyfunc(s.simplify)==s.eye(2)
assert (E*E.T-inv).applyfunc(s.simplify)==s.zeros(2)
# Canonical two-photon bulk scalar source and inverse sigma metric.
for sig in (-1,1):
 for sig2 in (-1,1):
    ell=s.Matrix([I*sig,-1])/y; ell2=s.Matrix([I*sig2,-1])/y
    assert s.simplify((ell.T*(b*b*y*y*s.eye(2))*ell2)[0])==b*b*(1-sig*sig2)
print('bulk scalar propagator and source frame transport exact')
# Generic inverse operator derivative identity (test matrix, noncommuting K0,K1,K2).
z=s.symbols('z');K0=s.Matrix([[3,1],[1,2]]);K1=s.Matrix([[1,3],[3,4]]);K2=s.Matrix([[2,-1],[-1,1]])
K=K0+z*K1+z*z*K2/2;Gi=K.inv();G0=K0.inv()
assert (Gi.diff(z).subs(z,0)+G0*K1*G0).applyfunc(s.simplify)==s.zeros(2)
assert (Gi.diff(z,2).subs(z,0)-(2*G0*K1*G0*K1*G0-G0*K2*G0)).applyfunc(s.simplify)==s.zeros(2)
# Mixed-dimension soft IR endpoint radial bound for one soft-suppressed remainder.
r,e,L,t=s.symbols('r e L t',positive=True)
rad6=s.integrate(r**5/(r*r+e)**3,(r,0,L))
assert s.limit(e*rad6,e,0)==0
rad5=s.integrate(t**4/(1+t*t)**3,(t,0,s.oo)); assert rad5==3*s.pi/16
print('transverse remainder bounds: codim6 ε log ε; finite circle zero KK codim5 ε^1/2')
# Hard lower-row power at fixed string cutoff after canonical Planck conversion.
# Bulk scalar joins contribute Λ^4 per line at p8; Λ_s^4/Mpl^4=y^−1.
x=s.symbols('x',real=True); q=s.exp(2*s.pi*I*x-2*s.pi*y)
dbar=lambda f:(s.diff(f,x)+I*s.diff(f,y))/2
B=lambda f,n:-I*y*dbar(f)+s.Rational(n,2)*f
assert s.simplify(B(B(q/y,0),1))==0
assert s.simplify(B(B(q/y**2,0),1)-q/(2*y**2))==0
print('protected one/two transverse join integer grading verified in Hessian')
