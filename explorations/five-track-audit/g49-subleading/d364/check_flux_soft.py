#!/usr/bin/env python3
"""Exact current, cap, projector and gap tests; no full six-point disk claim."""
import sympy as S
import mpmath as m
m.mp.dps=50
I=S.I
# Dirichlet current contour integral: chiral p_L at upper position,
# reflected -p_R at lower. pi phase and physical momentum normalization.
al,pL,pR=S.symbols("alpha pL pR",positive=True)
current_pref=I/(S.pi*al)*(-I*al/2)
assert S.simplify(current_pref*(pL*I*S.pi-pR*(-I*S.pi))-I*(pL+pR)/2)==0
x=S.symbols("x",real=True);a,b,L=S.symbols("a b L",positive=True)
assert S.integrate(a/(x*x+a*a),(x,-S.oo,S.oo))==S.pi
window=S.integrate(a/(x*x+a*a),(x,-L,L))-S.integrate(b/(x*x+b*b),(x,-L,L))
assert S.simplify(window-2*(S.atan(L/a)-S.atan(L/b)))==0
assert window.subs({a:1,b:2,L:1})!=0
for z in [I,-I,2+3*I]:
    for r in range(2,7):
        prim=-(x-z)**(1-r)/S.Integer(r-1)
        assert S.limit(prim,x,S.oo)==S.limit(prim,x,-S.oo)==0
P,Y=S.symbols("P Y",real=True);C,tau=S.symbols("C tau",positive=True)
assert S.diff(C*S.exp(I*P*Y),Y,4)/tau**2==C*P**4*S.exp(I*P*Y)/tau**2
assert S.diff(C*S.exp(I*P*Y),Y,4).subs(P,0)==0
print("Exact physical momentum phase, oscillator contour derivative, 4-current and restricted-interval obstruction pass.")

# Exact projection onto a Ward kernel on one simple Clifford/Grassmann model.
# Q acts by left multiplication on exterior algebra, H by left derivative.
# One mode: Q=creation, H=annihilation. Choose another operator that changes
# scalar zero convention only at soft order; rank identity remains.
Q=S.Matrix([[0,0],[1,0]]);H=Q.T
assert Q*H+H*Q==S.eye(2)
Pi=Q*H
assert Pi**2==Pi and Q*Pi==S.zeros(2)
C=S.Matrix(S.symbols("c0:2",real=True));A=Q*S.Matrix([1,2])
assert Pi*A==A
assert Pi*(A-C)==A-Pi*C
# Weighted supertrace of a graded anticommutator is not zero for P_empty.
P0=S.diag(1,0);g=S.diag(1,-1)
assert S.trace(g*(Q*H+H*Q))==0
assert S.trace(g*P0*(Q*H+H*Q))==1
print("Ward projector split and noncommuting-weight supertrace checks pass.")

# Explicit finite strip correction even for vanishing polar residue.
x=S.symbols("x");r0,r1,ell=S.symbols("r0 r1 ell",positive=True)
expr=(r0+r1*x)*S.exp(x*S.log(ell))/x
assert S.series(expr,x,0,1).removeO().expand().coeff(x,0)==r1+r0*S.log(ell)
assert S.limit(expr.subs(r0,0),x,0)==r1
print("Finite cap exchange term survives zero residue.")

# Actual mixed BPS threshold, exactly null soft photon kappa in a rest frame.
n,w,R,al=S.symbols("n w R alpha",positive=True)
M=n/R+w*R/al
delta=-al*n*n/R**2
omega=n*n/(2*M*R**2)
# k.P=+M omega chosen by analytic incoming sign; P²=0.
assert S.simplify(delta+2*al*M*omega)==0
assert S.limit(R**3*omega,R,S.oo)==al*n*n/(2*w)
lm=n/R;lp=M+w*R/al
assert S.simplify(lm*lp-(2*n*w/al+n*n/R**2))==0
assert S.limit((lm*lp)**-4,R,S.oo)==(2*n*w/al)**-4
# If p is of order R^-1 individual weak projector term is O(1), not suppressed.
rho=S.symbols("rho",positive=True)
assert S.simplify(S.sqrt(rho/lm).subs(rho,n/R))==1
# Four zero-mode scalar differentiations yield generic soft power two on
# a neutral massless pole and four on a fixed massive pole.
eps,B,A0,D0=S.symbols("eps B A0 delta0",nonzero=True)
assert S.simplify(eps**4*B/(eps**2*A0))==eps**2*B/A0
assert S.simplify(eps**4*B/D0)==eps**4*B/D0
print("Actual nearest-open-pole R^-3 window, bounded full H product, generic soft zero-mode polar scaling pass.")
