#!/usr/bin/env python3
"""Exact compact cutoff face and field-redefinition identities, D362."""
import sympy as s
a,b,e,W,K,J,F,C,eta,x,h=s.symbols('a b e W K J F C eta x h',positive=True)
U=s.Matrix([[a,-2*e],[-2*e,b]])
assert s.factor(U.det())==a*b-4*e**2
# One-winding integrand becomes b^-3 A^-3 exp[-W²/(4A)], A=a−4e²/b.
A=s.symbols('A',positive=True)
assert s.simplify(U.det().subs(a,A+4*e**2/b)-A*b)==0
assert s.simplify(U.inv()[0,0].subs(a,A+4*e**2/b)-1/A)==0
# zero-winding subloop heat pole per one winding assignment
I_O=s.integrate(b**-3,(b,3*e,s.oo)); I_J=s.integrate(b**-3,(b,e,s.oo))
assert I_O==1/(18*e**2) and I_J==1/(2*e**2)
assert s.simplify(2*(I_O-I_J))==-8/(9*e**2)
# Winding finite tail. ∫A^-3 exp[-W²/(4A)] dA = 16/W^4.
assert s.integrate(A**-3*s.exp(-W**2/(4*A)),(A,0,s.oo))==16/W**4
# Local finite shift of 4pt EOM ∝ K h on a sewn off-shell internal line induces
# the compensating 6pt contact. This identity is exact for a scalar source toy.
act=K*h*h/2+J*h*x**3+C*x**6
act2=s.expand(act.subs(h,h+eta*F*x**3))
J2=J+eta*K*F; C2=C+eta*J*F+eta**2*K*F**2/2
assert s.expand(act2-(K*h*h/2+J2*h*x**3+C2*x**6))==0
assert s.simplify(act2.subs(h,-J2*x**3/K)-act.subs(h,-J*x**3/K))==0
assert s.simplify((C2-J2**2/(2*K))-(C-J**2/(2*K)))==0
print('exact single-winding forest coefficient and EOM-contact cancellation pass')
