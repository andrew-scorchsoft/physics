"""Chiral local OPE rational fixture, not completed vertical disk/annulus."""
import sympy as s
x1,x2,x3,w,wp,z,ell=s.symbols('x1 x2 x3 w wp z ell')
hardghost=(w-x1)*(w-x2)*(w-x3)
dd=ell*(1/(w-x1)-1/(w-x2))/(w-x3)
A=s.factor(hardghost*dd)
assert s.simplify(A-ell*(x1-x2))==0
G=lambda u:A*(sum(1/(z-x) for x in (x1,x2,x3))-1/(z-u))
assert s.simplify(s.residue(G(w),z,w)+A)==0
assert s.simplify(s.residue(G(wp)-G(w),z,w)-A)==0
assert s.simplify(G(wp)-G(w)-A*(1/(z-w)-1/(z-wp)))==0
# derivative of the phi-charge OPE's factor 1/(z-w) supplies +2Y double pole
Y=s.Function('Y')(w)
assert s.simplify(-s.diff(-2*Y/(z-w),w) -
    (2*s.diff(Y,w)/(z-w)+2*Y/(z-w)**2))==0
print('D383 local mixed disk PCO contact scout: PASS (full vertical sum not evaluated)')
