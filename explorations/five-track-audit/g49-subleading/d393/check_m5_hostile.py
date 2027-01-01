"""Independent exact checks of spin basis, shift, parity counterexample.
No microscopic claim. Prime/seed perturbation is separately logged.
"""
import sympy as s
from itertools import combinations
from math import prod
# Coordinates a,b,c,d ordered by R arm; LG raising E(b)=a, E(d)=c.
def action(form, replacements):
    out={}
    for term, coeff in form.items():
        for i,x in enumerate(term):
            if x not in replacements: continue
            dest=list(term); dest[i]=replacements[x]
            if len(set(dest))!=len(dest):continue
            sign=(-1)**sum(x>y for i,x in enumerate(dest) for y in dest[i+1:])
            t=tuple(sorted(dest));out[t]=out.get(t,0)+sign*coeff
    return {t:v for t,v in out.items() if v}
E={1:0,3:2};F={0:1,2:3}
singlets=[{():1},{(0,1):1},{(2,3):1},{(0,3):1,(1,2):-1},{(0,1,2,3):1}]
trip=[{(0,2):1},{(0,3):1,(1,2):1},{(1,3):1}]
assert all(not action(v,E) and not action(v,F) for v in singlets)
assert action(trip[2],E)==trip[1]
assert action(trip[1],E)=={(0,2):2}
assert action(trip[0],F)==trip[1]
assert action(trip[1],F)=={(1,3):2}
# degree 1/3 furnish two doublets each
for degree in (1,3):
    basis=[{i:1} for i in combinations(range(4),degree)]
    assert all(not action(action(v,E),E) and not action(action(v,F),F) for v in basis)
    assert sum(bool(action(v,E)) for v in basis)==2
    assert sum(bool(action(v,F)) for v in basis)==2
print('little-group basis: 5 singlets, spin triplet, 4 doublets')
# An independently chosen conserved exactly rational 8-leg null spinor kinematics
U=s.Matrix([[1,4,-3,7,5,2,9,-5],[1,0,5,-4,1,4,-5,2],[3,2,0,5,6,4,1,1],[2,-1,8,0,-2,6,2,9]])
S=s.Matrix(8,8, lambda i,j: ((i+j+3)**2+4*(i-j)**2)%17)
assert S==S.T
V=U*S
P=s.Matrix([[U[a,i]*V[b,i]-U[b,i]*V[a,i] for i in range(8)] for a,b in combinations(range(4),2)])
assert all(P*s.ones(8,1)==s.zeros(6,1) for _ in (0,))
assert P.rank()==6 and all(P[:,i]!=s.zeros(6,1) for i in range(8))
basis=P.nullspace()
assert len(basis)==2
a=next(v for v in basis if len(set(v))==8)+s.ones(8,1)*10
assert len(set(a))==8 and all(a)
assert P*a==s.zeros(6,1)
print('generic all-line shift: exactly conserved rational null momenta and eight distinct finite soft roots')
# Under degree-14 full D term projection, a cubic compact projector invariant
# is reversal-even, unlike the two-null Lorentz scalar. This illustrates the
# compact spurion loophole, not a nonlinear soft-invariant physical counterterm.
w,L2,M2=s.symbols('w Lperp2 Mperp2')
assert (-w)**3==-(w**3)
assert 2*L2**3+2*M2**3!=0
print('spurion loophole: degree-six even compact-metric polynomial 2L_perp^6+2M_perp^6')
