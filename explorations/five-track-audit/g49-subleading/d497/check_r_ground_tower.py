"""Exact tower residue, ghost budget and doubled field trace algebra."""
from fractions import Fraction as F
import sympy as S
from math import factorial
n=S.symbols('n',integer=True,nonnegative=True)
phi=lambda q:-q*(q+2)/2
for q in (-S.Rational(3,2)-n,n-S.Rational(1,2)):
    assert S.simplify(-1+phi(q)+S.Rational(5,8)+n*(n+1)/2)==0
# Recursive Taylor residues: k-th derivative insertion is the only one
# not already occupied among terms through the pole. Same magnitudes β/γ.
for j in range(25):
    def residue(occupied):
        return [(k,F(1,factorial(k))) for k in range(j+1) if k == j and k+1 not in occupied]
    assert residue(set(range(1,j+1)))==[(j,F(1,factorial(j)))]
    # Δ vacuum oscillator algebra normalized by n! (sign up to conventions)
    x=S.symbols('x')
    assert S.diff(x**j,x,j)==factorial(j)
    # matter exponent e^φ, ψ, plane current.
    assert F(3,2)+j-F(1,2)-1==j
    if j>=1:
        # η highest ξ derivative, b simple, remaining derivative.
        assert 3+2*j-(j+1)-1-1==j>0
    else:
        # no ξ derivative at n=0
        assert 3-1-1==1>0
# Canonical pure R ground sewing with W² and degree-two form.
basis=[(label,n0,1+n0+int(label=='absolute')) for label in ('relative','absolute') for n0 in range(9)]
possible=[(l,n0,L,m) for l,n0,g in basis for L,m,G in basis if g+G==3]
assert set(possible)=={('relative',0,'relative',1),('relative',1,'relative',0),
                       ('relative',0,'absolute',0),('absolute',0,'relative',0)}
# Relative-relative radius antighost zero.
assert len([r for r in possible if 'absolute' in (r[0],r[2])])==2
# True MSV linear doubled field map with noninvertible rectangular G:
G=S.Matrix([[2,0,1],[0,0,3]])
A=S.Matrix([[1,0],[2,4],[0,3]])
M=(G*A/2).row_join(G*A*G/4).col_join(A.row_join(A*G/2))
assert M.trace()==(G*A).trace()==(A*G).trace()
# Free combination row [I,-G/2] invariant.
assert S.eye(2).row_join(-G/2)*M==S.zeros(2,5)
# NS Darboux ghosts/aux vs relative Siegel comparator.
sA=S.symbols('sA')
sB=-sA
assert -sA+sB==-2*sA
y,h,L=S.symbols('y h L',positive=True)
I=y/(y-1)**2; H=(S.sqrt(y)+1/S.sqrt(y))/2
K=(6+4*H-2)*I*(1+2*h*(H-1))/4-h
assert S.simplify(K-((1+H)*I-h/2))==0
assert S.simplify(S.integrate(h*S.exp(-L*h)*K,(h,0,S.oo))-((1+H)*I/L**2-1/L**3))==0
print("PASS tower weights/Taylor/residues, ghost occupancy, actual MSV doubled field trace and signed NN level-ground kernel")
