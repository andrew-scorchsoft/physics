"""Graded zero-level picture-return toy representation of the actual sign algebra."""
import sympy as S
h=S.symbols('h', positive=True)
# Picture basis (tilde -3/2, canonical -1/2); E± odd transitions.
Ep=S.Matrix([[0,0],[1,0]])
Em=Ep.T
J=S.diag(1,-1)
# Matter chirality blocks of dimension 16. G0^2=h, flips matter parity.
# A convenient real Clifford component for p along one tangent direction.
M=S.sqrt(h)*S.Matrix([[0,1],[1,0]])
P=S.diag(1,-1)
assert M*P+P*M==S.zeros(2)
G=S.kronecker_product(J,M)
Eplus=S.kronecker_product(Ep,S.eye(2))
Eminus=S.kronecker_product(Em,S.eye(2))
assert G*Eplus+Eplus*G==S.zeros(4)
assert G*Eminus+Eminus*G==S.zeros(4)
X=-Eplus*G/2
Y=Eminus*G
assert Y*X==h/2*S.kronecker_product(Em*Ep,S.eye(2))
assert X*Y==h/2*S.kronecker_product(Ep*Em,S.eye(2))
# G state norm 2c/3=4, BCC daughter norm 2h_BCC=1, Wm coefficient 1/2.
N=S.symbols('N', positive=True)
Gcoef=N/(2*S.Integer(6)/3)
assert Gcoef==N/4
assert 16*Gcoef/2*h/2==N*h
# Selected kernel after fermionic coordinate sign, independent of full quantum.
y=S.symbols('y',positive=True)
I=y/(y-1)**2; H=(S.sqrt(y)+1/S.sqrt(y))/2
assert S.simplify((1+H)*I*(1+2*h*(H-1))-h-((1+H)*I-h/2))==0
print("PASS both graded picture-return orders, supercurrent norm and selected trace phase algebra")
