"""Algebra of a common short-strip completion, not a worldsheet calculation."""
import sympy as s
h,c=s.symbols('h c',commutative=True)
T,X,Y,H,I=s.symbols('T X Y H I',commutative=False)
Hinv=H**-1
V=X*Hinv*Y
# Keep first power in formal higher-degree correction c.
def lin(a):
    return s.expand(a).coeff(c,0)+c*s.expand(a).coeff(c,1)
A=h-T+c*h*T-c*T*T-c*h*V
B=(1-c*h)*X+c*T*X
C=(1-c*h)*Y+c*Y*T
Dinv=Hinv+c*Hinv*Y*X*Hinv
schur=lin(A-lin(B*Dinv*C))
expected=h-(T+V)+c*h*(T+V)-c*(T+V)**2
assert s.expand(schur-expected)==0
# Scalar and triplet Pauli decomposition after treating V as even.
from sympy.physics.matrices import msigma
j=s.symbols('j:3'); v=s.symbols('v:3')
TV=sum((z*msigma(k+1) for k,z in enumerate(j)),s.zeros(2))
VV=sum((z*msigma(k+1) for k,z in enumerate(v)),s.zeros(2))
expected_scalar=h-c*sum((x+y)**2 for x,y in zip(j,v))
M=h*s.eye(2)-(TV+VV)+c*h*(TV+VV)-c*(TV+VV)**2
assert s.simplify(s.trace(M)/2-expected_scalar)==0
bs=es=fs=ds=-c; cs=-2*c
assert s.simplify(-2*(bs-es)+8*(cs-es-fs)-20*(ds-fs))==0
# Check congruence directly on an arbitrary nonsingular ordinary block matrix.
# The algebra has no commutation assumptions on V and K, only R K = K R = h I.
K=s.Matrix([[2,3],[5,7]]); W=s.Matrix([[11,13],[17,19]]); R=h*K.inv()
A0=s.eye(2)-c*W*R/2; B0=s.eye(2)-c*R*W/2
assert (A0*(K+W)*B0-(K+W-c*h*W-c*W*R*W)).applyfunc(lin)==s.zeros(2)
print('Noncommutative Schur expansion, scalar residues, and regular congruence pass')
