"""Nilpotent-ring Schur-complement criterion and body-only countercheck."""
import sympy as s
z=s.symbols('z')
# z^3=0, e.g. z a sum of even independent exterior-algebra monomials.
red=lambda x:s.rem(s.expand(x),z**3,z)
M=lambda a:a.applyfunc(red)
I=s.eye(4)
B=s.Matrix([[0,1,2,1],[-2,0,1,3],[1,0,-1,2],[2,1,1,0]])
C=s.Matrix([[1,0,3,0],[0,1,0,1],[2,1,0,0],[1,-2,0,1]])
T=I+z*B+z*z*C
Ti=I-z*B+z*z*(B*B-C)
assert M(T*Ti)==I
H0=s.diag(0,0,2,3)
Ht=M(Ti.T*H0*Ti)
assert Ht[:2,:2] != s.zeros(2)
D=Ht[2:,2:]; A0=D.subs(z,0); A1=D.diff(z).subs(z,0); A2=D.diff(z,2).subs(z,0)/2
J=A0.inv(); Di=J-z*J*A1*J+z*z*(J*A1*J*A1*J-J*A2*J)
assert M(D*Di)==s.eye(2)
assert M(Ht[:2,:2] - Ht[:2,2:]*Di*Ht[2:,:2])==s.zeros(2)
# Body and even determinant do not see a nilpotent shift in a rank-deficient matrix.
K=s.diag(z,0); assert K.subs(z,0)==s.zeros(2) and K.det()==0 and K!=s.zeros(2)
print('Nilpotent congruence, heavy complement, transported light Schur matrix verified.')
