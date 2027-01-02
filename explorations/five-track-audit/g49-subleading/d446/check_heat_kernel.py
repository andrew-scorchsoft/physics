"""D446 heat-kernel scaling and local Gaussian moment benchmark."""
from fractions import Fraction as F
import sympy as S
for p in range(9):
    assert -F(3,2)-F(p,2)+F(6+2*p,4)==0
    assert F(12)+F(3*p,2)-F(15,4)-F(3*(11+2*p),4)==0
assert -F(9,2)-F(3,2)+6==0
for k in range(1,10):
    m=9*k*k+4*k-4
    odd=16*k*k+8*k-8
    assert -F(m,2)-F(m,4)+F(3*k*k,4)+F(3*odd,8)==0
r=S.symbols('r',positive=True)
I=S.integrate(r**5*S.exp(-r**4/8),(r,0,S.oo))
assert S.simplify(I*2*S.pi**2/(2*S.pi)**S.Rational(5,2))==1
assert S.simplify(S.integrate(r**13*S.exp(-r**4/8),(r,0,S.oo))/I/16/15)==1
# Clifford top product trace with norm c_i^2=1/2, P_F=256 prod c_i.
assert (-1)**(16*15//2)*F(1,2)**16*256*256==1
# Eight alternating lambda-psi factors, move psi factors after lambda.
assert (-1)**(8*7//2)*(1j)**8==1
print('exact scaling, radial Gaussian normalizer, fourth moment and Clifford top sign passed')
