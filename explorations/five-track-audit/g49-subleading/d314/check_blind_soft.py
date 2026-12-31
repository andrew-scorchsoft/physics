"""D314 blindness checks: regular closed tube and Schur determinant identity.
Not a computation of the full string amplitude.
"""
import mpmath as m
import sympy as S
m.mp.dps = 55
s0=m.mpf('0.7')
for h in [m.mpf(0),m.mpf('0.1'),m.mpf(5),m.mpc(1,3),m.mpf(-4)]:
    q=m.quad(lambda t:t**-3*m.exp(-h/(4*t)),[s0,1,m.inf])
    series=m.nsum(lambda n:(-h/4)**n/(m.factorial(n)*(n+2)*s0**(n+2)),[0,m.inf])
    assert abs(q-series)<m.mpf('1e-48')
# Small x=q² remainder after removing constant and linear terms.
# H''(x)=E1(s0*x), so H(x) = H(0) + x H'(0) - x² log(x)/2 + O(x²).
for x in [m.mpf('0.1'),m.mpf('1e-4'),m.mpf('1e-8')]:
    H=lambda t:m.expint(3,t*s0)/s0**2
    assert abs(m.diff(H,x,2)-m.e1(x*s0))<m.mpf('1e-48')
    asym= -(m.log(s0)+m.euler)/2 + m.mpf(3)/4
    coeff=(H(x)-H(0)+x/s0)/x**2 + m.log(x)/2
    assert abs(coeff-asym)<x*s0
# A fixed non-diagonal split. The heavy block and arbitrary source-dependent
# heavy/light overlap are not separately zero, but the Schur determinant is exact.
h,j,u=S.symbols('h j u', positive=True)
A=S.Matrix([[h-j+u*j**2,j*h],[j*h,h+j]])
B=S.Matrix([[j],[h*j]])
D=S.Matrix([[2+h+j]])
K=A.row_join(B).col_join(B.T.row_join(D))
Schur=A-B*D.inv()*B.T
assert S.cancel(K.det()-D.det()*Schur.det())==0
# Active triplet is spanned by rank-one complex helicity forms.
vecs=[S.Matrix([a*a,a*b,b*b]) for a,b in [(1,0),(0,1),(1,1)]]
assert S.Matrix.hstack(*vecs).det() != 0
# Changing what is called pole vs local contact can move a finite term.
a,b,q=S.symbols('a b q')
P=h+q*q
assert S.cancel((a+b*P)/P-a/P-b)==0
print('Schur determinant, active helicity span, finite subtraction identity, five entire-kernel checks and three threshold checks passed.')
