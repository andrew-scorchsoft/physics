"""Two-sign disk calibration and chart controls. No string vertex simulation."""
import sympy as s

h, z, a, l, q, p1, p2, p3, t = s.symbols("h z a l q p1 p2 p3 t")
I = s.eye(8)
M = s.diag(*range(1, 9)) + s.Matrix(8, 8, lambda i,j: int(i+1 == j))
A = s.Matrix(8, 8, lambda i,j: (2*i + 3*j + 1) % 7)
B = s.Matrix(8, 8, lambda i,j: (3*i - 2*j + 3) % 5)
W = I.row_join(M.T).col_join(I.row_join(-M.T))
assert W.det() == (-2*M.T).det() != 0
V = I.row_join(A).col_join(B.row_join(I+B*A))
assert (W*V).det() == W.det()
E = I.row_join(I).col_join(M.T.inv().row_join(-M.T.inv()))/2
assert E*W*V == V

def slope(poly):
    return s.diff(poly, h).subs(h, 0).expand()

jac = (1+z*h)**5 * (1+3*z*h)
assert slope(jac) == 8*z
rho = (1+q*h)*jac/((1+a*h)**8*(1+l*h)**8)
q8 = slope(rho*(1+a*h)**8)
assert q8 == q+8*z-8*l
assert slope(rho*(1+a*h)**8*(1+l*h)**8/jac) == q

# Leading kernels have transverse degrees -4,-5,-6 and odd degrees 0,2,4.
p = [P-slope((1+z*h)**(-4-j)*(1+l*h)**(2*j))/(2,1,2)[j]
     for j,P in enumerate((p1,p2,p3))]
da, db = p[1]-3*p[2], -p[1]+2*p[2]
ax, bx = da+4*z-4*l, db-z+2*l
assert s.expand(ax-p2+3*p3) == s.expand(bx+p2-2*p3) == 0
assert s.expand(q8+2*da-q-2*ax) == 0
assert s.expand(p[0]+da+2*db-p1-ax-2*bx) == 0
def weight(source):
    return s.expand(3*q8-2*(p[0]-source)+8*(p[1]-source)-20*p[2])
assert s.expand(weight(0)-3*q+2*p1-4*(ax-bx)) == 0
assert weight(t)-weight(0) == -6*t
print("PASS: both sign responses, six-axis Jacobian, neutral and source changes")

# Independent referee's example, Euclidean Spin(10), split 4+6.
from sympy import kronecker_product
from sympy.physics.matrices import msigma
gamma = [kronecker_product(*([msigma(3)]*r+[msigma(m)]+[s.eye(2)]*(4-r)))
         for r in range(5) for m in [1,2]]
def indices(parity):
    return sorted([j for j in range(32) if j.bit_count()%2 == parity],
                  key=lambda j: (j>>3).bit_count()%2)
def chiral(coeff):
    return sum((c*g for c,g in zip(coeff,gamma)),s.zeros(32)).extract(indices(1),indices(0))
K=chiral([1,2,3,4])
P=chiral([0]*4+[1,2,3,2,1,7*s.I])
M=-K[:8,8:].inv()*P[:8,:8]
assert M.det()!=0
for sign in [1,-1]:
    Q=K+sign*P
    assert Q.rank()==8 and (Q*I.col_join(sign*M)).expand()==s.zeros(16,8)
W=I.row_join(M.T).col_join(I.row_join(-M.T))
assert W.rank()==16 and W.det()==(-2*M.T).det()
print("Ten-dimensional two-sign test",M.det(),W.det())
