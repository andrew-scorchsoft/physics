"""Convert SWY to Sen, retaining the single-colour determinant."""
import sympy as s

one = s.eye(2)
p = [s.Matrix([[0, 1], [1, 0]]), s.Matrix([[0, -s.I], [s.I, 0]]), s.diag(1, -1)]
e = s.I*p[1]
blocks = [s.kronecker_product(a,b)
          for a,b in [(e,one), (p[2],e), (p[0],e), (s.I*e,p[0]), (s.I*one,e), (s.I*e,p[2])]]
x = s.symbols('x1:7', real=True)
eta = s.symbols('e1:4', real=True)
xx = sum(i*i for i in x)
q = sum(i*i for i in eta)
psi = 2*sum((i*a for i, a in zip(x, blocks)), s.zeros(4))
bos = xx*one-s.I*sum((i*a for i,a in zip(eta,p)), s.zeros(2))
assert s.expand(psi.det(method="berkowitz")-16*xx**2) == 0
assert s.expand(bos.det()-xx**2-q) == 0
assert s.cancel(4*psi.det()/bos.det().subs({i:0 for i in eta})) == 64
assert 2**6*2**(-s.Rational(16,4)) == 4
assert s.sqrt(2)**4/32 == s.Rational(1,8)
assert s.sqrt(2)*2**(-s.Rational(2,4)) == 1

# Powers of 2, pi and k. Leave V_k untouched throughout.
k = s.Symbol("k", positive=True)
n = k**2-1
left = s.Matrix([3*k*k+6*k-3, 9*k*k/2+2*k-1, s.Rational(1,2)])
left -= s.Matrix([6, s.Rational(3,2), s.Rational(3,2)])
right = s.Matrix([6*k-6, 2*k+2, 0])+s.Matrix([3*n, 9*n/2, 0])
assert s.simplify(left-right) == s.Matrix([0,0,-1])
for j in range(1, 301):
    div = s.divisors(j)
    sig = lambda a: sum(s.Integer(d)**a for d in div)
    assert sig(-1)*sig(2)/sig(1)/j == sig(-2)
print("Clifford determinant, absolute Jacobians, centre powers and divisor conversion passed.")
