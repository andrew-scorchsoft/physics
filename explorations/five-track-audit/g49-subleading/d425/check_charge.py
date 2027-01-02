"""Complex physical cuts, absolute disk units, trace and separated sources."""
from itertools import product
from math import factorial
import sympy as sp

I, pi = sp.I, sp.pi
k1 = sp.Matrix([1, I, 0, 0])
k2 = k1.conjugate()
e = sp.Matrix([0, 0, 1, -I])
n = sp.Matrix([1, I, 0, 0, 0, 0])
n2 = sp.Matrix([I, 0, I*sp.sqrt(3), 0, 0, 0])
A = (k2/2).col_join(-n.conjugate()/2)
E = e.col_join(sp.zeros(6, 1))
B = A*E.T-E*A.T
assert k1.col_join(n).T*B == sp.zeros(1, 10)
assert k1.T*B[:4, :4] == e.T
assert (k1+k2).dot(k1+k2) == -n2.dot(n2) == 4
assert sp.expand((n+n2).dot(n+n2)) == -4+2*I
K = e.dot(e.conjugate())*k1.dot(k2)-e.dot(k2)*e.conjugate().dot(k1)
assert K == 4

g, ap, k, z, v, J = sp.symbols("g ap k z v J", positive=True)
C = pi**3/g
N = 16*g**2*z/(pi**4*ap**2*k**2)
mixed = (N*2*pi*I*k*(-2*pi*g*ap**2)*ap**2*768**2*16*k*C*v
         / ((factorial(4)*2**8)**2*(-I*g*K)))
assert sp.cancel(mixed/(4*g*ap**2)-pi*z*v) == 0
characteristic = sp.exp(-2*k*C*J**2)
for degree, target in [(2, 8*k*C), (4, 3*(8*k*C)**2)]:
    assert sp.simplify(characteristic.diff(J, degree).subs(J, 0)
                       /(-I/sp.sqrt(2))**degree - target) == 0
assert 2-4-sp.S.Half == -sp.Rational(5, 2)
assert sp.integrate(12/k**9, (k, 1, sp.oo)) == sp.Rational(3, 2)
for j in range(1, 11):
    assert I**(j*j)*(-I)**(j*j-1) == I
    assert j**2 * j**(-sp.S(4)) / sp.sqrt(j) * sp.sqrt(j) * j**2 == 1

# Lift matrix on the two independent spin rows. The remaining block gives
# a fourth power. Disconnected factors use independent common lifts.
rho, phase, c = sp.symbols("rho phase c")
rot = sp.Matrix([[1, 1], [1, -1]])/sp.sqrt(2)
M = rot*sp.diag(rho, 1)*rot.T
total = 0
for a, b, scalar in product(range(2), repeat=3):
    if a == b:  # one photon on each block has zero Gaussian average
        pf = c*(M[1-a, 1-a]**4-rho**4)*16
        total += pf*(phase if scalar != a else 1)/8
assert sp.expand(total-c*((1+rho)**4-(2*rho)**4)*(1+phase)/4) == 0
assert total.subs(rho, 1) == 0
assert total.subs({rho: 0, c: 1, phase: 1}) == sp.S.Half
assert total.subs({rho: 0, c: 1, phase: 0}) == sp.Rational(1, 4)
print("Physical cut K=4, absolute mixed normalisation, centres and projected shell passed")
