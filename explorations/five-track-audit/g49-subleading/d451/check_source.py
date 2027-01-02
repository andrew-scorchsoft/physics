"""Exact SWY chiral matrix and scalar stub identities. Not a string amplitude."""
import sympy as s

I = s.I
eye, zero = s.eye(4), s.zeros(4)


def eta(a, bar=False):
    mat = s.zeros(4)
    for j in range(3):
        for k in range(3):
            mat[j, k] = s.LeviCivita(a, j, k)
        mat[3, j] = (-1 if bar else 1) * int(a == j)
        mat[j, 3] = -mat[3, j]
    return mat


sig = [eta(a) for a in range(3)] + [I*eta(a, True) for a in range(3)]
bsig = [-eta(a) for a in range(3)] + [I*eta(a, True) for a in range(3)]
assert all(sig[i]*bsig[j]+sig[j]*bsig[i] == 2*eye*int(i == j)
           for i in range(6) for j in range(6))
r = s.symbols("r1:7", real=True)
h = sum(x*x for x in r)
M = -2*I*sum((x*m for x, m in zip(r, sig)), zero)
inv = I*sum((x*m for x, m in zip(r, bsig)), zero)/(2*h)
assert (M*inv-eye).applyfunc(s.simplify) == zero
assert s.expand(M.det()-16*h**2) == 0
A = [inv*M.diff(x) for x in r]
for i in range(6):
    assert s.simplify(s.trace(A[i])-4*r[i]/h) == 0
    for j in range(6):
        trace = s.trace(A[i]*A[j])
        ns_hess = -4*int(i == j)/h+8*r[i]*r[j]/h**2
        assert s.simplify(trace-ns_hess) == 0
        assert (A[j].diff(r[i])-A[i].diff(r[j])+A[i]*A[j]-A[j]*A[i]
                ).applyfunc(s.simplify) == zero
anchor = dict(zip(r, [0, 0, 0, 0, 0, 2]))
assert inv.diff(r[0]).subs(anchor) == -I*eta(0)/8
assert (inv*M.diff(r[0])*inv).subs(anchor) == I*eta(0)/8

# Finite-stub scalar factors; insert actual R numerator r*Sigma/2 separately.
T, z = s.symbols("T z", positive=True)
f = (1-s.exp(-T*z))/z
long = s.exp(-T*z)/z
u = s.Function("T")(r[0])*(s.Symbol("N", nonnegative=True)+h)
E = s.exp(-u)
for x in r[:2]:
    assert s.simplify(E.diff(x)+E*u.diff(x)) == 0
    for y in r[:2]:
        assert s.simplify(E.diff(x,y)-E*(u.diff(x)*u.diff(y)-u.diff(x,y))) == 0
assert s.simplify(f+long-1/z) == 0
assert s.limit(f,z,0) == T
assert s.limit(f.diff(z),z,0) == -T**2/2
# NS ground contact = 2 delta f'(0), R ground derivative = Sigma_i f(0)/2.
assert s.limit(2*f.diff(z),z,0) == -T*T
print("SWY Clifford, determinant, angular inverse source, flat connection and finite-stub tests passed")
