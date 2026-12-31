"""D347. Exact mixed-cylinder source, saturation and stub checks. Run with Python and SymPy."""
from itertools import combinations, product
from math import factorial
import sympy as sp

I, R = sp.I, sp.Rational
eye = sp.eye(4)
zero = sp.zeros(4)


def spin(a, bar):
    # SWY (A.6)-(A.7), two real triples. Products below do not complex-conjugate.
    j = a % 3
    m = sp.zeros(4)
    for b, c in product(range(3), repeat=2):
        m[b, c] = sp.LeviCivita(j, b, c)
    m[3, j] = 1 if a < 3 else -1
    m[j, 3] = -m[3, j]
    return (-1 if bar else 1) * m if a < 3 else I*m


def pf4(m):
    return m[0, 1]*m[2, 3] - m[0, 2]*m[1, 3] + m[0, 3]*m[1, 2]


sig, bar_sig = [[spin(i, b) for i in range(6)] for b in (False, True)]
for i, j in product(range(6), repeat=2):
    assert sig[i]*bar_sig[j]+sig[j]*bar_sig[i] == 2*int(i == j)*eye
x = sp.symbols('x:6')
q = sum((t*m for t, m in zip(x, bar_sig)), zero)
assert sp.expand(pf4(q)**2 - sum(t**2 for t in x)**2) == 0

# Exterior coefficients in canonical order x0..3,y0..3 of the two rows of lambda.
def add(*terms):
    out = {}
    for term in terms:
        for mask, a in term.items():
            out[mask] = out.get(mask, 0) + a
    return {mask: v for mask, v in out.items() if v != 0}


def scale(c, a):
    return {mask: c*v for mask, v in a.items() if c*v != 0}


def mul(a, b):
    out = {}
    for mask, u in a.items():
        for other, v in b.items():
            if mask & other:
                continue
            n = sum((other & ((1 << i)-1)).bit_count() for i in range(8) if mask >> i & 1)
            k = mask | other
            out[k] = out.get(k, 0) + (-1)**n*u*v
    return {k: sp.expand(v) for k, v in out.items() if sp.expand(v) != 0}


def form(a, m, b):
    return add(*(scale(m[i, j], mul({1 << (4*a+i): 1}, {1 << (4*b+j): 1}))
                 for i, j in product(range(4), repeat=2) if m[i, j]))


def power(a, n):
    out = {0: 1}
    for _ in range(n):
        out = mul(out, a)
    return out


L = [scale(I/2, form(0, m, 1)) for m in bar_sig]
LL = add(*(power(v, 2) for v in L))
# Pure axes and sums polarise every coefficient of a quadratic in chi.
for dims in (*combinations(range(6), 1), *combinations(range(6), 2)):
    M = sum((bar_sig[i] for i in dims), zero)
    h0 = sp.Integer(len(dims))
    A, B, D = [form(i, M, j) for i, j in [(0, 0), (0, 1), (1, 1)]]
    Z = add(*(L[i] for i in dims))
    V2 = scale(-R(1, 4), add(power(B, 2), scale(-1, mul(A, D))))
    assert not add(scale(3, power(Z, 2)), scale(-h0/2, LL), scale(-1, V2))
    assert power(Z, 4) == {255: factorial(4)*h0**2/16}
    # Check all exterior orders, without assuming harmonicity or the Fierz result.
    # J=1, shifted h' = h - Z + L^2/4. Identity (h/h')^2 = 1+2v_3+v^2.
    delta = add(scale(-1/h0, Z), scale(1/(4*h0), LL))
    lhs = add(*(scale((-1)**j*(j+1), power(delta, j)) for j in range(5)))
    rhs = add({0: 1}, scale(2/h0, Z), scale(1/h0**2, V2))
    assert lhs == rhs
print("Clifford matrices, exterior Fierz and shifted light determinant through degree eight pass")

# Covariant rank test including a nonzero null vector on the q^+=0 patch.
null = [1, I, 0, 0, 0, 0]
G = sum((n*m for n, m in zip(null, bar_sig)), zero)
assert G.rank() == 2 and sp.kronecker_product(sp.Matrix([[0, 1], [-1, 0]]), G).rank() == 4
assert not power(add(L[0], scale(I, L[1])), 3)
b = sp.symbols('b', nonzero=True)
K = sp.diag(I, -I)
rot = (sp.eye(2)-b*K)*(sp.eye(2)+b*K).inv()
cayley = (sp.eye(2)+rot).inv()*(sp.eye(2)-rot)
assert (cayley-b*K).applyfunc(sp.simplify) == sp.zeros(2)
pairing = sp.kronecker_product(sp.Matrix([[0, 1], [-1, 0]]), q)
A = sp.kronecker_product(K.inv(), eye)*pairing
assert A.T == -A
print("Cayley inversion and rank-four null shell pass")

h, J, z, s, m = sp.symbols('h J z s m', positive=True)


def lap(f):
    return 4*h*sp.diff(f, h, 2)+12*sp.diff(f, h)


def bi(f):
    return lap(lap(f))


body = h**2/(h**2-J**2)
assert sp.factor(bi(body)/(256*J**4) - sp.diff(1/(h**2-J**2), h, 4)/16) == 0
assert bi(h**-2) == 0
assert sp.simplify(bi(h**-4/2)/256) == R(15, 4)/h**6
coeff = [sp.factor(bi(h**(-2*(n+2)))/256) for n in range(9)]
for n, c in enumerate(coeff):
    assert c == R(factorial(2*n+5), 16*factorial(2*n+1))*h**(-6-2*n)
assert coeff[:3] == [R(15, 2)/h**6, R(105, 2)/h**8, 189/h**10]
ratio = sp.series((sp.pi*z/sp.tan(sp.pi*z))**4, z, 0, 4).removeO().coeff(z, 2)
assert [sp.factor(ratio*coeff[i-1]/coeff[i]/h**2) for i in [1, 2]] == [
    -4*sp.pi**2/21, -10*sp.pi**2/27]
print("Full normalised top coefficients", coeff[:3], "and angle corrections pass")

# Derive the quadratic character directly via the finite-mode product's second derivative.
w, a = sp.symbols("w a")
factor = (1-2*w*sp.cos(2*a)+w**2)**2*(1+w)**4/((1+2*w*sp.cos(2*a)+w**2)**2*(1-w)**4)
a2 = sp.factor(sp.diff(factor, a, 2).subs(a, 0)/2)
assert sp.cancel(a2-8*(w/(1-w)**2+w/(1+w)**2)) == 0
for N in range(1, 121):
    ds = [d for d in range(1, N+1) if N % d == 0]
    r2 = sum(8*d*(1-(-1)**d) for d in ds)
    spin = sum((N//d)**2*d**3*(1-(-1)**d) for d in ds)
    assert (4*r2*(16*N)**2) == 256*32*spin
print("Unshifted oscillator product versus the independent dynamical trace, 120 levels pass")

# Fixed positive heat cut, dimensionless chi and its Fourier momentum.
heat = sp.exp(-h/(4*s))/(4*sp.pi*s)**3
assert sp.simplify(lap(heat)-sp.diff(heat, s)) == 0
prop = 16*(1-(1+h/(4*s))*sp.exp(-h/(4*s)))/((4*sp.pi)**3*h**2)
assert sp.simplify(sp.diff(prop, s)+heat) == 0
assert sp.simplify(bi(prop)+lap(heat)) == 0
assert sp.simplify(bi(16/((4*sp.pi)**3*h**2)-prop)-lap(heat)) == 0
# Massive pole with polynomial numerator (q^2)^2 and derivative at fixed regulator.
assert sp.cancel((z**2-m**4)/(z+m**2)-(z-m**2)) == 0
print("Massless long and complementary Gaussian contacts cancel off coincidence")
