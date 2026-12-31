"""D349 NS disk. Algebra and quadratures only. See DISK.md for scope."""
from itertools import product

import mpmath as mp
import sympy as S


def zero(expr):
    assert S.cancel(expr) == 0 or S.simplify(expr) == 0, expr


# Explicit Clifford projections. Complex polarisation shifts include
# nonzero e.p and f.k, and also the degenerate longitudinal wave.
I, eye = S.I, S.eye(2)
pauli = (S.Matrix([[0, 1], [1, 0]]), S.Matrix([[0, -I], [I, 0]]),
         S.diag(1, -1))


def sigma(v, sign=1):
    return eye*v[0] + I*sign*sum((m*x for m, x in zip(pauli, v[1:])), S.zeros(2))


def B(k, e, sign=-1):
    return (sigma(k, sign)*sigma(e, -sign) -
            sigma(e, sign)*sigma(k, -sign))/4


k, p = S.Matrix([1, I, 0, 0]), S.Matrix([1, -I, 0, 0])
e0, f0 = S.Matrix([0, 0, 1, I]), S.Matrix([0, 0, 1, -I])
active = False
for e, f in product((e0, f0, e0 + k, f0 + k, k),
                    (f0, e0, f0 - 2*p, e0 - 2*p, p)):
    assert k.dot(e) == p.dot(f) == k.dot(k) == p.dot(p) == 0
    T, U = B(k, e), B(p, f)
    C = S.trace(U*T)/2
    D = k.dot(p)*e.dot(f) - k.dot(f)*p.dot(e)
    assert (U*T + T*U - 2*C*eye).expand() == S.zeros(2)
    zero(S.trace(U*sigma(e, -1)*sigma(k))/2 + 2*C)
    zero(S.trace(U*sigma(e, -1)*sigma(p))/2)
    zero(C + S.trace(B(p, f, 1)*B(k, e, 1))/2 + D/2)
    if C.expand() != 0:
        active = True
        zero(C + D/2)
    if e == k or f == p:
        zero(C)
assert active
print("Clifford traces, polarisation shifts and longitudinal waves agree.")

# Horizontal forms and the independent contractions with an excited twist.
x, y, v, s, d, b, t = S.symbols("x y v s d b t")
u = S.sqrt(x)
H = (1 + x)/(2*u)
dlogK = -s/(u*(1-x))
P = u/(1-x)
Q = u/2
zero(P.diff(x) + dlogK*P - (H-s)/(1-x)**2)
zero(Q.diff(x) + dlogK*Q - (1/(4*u) - s/(2*(1-x))))
zero(P - Q - x*H/(1-x))


def phi(x, y, v):
    return (2*(1+x)*y*v - (x+y*v)*(y+v))/(y-v)**2


D = y*(y-x)*(y-1)
f = 1/(y-v)
zero(2*D*f.diff(y) + D.diff(y)*f - y - phi(x, y, v))
zero(phi(x, y, v) - phi(x, v, y))
zero(phi(x, 1, x))
zero(phi(x, 1, 0) + x)
zero(phi(x, x, 0) + 1)
# Singularities are bounded using the two channel-specific expansions.
F3 = phi(1-d, y, 1-d*b)
zero(F3.subs(d, 0) + 1)
zero(F3.diff(d).subs(d, 0) - S.Rational(1, 2) -
     (b - S.Rational(1, 2))*(y+1)/(y-1))
Fm = phi(d, y, d*b)
zero(Fm.subs(d, 0))
zero(Fm.diff(d).subs(d, 0) + (b*y-2*b+1)/y)
print("Horizontal forms, vertical normalisation and general PCO primitive agree.")

A = (1-t)/(1+t)
U = (A*v-1)/(v-A)
zero((U-1)*(v-1) + t*(U+1)*(v+1))
zero(1-A/U + (1-A*A)/(A*v-1))
zero((1-A**2)/A**2 - 4*t/(1-t)**2)
zero(((1-A*U).diff(t)).subs(t, 0)/4 - v/(v-1))
beta = (1 + I*S.sqrt(3))/2
zero(beta/(beta-1) + S.conjugate(beta)/(S.conjugate(beta)-1) - 1)
zero(1/(1-beta) - beta)
# Checking the finite part missed by a bare rather than displaced subtraction.
L, h, M = S.symbols("L h M")
zero(S.limit((S.exp(-2*L*h)-1)/h, h, 0) + 2*L)
zero(h - (1-L*h)*M - L*M**2 - (1+L*M)*(h-M))
print("Plumbing, cyclic reflection, local weights and inverse-propagator shift agree.")

mp.mp.dps = 42


def close(a, b, tol="1e-28"):
    assert abs(a-b) < mp.mpf(tol)*(1+abs(b)), (a, b)


def J(s):
    return 2*(mp.digamma(mp.mpf("0.5"))-mp.digamma((1+s)/2))


def kernel(u, s):
    return mp.power((1-u)/(1+u), s)


def positions(t, left, right, d3):
    A = (1-t)/(1+t)
    U = (A*right-1)/(right-A)
    if d3:
        return A*A, A*left, A*U
    return 1-A*A, 1-A/left, 1-A/U


def cyclic(t, s, d3):
    """Average (6) over *independent* cubic choices, with aE=1."""
    roots = [(1+i*mp.sqrt(3))/2 for i in (mp.j, -mp.j)]
    values = []
    for l, r in product(roots, repeat=2):
        x, y, v = positions(t, l, r, d3)
        u = mp.sqrt(x)
        values.append(kernel(u, s)*(u + (1+x)/(2*u)*phi(x, y, v))/(1-x))
    return sum(values)/4, values[0]


# The projected pair is checked for generic complex invariant, nonzero
# mixed cut and an independent D3 cut. These integrands are (1),(2)
# before integration by parts. Use dx=2u du to expose the ND endpoint.
def pieces(alpha, qm, qd, s):
    t1, t2 = qm/(4*alpha**2), qd/(4*alpha**2)
    um, ub = 2*mp.sqrt(t1)/(1+t1), (1-t2)/(1+t2)
    lam = 1/alpha**2
    assert um < ub
    R = mp.mpf("-0.73")  # Independent test coefficients R and aE=1.
    K = lambda u: kernel(u, s)
    orbital = lambda u: (1+u*u - 2*u*s)/(1-u*u)**2
    mixed = mp.quad(lambda u: K(u)*orbital(u) + 2*R*(K(u)-1)/u, [0, um])
    mixed += R*mp.log(um*um/lam)
    compact = mp.quad(lambda u: K(u)*(orbital(u) + 2*R/u), [um, ub])
    vertical = -K(ub)*ub*(1+ub**2)/(2*(1-ub**2))
    d3 = mp.quad(lambda u: K(u)*(mp.mpf("0.5")-s*u/(1-u*u)+2*R/u),
                 [ub, 1])
    expected = R*(2*mp.log(alpha)+J(s))
    close(mixed + compact + vertical + d3, expected)
    assert abs(vertical) > mp.mpf("1e-6")
    cm, _ = cyclic(t1, s, False)
    cd, _ = cyclic(t2, s, True)
    wall1 = K(um)*um/(1-um**2) - cm
    wall2 = cd - K(ub)*ub/(1-ub**2)
    # Independent current term in q coordinates, avoiding subtraction of
    # nearly equal x^-1 integrands.  dx/x=(1-t)/(1+t) dq/q up to q_m.
    def mixed_current(z):
        t = t1*z*z
        u = 2*mp.sqrt(t)/(1+t)
        return 2*((1-t)/(1+t)*K(u)-1)/z
    cmix = cm + R*(mp.log(qm) + mp.quad(mixed_current, [0, 1]))
    # dx/x=-4dt/(1-t^2) at D3.  K=t^s exactly.
    cd3 = -cd + 4*R*mp.quad(lambda t: t**s/(1-t*t), [0, t2])
    close(cmix + wall1 + compact + wall2 + cd3, expected)
    return expected


for s0 in (mp.mpf("0.95"), mp.mpf("2.375")+mp.j/4):
    for a0, qm0, qd0 in (("2.5", "1", "1"), ("4", "0.37", "0.68")):
        total = pieces(*map(mp.mpf, (a0, qm0, qd0)), s0)
        print("one order, s =", s0, "alpha =", a0, "sum =", mp.nstr(total, 13))

# Check the convergent finite-s continuation by a different expansion,
# including the real small-s slope; use the integral before the digamma.
close(mp.quad(lambda r: 4*mp.log(r)/(1-r*r), [0, 1]), -mp.pi**2/2)
close(mp.diff(J, mp.mpf(0)), -mp.pi**2/2)
eps = mp.mpf("1e-10")
ca, one = cyclic(eps, 0, True)
cb, _ = cyclic(eps/2, 0, True)
ma, _ = cyclic(eps, 0, False)
mb, _ = cyclic(eps/2, 0, False)
close(ca/cb, 2, "1e-8")
close(ma/mb, mp.sqrt(2), "1e-8")
assert abs(one) > mp.mpf("0.1")
print("Endpoint controls pass. Unaveraged D3 finite primitive =", mp.nstr(one, 12))
