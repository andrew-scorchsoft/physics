"""Checks for MICRO-HOLOMORPHY.md.  Run: python -B check_micro_holomorphy.py  (numpy only, a few seconds).
Tags: [alg] exact algebra at random complex points; [count] enumeration of a stated list; [num] numerics.
The count tests the list written in the note. It does not test that string vertices are finite."""
import itertools
from fractions import Fraction as Fr
import numpy as np

rng = np.random.default_rng(7)
c = lambda *s: rng.normal(size=s) + 1j * rng.normal(size=s)
an = lambda a, b: a[0] * b[1] - a[1] * b[0]

# ---------- Grassmann algebra on theta_{alpha A}: bit 2A+alpha ----------
def mul(a, b):
    r = {}
    for m, x in a.items():
        for n, y in b.items():
            if m & n: continue
            s, t = 0, m >> 1
            while t: s += bin(t & n).count('1'); t >>= 1
            r[m | n] = r.get(m | n, 0) + (-1) ** s * x * y
    return r
def add(a, b, k=1):
    r = dict(a)
    for m, x in b.items(): r[m] = r.get(m, 0) + k * x
    return r
def prod(*L):
    r = {0: 1}
    for x in L: r = mul(r, x)
    return r
top = lambda d: d.get(255, 0)
lev = np.zeros((4,) * 4)
for p in itertools.permutations(range(4)): lev[p] = round(np.linalg.det(np.eye(4)[list(p)]))
t1 = lambda l, A: {1 << (2 * A): l[0], 1 << (2 * A + 1): l[1]}
def t2(l, V):                       # V_AB (l th^A)(l th^B)/2, V antisymmetric
    r = {}
    for A in range(4):
        for B in range(4):
            if A != B: r = add(r, mul(t1(l, A), t1(l, B)), V[A, B] / 2)
    return r
def t3(l, A):                       # eps_ABCD (l th)^B (l th)^C (l th)^D / 6
    r = {}
    for B, C, D in itertools.permutations([x for x in range(4) if x != A]):
        r = add(r, prod(t1(l, B), t1(l, C), t1(l, D)), lev[A, B, C, D] / 6)
    return r
t4 = lambda l: prod(*[t1(l, A) for A in range(4)])
def asy(): V = c(4, 4); return V - V.T
pf = lambda V: V[0, 1] * V[2, 3] - V[0, 2] * V[1, 3] + V[0, 3] * V[1, 2]

# 1. [alg] the tau F+^4 component of the V+ supervertex: int d^8th prod (k.X_i) = const (k^2)^2 S
q = []
for _ in range(4):
    l, V = c(4, 2), asy(); s = lambda i, j: an(l[i], l[j])
    S = (s(0, 1) * s(2, 3)) ** 2 + (s(0, 2) * s(1, 3)) ** 2 + (s(0, 3) * s(1, 2)) ** 2
    q.append(top(prod(*[t2(l[i], V) for i in range(4)])) / (pf(V) ** 2 * S))
assert np.allclose(q, q[0]) and abs(q[0]) > 1e-6
print('[alg] tau F+^4 = const * (k_perp^2)^2 * S, const', np.round(q[0], 6))

# 2. [alg] constant NULL flux eta eta: S = 2<1e>^2<2e>^2 survives; the photon pair (4,4,0) carries <ee>^2 = 0
l1, l2, e = c(3, 2)
assert abs(an(e, e)) < 1e-14 and abs(an(l1, e) * an(l2, e)) > 1e-3
assert np.isclose(top(mul(t4(l1), t4(l2))), an(l1, l2) ** 4)
# the two sectors that can carry S: (3,3,2) and (4,2,2)
r33, r42 = [], []
for _ in range(4):
    a, b, e = c(3, 2); V = asy()
    P = {}; Q = {}
    for A in range(4): P = add(P, mul(t3(a, A), t1(e, A))); Q = add(Q, mul(t3(b, A), t1(e, A)))
    r33.append(top(mul(P, Q)) / (an(a, b) * an(a, e) * an(b, e)) ** 1 / an(a, b))
    r42.append(top(prod(t4(a), t2(b, V), t2(e, V))) / (an(a, b) ** 2 * an(a, e) ** 2 * pf(V)))
assert np.allclose(r33, r33[0]) and abs(r33[0]) > 1e-6
assert np.allclose(r42, r42[0]) and abs(r42[0]) > 1e-6
print('[alg] theta integrals nonzero: (3,3,2)', np.round(r33[0], 4), ' (4,2,2)', np.round(r42[0], 4))

# 3. [count] powers of y=1/g_B.  Scaling of the light fields from SWY (2.26)
w, chi, lam, mu = Fr(1, 4), Fr(-1, 4), Fr(-3, 8), Fr(1, 8)
assert -1 + 4 * w == 0 and 2 * chi + 2 * w == 0 and chi + 2 * mu == 0 and mu + w + lam == 0
assert 4 * w + 6 * chi + 8 * (-lam) + 8 * (-mu) - Fr(7, 2) == -2  # light integral ~ y^-2
pair = lambda n, x=0: 1 - n + 2 * n * w + x        # disc with n mixed pairs, extra light fields x
bulk = lambda n, x=0: pair(n, x) - 1               # bulk leg relative to the bare D(-1) disc of tau
# (sector) -> options for every factor: (weight, dotted-triplet indices, SU(4) six/ten indices, quartet indices)
F_ = [(pair(1), 1, 0, 0), (pair(1, 2 * lam), 0, 0, 0)]
phi = [(Fr(0), 0, 1, 0), (pair(1, chi), 0, 0, 0)]                # by displacement (index handed to bulk) or phi.chi W0
Lt = [(Fr(0), 0, 0, 1), (pair(1, mu - w), 0, 0, 0)]              # by lambda shift, or mubar w Lambda
def best(sector):
    out = []
    if sector == (4, 2, 2):        # bulk = (Q^-)^2 tau: carries a six/ten index, couples to light modes only
        B = [(bulk(1), 1, 'handed'), (bulk(1, chi), 1, 'light'), (bulk(1, 2 * mu - 2 * w), 0, 'light'), (2 * lam, 1, 'light'), (2 * lam, 0, 'light')]
        for f in F_:
            for p in phi:
                for b in B:
                    if (b[2] == 'handed') != (p[2] == 1): continue
                    if (f[1] + b[1]) % 2: continue         # single dotted triplet averages to zero
                    out.append(f[0] + p[0] + b[0])
    if sector == (3, 3, 2):
        for a in Lt:
            for b in Lt:
                n = a[3] + b[3]
                out.append(a[0] + b[0] + {2: Fr(0), 1: lam, 0: max(2 * lam, bulk(1, 2 * mu - 2 * w), bulk(1, chi))}[n])
    return max(out)
m = {s: best(s) for s in [(4, 2, 2), (3, 3, 2)]}
print('[count] largest weight by sector', {k: str(v) for k, v in m.items()}, '; c_half needs +1/2, photon pair would be', 2 * pair(1))
assert max(m.values()) == 0 and 2 * pair(1) == 1
# (4,3,1): one theta with eta, three free eta's but only one momentum left to absorb them
free_eta, spinors_used = 4 - 1, 4 + 3 + 4 + 2 + 1
assert (16 - spinors_used) // 2 == 1 and free_eta > 1
# conversion: coefficient of taubar derivative of e^{2 pi i tau}(1+c y^-1/2), d y/d taubar = i/2
y = 37.0; h = 1e-5; fn = lambda y: y ** -0.5
assert np.isclose((fn(y + h) - fn(y - h)) / (2 * h) * 0.5j, -0.25j * y ** -1.5)

# 4. [alg]/[num] noncommutative U(1) instanton: Y_a = c_a sqrt(u_N), u_N = 1-2/(N(N+1)) on N>=1
N = np.arange(1, 4000, dtype=float); u = 1 - 2 / (N * (N + 1))
assert u[0] == 0 and np.allclose(u[1:] * (N[:-1] + 2) - u[:-1] * N[:-1], 2)     # sum_a [Y_a,Y_a^+] = 2
# F in the su(2) triplet: on level N, [Y_a,Y_b^+] = A delta_ab + B c_b^+ c_a
up = 1 - 2 / ((N + 1) * (N + 2)); A = up; B = up - u
assert np.allclose(2 * A + B * N, 2)
# traceless part M_ab = B(c_b^+ c_a - N/2 delta_ab); sum over a level of tr M^2 = B^2 N(N+1)(N+2)/2; charge = half the total
def level(n):                      # explicit matrices on level n, compared with the closed form
    U = lambda j: 1 - 2 / (j * (j + 1)); tot = 0; M = {}
    for a in range(2):
        for b in range(2):
            T = np.zeros((n + 1, n + 1))
            for k in range(n + 1):
                o = [k, n - k]
                if o[a] == 0: continue
                x = np.sqrt(o[a]); o[a] -= 1; x *= np.sqrt(o[b] + 1); o[b] += 1; T[o[0], k] += x
            M[a, b] = U(n + 1) * (T + (a == b) * np.eye(n + 1)) - U(n) * T - (a == b) * np.eye(n + 1)
    assert np.allclose(M[0, 0] + M[1, 1], 0)
    return sum(np.trace(M[a, b] @ M[b, a]) for a in range(2) for b in range(2))
dens = B ** 2 * N * (N + 1) * (N + 2) / 2
assert all(np.isclose(level(n), dens[n - 1]) for n in range(1, 9))
charge = dens.sum() / 2
assert abs(charge - 1) < 1e-6
print('[num] instanton charge', charge, '; |F-F_const| N^2 ->', (B * N ** 3)[-1])
decay = np.log((B * N)[3000] / (B * N)[300]) / np.log(N[3000] / N[300])
assert abs(decay + 2) < 0.02       # |F - F_const| ~ N^-2 ~ r^-4, so the potential ~ r^-3

# 5. [num] supersymmetric radial pair: for k>0 the boson-fermion phase is pi/2 for any W that vanishes at infinity;
#    a constant W(infinity)=M gives pi/2 - arctan(M/k)-type k dependence, i.e. a density difference
def phase(nu, dW, k, R=400.0, sgn=+1):
    # H = -d^2 + W^2 + sgn*W',  W = (nu+1/2)/r + dW ; regular solution, phase at R relative to kr
    W_ = lambda r: (nu + .5) / r + dW(r)
    Wp = lambda r: (W_(r + 1e-5) - W_(r - 1e-5)) / 2e-5
    U = lambda r: W_(r) ** 2 + sgn * Wp(r) - k * k
    n = 80000; r = 0.02; hh = (R - r) / n
    L = nu if sgn < 0 else nu + 1                      # r^{L+1/2}
    f, g = 1.0, (L + .5) / r
    for _ in range(n):
        k1, l1_ = g, U(r) * f; k2, l2_ = g + hh / 2 * l1_, U(r + hh / 2) * (f + hh / 2 * k1)
        k3, l3_ = g + hh / 2 * l2_, U(r + hh / 2) * (f + hh / 2 * k2); k4, l4_ = g + hh * l3_, U(r + hh) * (f + hh * k3)
        f, g = f + hh / 6 * (k1 + 2 * k2 + 2 * k3 + k4), g + hh / 6 * (l1_ + 2 * l2_ + 2 * l3_ + l4_); r += hh
        if abs(f) > 1e6: f, g = f / 1e6, g / 1e6
    return np.arctan2(f * k, g)
wrap = lambda x: (x + np.pi / 2) % np.pi - np.pi / 2
res = []
for name, dW in [('0', lambda r: 0.0), ('r^-3', lambda r: 1.7 * r / (1 + r * r) ** 2), ('1/r', lambda r: 0.3 * r / (1 + r * r)), ('const', lambda r: 0.2 * r / np.sqrt(1 + r * r))]:
    d = [wrap(phase(1.0, dW, k, sgn=+1) - phase(1.0, dW, k, sgn=-1)) for k in (0.5, 1.3)]
    res.append(d); print('[num] tail', name, 'boson-fermion phase', np.round(d, 4))
for d in res[:3]: assert all(abs(abs(x) - np.pi / 2) < 0.012 for x in d)
assert abs(res[3][0] - res[3][1]) > 0.1
print('all assertions passed')
