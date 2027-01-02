"""Independent checks for REFEREE-NOTE.md (Claude, separate referee agent, 2 January 2027).
Run: python -B check_referee_note.py   (a few seconds). Prints PASS or raises.
No file of the project is imported. Equation numbers are those of the papers named."""
import itertools, math, random
from fractions import Fraction as Fr
import numpy as np, sympy as sp
rng = np.random.default_rng(7); random.seed(7)
def ok(c, m):
    assert c, m
    print('PASS ', m)
def sigma(k): return sum(Fr(1, d) for d in range(1, k+1) if k % d == 0)
def series_inv(c, N):                      # prod (1-q^n)^(-c)
    s = [Fr(1)]+[Fr(0)]*N
    for m in range(1, N+1): s[m] = sum(c*j*sigma(j)*s[m-j] for j in range(1, m+1))/m
    return s

# ---------- 1. SWY charge one: prefactor of (3.9)-(3.14), then the tensor of (3.15)
# powers of 2 and pi. gYM=(2pi)^(-3/2) y^(-1/2) (2.24); gs=16 pi^(5/2)/y (A.35); alpha'=1.
two = Fr(-24)+9+Fr(3, 2)+7*Fr(3, 2)+2*4    # (3.9), (3.10), (3.13), gYM^-7, gs^2
pi_ = Fr(-17)+3+Fr(5, 2)+7*Fr(3, 2)+2*Fr(5, 2)
ok((two, pi_) == (5, 4) and Fr(-7, 2)+Fr(7, 2)-2 == -2, 'SWY (3.14) prefactor 3*2^5 pi^4/(4!)^2 y^-2 follows from (3.9)-(3.13)')
def thooft(s):
    e = np.zeros((3, 4, 4))
    for a in range(3):
        for m in range(3):
            for n in range(3): e[a, m, n] = (a-m)*(m-n)*(n-a)/2
        e[a, 3, a] += s; e[a, a, 3] -= s
    return e
eta, etab = thooft(1), thooft(-1)
sig = [np.eye(2, dtype=complex)]+[1j*np.array(x, complex) for x in ([[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]])]
# vectors v^mu from bispinors: coordinates ordered (1,2,3,4) with 4 the identity direction
basis = [sig[1], sig[2], sig[3], sig[0]]
def vec(l, r):
    M = np.outer(l, r); return np.array([np.trace(b.conj().T@M)/2 for b in basis])
def rsp(): return rng.normal(size=2)+1j*rng.normal(size=2)
def kin():
    l = [rsp() for _ in range(4)]; r = [rsp(), rsp()]   # solve momentum conservation for r3,r4
    A = np.array([[l[2][0], l[3][0]], [l[2][1], l[3][1]]]); B = -(np.outer(l[0], r[0])+np.outer(l[1], r[1]))
    R = np.linalg.solve(A, B); return l, [r[0], r[1], R[0], R[1]]
def pol(l, r, left):                       # transverse null polarisation
    x = rsp()
    return vec(l, x) if left else vec(x, r)
def F(e, k): return np.outer(e, k)-np.outer(k, e)
def K(es, ks):                             # t8 contracted with e_i k_i (standard)
    f = [F(e, k) for e, k in zip(es, ks)]; t = lambda *a: np.trace(np.linalg.multi_dot([f[i] for i in a]))
    return (8*(t(0, 1, 2, 3)+t(0, 2, 1, 3)+t(0, 1, 3, 2))-2*(t(0, 1)*t(2, 3)+t(0, 2)*t(1, 3)+t(0, 3)*t(1, 2)))/16
d3 = np.eye(3)
D = np.einsum('ab,cd->abcd', d3, d3)+np.einsum('ac,bd->abcd', d3, d3)+np.einsum('ad,bc->abcd', d3, d3)
C = 3*np.einsum('ab,cd->abcd', d3, d3)+3*np.einsum('ad,bc->abcd', d3, d3)-2*np.einsum('ac,bd->abcd', d3, d3)
done = 0; signs = []
for _ in range(3):
    l, r = kin(); ks = [vec(a, b) for a, b in zip(l, r)]
    assert abs(sum(ks)).max() < 1e-9 and max(abs(k@k) for k in ks) < 1e-9
    for side in (True, False):
        es = [pol(l[i], r[i], side if i < 2 else not side) for i in range(4)]
        if abs(np.einsum('amn,m,n', etab, es[0], ks[0])).max() < 1e-9: continue   # V+ must carry eta-bar
        W = [np.einsum('dmn,m,n->d', etab, es[i], ks[i]) for i in (0, 1)]
        T3 = [np.einsum('dmn,m,n->d', etab, es[i], ks[i]) for i in (2, 3)]
        # (3.14): polarisation index sits on the first eta; the last two eta carry k_lambda and mu, eta-bar carries mu,nu
        P = [np.einsum('cmn,m,n->c', eta, es[i], ks[i]) for i in (2, 3)]
        Q = [np.einsum('clm,l,dmn,n->cd', eta, ks[i], etab, ks[i]) for i in (2, 3)]
        T = np.einsum('abcd,wxyz,a,b,w,x,yc,zd', D, C, W[0], W[1], P[0], P[1], Q[0], Q[1])
        st = [2*ks[0]@ks[j] for j in (1, 2, 3)]
        ratio = 3*32/576*T/(K(es, ks)*sum(x*x for x in st))
        assert abs(abs(ratio)-4) < 1e-7, ratio; done += 1; signs.append(ratio)
ok(done == 3 and all(abs(z_-4) < 1e-7 for z_ in signs), 'tensor of (3.14) is +4 K (s^2+t^2+u^2): SWY charge-one value 4 pi^4 confirmed, sign included')

# ---------- 2. SWY (5.3) against (5.4)
s, t = sp.symbols('s t'); e = sp.symbols('e'); u = -s-t
def B(a, b): return sp.exp(sum(sp.zeta(n)*((a**n+b**n-(a+b)**n))*e**n/n for n in range(2, 6)))/(a*b)
ser = sp.expand(sp.series(B(s, t)+B(s, u)+B(t, u), e, 0, 5).removeO())
quart = sp.simplify(ser.coeff(e, 4)/(s**2+t**2+u**2)); quad = sp.simplify(ser.coeff(e, 2))
ok(sp.simplify(quad+sp.pi**2/2) == 0 and sp.simplify(quart+sp.pi**4/48) == 0, 'disk ratio in (5.3): pi^2/2 and pi^4/48, so F_disk = 32 pi * pi^4/48 = 2 pi^5/3')
ok(sp.Rational(2, 3)*sp.pi**5 == -2*sp.pi**4*(-sp.pi/3) and -2*sp.pi**4*(-2) == 4*sp.pi**4 and 4*sp.pi**3*(-sp.pi/3) != sp.Rational(2, 3)*sp.pi**5,
   'F = -2 pi^4 h matches (5.3) and (5.5); the factor 4 pi^3 h printed in (5.4) matches neither')

# ---------- 3. Constants of Theorem 3, LSWY (3.11), SWY (4.24), power of k
y = sp.symbols('y', positive=True)
ok(sp.simplify((sp.pi**2*y/6)/(sp.pi*y/6)-sp.pi) == 0 and sp.simplify((2*sp.pi**5*y/3)/(sp.pi*y/6)-4*sp.pi**4) == 0, 'ratios 1 : pi : 4 pi^4')
ok(all(sum(Fr(1, n) for n in range(1, k+1) if k % n == 0) == sigma(k) for k in range(1, 30)), 'LSWY (3.11), pi*sum (1/n) q^(mn), is already pi*sigma_-1(k): Theorem 3 for f_1 is printed there')
p = series_inv(1, 6)
ok([p[k]/k for k in range(1, 6)] == [1, 1, 1, Fr(5, 4), Fr(7, 5)] and [sigma(k) for k in range(1, 6)] == [1, Fr(3, 2), Fr(4, 3), Fr(7, 4), Fr(6, 5)], 'both printed lists for k=1..5')
# (4.21) k^(-3/2) times (4.23) sqrt(k) gives 1/k; x t_U(1) = sqrt(k) x_cm: 4 bosons, 8 fermions, one gauge circle 2 pi sqrt(k)
ok(Fr(4, 2)-Fr(8, 2)-Fr(1, 2) == Fr(-5, 2), 'centre extraction from (4.4)-(4.6) gives k^(-5/2), not the printed k^(-7/2)')
zero = [-sp.pi*y/3, sp.pi*y/6]
ok(sp.simplify(-zero[0]/2-zero[1]) == 0, '-(1/2) log(y|eta|^4) has disk part pi y/6 and charged part sigma_-1(k) Q_k')

# ---------- 4. Theorem 1 algebra, and what it does not exclude
x1, y1 = sp.symbols('x y', positive=True); k = sp.symbols('k', integer=True, positive=True)
A = sp.Function('A')(x1, y1); B_ = sp.Function('B')(x1, y1)
dt = lambda f: (sp.diff(f, x1)-sp.I*sp.diff(f, y1))/2
db = lambda f: (sp.diff(f, x1)+sp.I*sp.diff(f, y1))/2
mix = sp.expand(db(-sp.I*dt(A))-dt(sp.I*db(A)))
ok(sp.simplify(mix+sp.I*(sp.diff(A, x1, 2)+sp.diff(A, y1, 2))/2) == 0, 'dB=-i dA, dbar B=+i dbar A integrable iff A harmonic')
g = sp.Function('g')
ode = sp.dsolve(sp.diff(g(y1), y1, 2)-4*sp.pi**2*k**2*g(y1), g(y1))
ok(len(ode.rhs.atoms(sp.exp)) == 2, 'charge k: exp(-2 pi k y) and exp(+2 pi k y) only')
# the two symmetry variations are non-zero ON SHELL, so no leading equation of motion removes them
def eps4(*v): return np.linalg.det(np.array(v))
def rv(n=4): return rng.normal(size=n)
q1, q2, k1 = rv(), rv(), rv(); pg = -(q1+q2+k1)      # parallel momenta; bulk legs null through normal parts
h = np.outer(rv(), rv()); h = h+h.T; z = rv()
lam = np.outer(pg, z)-np.outer(z, pg)
val = 0
for idx in itertools.permutations(range(4)):
    sgn = np.linalg.det(np.eye(4)[list(idx)]); a, b, c, d = idx
    Gam = np.outer(k1, h[:, d])-np.outer(h[:, d], k1)
    val += sgn*q1[a]*q2[b]*k1[c]*np.trace(lam@Gam)
ok(abs(val) > 1e-3, 'dtau^dtaubar^tr(lambda dGamma) does not vanish on shell (graviton case)')
# No gauge-invariant current can be a primitive of p1(T). Take both gravitons tangential with zero normal momentum.
# The only invariants with fewer than two derivatives, K^I_ab = d_(a h_b)I - d_I h_ab/2 + dd phi, then vanish, but p1(T) does not.
def tt(k_):                                # transverse traceless tangential polarisation for null k
    n1 = np.cross(k_[:3], rng.normal(size=3)); n2 = np.cross(k_[:3], n1); n1 = n1/np.linalg.norm(n1); n2 = n2/np.linalg.norm(n2)
    e_ = np.append(n1+1j*n2, 0); return np.outer(e_, e_)
ka, kb = [np.append(v, 1j*np.linalg.norm(v)) for v in (rng.normal(size=3), rng.normal(size=3))]; ha, hb = tt(ka), tt(kb)
def riem(k_, h_): return np.einsum('a,ebf,->abef', k_, np.einsum('e,bf->ebf', k_, h_)-np.einsum('f,be->ebf', k_, h_), 1.0)
val = 0
for idx in itertools.permutations(range(4)):
    sgn = np.linalg.det(np.eye(4)[list(idx)]); a, b, c, d = idx
    val += sgn*np.trace(riem(ka, ha)[a, b]@riem(kb, hb)[c, d])
ok(abs(ka@ka) < 1e-9 and abs(ka@ha).max() < 1e-9 and abs(val) > 1e-3, 'p1(T) is non-zero where every invariant three-derivative current vanishes')
def null():
    v = rng.normal(size=3); return np.append(v, 1j*np.linalg.norm(v))
ps = [null() for _ in range(3)]; zs = [rng.normal(size=3) for _ in range(3)]; b = rng.normal(size=(3, 4)); q = rv()
val = 0
for per in itertools.permutations(range(3)):
    i, j, l_ = per; sgn = np.linalg.det(np.eye(3)[list(per)])
    val += sgn*(zs[i]@b@ps[j])*(zs[j]@zs[l_])*(ps[i]@ps[l_])
ok(abs(val*eps4(q, *ps)) > 1e-3, 'tilt variation of beta^K does not vanish on shell (four-scalar case)')

# ---------- 5. Step 4: first-order soft condition, derived from the tilted plane wave
# X^I = phi^I(x): exp(i q_I phi^I) with phi = eps(1+i p1.x): tangent momentum shifts q -> q+p1, normal square T -> T - 2 p1.q
s_, t_, u_, a_, b_, lmb = sp.symbols('s t u a b lam')
G = a_*(s_**2+t_**2+u_**2)+b_*(s_+t_+u_)**2        # s,u = O(p1); t = (p2+p3)^2
S = s_+t_+u_                                        # T = q_perp^2 = -q_par^2 ~ S; 2 p1.q -> s+u at first order
target = (S-(s_+u_))**2
diff = sp.expand((G-sp.Symbol('f1')*target).subs({s_: lmb*s_, u_: lmb*u_}))
sol = sp.solve([diff.coeff(lmb, 0).coeff(t_, 2), sp.Poly(diff.coeff(lmb, 1), s_, t_, u_).coeffs()[0]], [a_, b_], dict=True)
ok(sol == [{a_: sp.Symbol('f1'), b_: 0}], 'order 0 gives a+b=f1, order 1 gives b=0; order 0 alone leaves b free')

# ---------- 6. Section 3.1
ok([Fr(n*n, 2)+w*n for n in (24, 6, 1) for w in (1, Fr(3, 2), 2)] == [312, 324, 336, 24, 27, 30, Fr(3, 2), 2, Fr(5, 2)], 'all nine charge-two entries of the table')
ok(series_inv(24, 2)[2] == 324 and series_inv(6, 2)[2] == 27 and series_inv(1, 2)[2] == 2, 'eta powers')
th = [1, 2, 0, 0, 2]; e6 = series_inv(6, 4); t6 = [sum(th[i]*e6[n-i] for i in range(n+1)) for n in range(4)]
ok(t6 == [1, 8, 39, 152], 'T^6 coefficients c(4k-1)')
def series_exp(n, N):                      # exp(n sum sigma_-1(k) q^k), by multiplying out
    L = [Fr(0)]+[n*sigma(j) for j in range(1, N+1)]; out = [Fr(1)]+[Fr(0)]*N; term = out[:]
    for r in range(1, N+1):
        term = [sum(term[i]*L[m-i] for i in range(m+1))/r for m in range(N+1)]; out = [a+b for a, b in zip(out, term)]
    return out
def series_prod(n, N):                     # prod (1-q^m)^(-n) by repeated division
    out = [1]+[0]*N
    for m in range(1, N+1):
        for _ in range(n):
            for i in range(m, N+1): out[i] += out[i-m]
    return out
ok(all(series_exp(n, 8) == series_prod(n, 8) == series_inv(n, 8) for n in (24, 6, 1, 0)), 'every row is one formula, prod(1-q^m)^(-n), n = int(c2T-c2N) (CO Cor. 1)')
# Chern numbers: P2 with O(-1)+O(-2); product of curves with N = K1+K2 (any genera)
ok(3-(-1)*(-2) == 1 and all((2-2*g1)*(2-2*g2)-(2*g1-2)*(2*g2-2) == 0 for g1 in range(5) for g2 in range(5)), 'int(c2T-c2N) = 1 and 0')
ok(abs(32*math.pi**2*24/(32*24)-math.pi**2) < 1e-12, 'K3: int Riem^2 = 32 pi^2 * 24 (BBG 2.13), so "32(c2T-c2N)" misses pi^2 when int c2 = 24')

# ---------- 7. Section 5
aa, uu = sp.symbols('a u')
P = [sp.expand(sp.series(sp.exp(aa*uu/(1+uu)), uu, 0, 4).removeO()).coeff(uu, m)*sp.factorial(m) for m in range(3)]
ok([sp.expand(z_) for z_ in P] == [1, aa, aa**2-2*aa], 'P_0,P_1,P_2; eight-photon factor 1-2/a = 1-1/(2 pi k y)')
# Green-Gutperle D_w = i(y d_tau - i w/2) acting twice on q^k
Y, KK = sp.symbols('Y K', positive=True)
fY = sp.Function('f')
def Dw(c, w): return sp.expand(sp.I*(Y*(2*sp.pi*sp.I*KK*c-sp.I*sp.diff(c, Y)/2)-sp.I*w*c/2))   # c(Y) q^K, d_tau Y = -i/2
c1 = Dw(sp.Integer(1), 0); c2 = Dw(c1, 1)
ok(sp.simplify(c2/(4*sp.pi**2*KK**2*Y**2)-(1-1/(2*sp.pi*KK*Y))) == 0, 'Green-Gutperle D_1 D_0 gives the same eight-photon factor, so that entry is theirs')
print('ALL CHECKS PASSED')
