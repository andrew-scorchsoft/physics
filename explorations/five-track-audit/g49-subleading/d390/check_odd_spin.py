"""Checks for ODD-SPIN.md (D390). Theta conventions: periods 1 and tau, th1'(0)=2 pi eta^3, as Sen 2607.12031."""
import itertools, cmath
import numpy as np
import mpmath as mp
mp.mp.dps = 20
rng = np.random.default_rng(390)
pi, I = mp.pi, mp.mpc(0, 1)

def th(n, z, tau, d=0):
    return mp.jtheta(n, pi*z, mp.exp(I*pi*tau), d)*pi**d
def eta(tau):
    q = mp.exp(2j*pi*tau)
    return mp.exp(I*pi*tau/12)*mp.qp(q, q)
def close(a, b, e=1e-9): assert abs(a-b) < e*max(1, abs(b)), (a, b)

# 1. Sen's torus numbers, direct quadrature of his (3.5)-(3.9), then (3.10)-(3.11).
for th0 in (mp.mpf('1.65'), mp.mpf('1.9')):
    tau = mp.exp(I*th0); t1p = th(1, 0, tau, 1); close(t1p, 2*pi*eta(tau)**3)
    x1, y1 = mp.mpc('0.13', '0.31'), mp.mpc(0)
    f = lambda z: th(1, x1-z, tau)*th(1, x1+z-2*y1, tau)*t1p/(th(1, x1-y1, tau)*th(1, z-y1, tau))**2
    c1, c3 = mp.mpc('0.05', '0.4'), mp.mpc('0.4', '0.03')
    I1 = mp.quad(f, [c1, c1+.5, c1+1]); I2 = mp.quad(f, [c3, c3+tau/2, c3+tau])/tau
    close(I2-I1, I/(tau*eta(tau)**3))
    # (3.7): derivative acts on y2 at fixed y2'.
    g = lambda y2: mp.diff(lambda s: th(1, y2, tau)**4*th(1, 2*y2-2*s, tau)
                           / (th(1, s, tau)**2*th(1, 2*y2-s, tau)**2), y2)/t1p**2
    for y2 in (mp.mpc('.2', '.3'), mp.mpc('.37', '.51')): close(g(y2), -1/(pi*eta(tau)**3), 1e-7)
assert mp.almosteq(2*(1/(8*pi))*(pi/6), mp.mpf(1)/24)
print("1 Sen integrals reproduced; total coefficient 1/24 of the index")

# 2. Trace lemma. In the R sector U=Gamma_*Gamma^i reflects direction i, and anticommutes with (-1)^F=Gamma_*.
def gammas(n):
    s = [np.array(m, complex) for m in ([[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]])]
    out = []
    for k in range(n//2):
        for a in (0, 1):
            m = np.eye(1)
            for j in range(n//2):
                m = np.kron(m, s[2] if j < k else s[a] if j == k else np.eye(2))
            out.append(m)
    star = np.eye(2**(n//2), dtype=complex)
    for g in out: star = star@g
    return out, star*(1j)**(n//2)
for n in (6, 10):
    G, S = gammas(n); assert np.allclose(S@S, np.eye(len(S)))
    for i in range(n):
        U = S@G[i]; Ui = np.linalg.inv(U)
        assert np.allclose(U@S@Ui, -S)
        for j in range(n): assert np.allclose(U@G[j]@Ui, (-1 if i == j else 1)*G[j])
    for rank in (1, n-1, n):                       # words of 10 or n+4 gammas.v, v in a rank-dim space
        B = rng.normal(size=(rank, n)); W = np.eye(len(S), dtype=complex)
        for v in rng.normal(size=(n+4, rank))@B: W = W@sum(a*g for a, g in zip(v, G))
        tr = abs(np.trace(S@W))/np.linalg.norm(W)
        assert (tr < 1e-10) if rank < n else (tr > 1e-6)
print("2 reflection lemma: odd trace zero for <=5 (<=9) independent DD vectors, nonzero with 6 (10)")

# 3. Explicit Berezin/Wick for two marks + w,w^dagger: six PCOs, each psi.dX, with <dX^i dX^j> = d_ij C_ab + means m_a^i.
perms = [(p, (-1)**sum(p[a] < p[b] for a in range(6) for b in range(a))) for p in itertools.permutations(range(6))]
def wick(idx, C, m):
    if not idx: return 1.
    a, ia = idx[0]
    r = m[a, ia]*wick(idx[1:], C, m)
    for k in range(1, len(idx)):
        if idx[k][1] == ia: r += C[a, idx[k][0]]*wick(idx[1:k]+idx[k+1:], C, m)
    return r
C = rng.normal(size=(6, 6)); C = C+C.T
chi = np.outer(rng.normal(size=6), rng.normal(size=6)); rank5 = rng.normal(size=(6, 5))@rng.normal(size=(5, 6))
full = rng.normal(size=(6, 6))
def berezin(m): return sum(s*wick([(a, p[a]) for a in range(6)], C, m) for p, s in perms)
assert abs(berezin(0*chi)) < 1e-10 and abs(berezin(chi)) < 1e-10 and abs(berezin(rank5)) < 1e-9
assert abs(berezin(full)-np.linalg.det(full)) < 1e-9 and abs(np.linalg.det(full)) > 1e-3
# Contractions C need equal indices, which epsilon_{i1..i6} forbids, so only the means survive although the psi count is saturated.
def max_dd(marks, legs):                           # picture -2 per mark, -1 per w leg; PCO charge balance as D385 sec.3
    need = 2*marks+legs; best = 0
    for v in range(need+1):
        for n2 in range(need+1-v):
            n1 = need-2*n2; n0 = need-v-n1-n2
            if n1 >= 0 and n0 >= 0: best = max(best, n1)
    return best
assert [max_dd(1, 0), max_dd(2, 0), max_dd(1, 2), max_dd(2, 2), max_dd(3, 0)] == [2, 4, 4, 6, 6]
print("3 Berezin integral with six PCO fermions = det(mean vectors): 0 for chi only, 0 at rank 5")

# 4. Ghost factor in the odd structure: finite with separated operators, double pole with none (0 x inf); twist regulator.
tau = mp.mpc(0, '1.1'); t1p = th(1, 0, tau, 1)
def small(x, y, z1, z2, q):                        # Sen (2.13)
    Q = q*(z1-z2)
    return -th(1, z1-z2, tau)**(q*q)*t1p**(2-q*q)*th(1, 2*x-2*y+Q, tau)/(th(1, x-y, tau)*th(1, x-y+Q, tau))**2
x, y, a, b = mp.mpc('.2', '.1'), mp.mpc('.45', '.33'), mp.mpc('.7', '.2'), mp.mpc('.05', '.5')
ghost = small(x, y, a, b, 2); assert 1e-6 < abs(ghost) < 1e6
r = [small(y+s, y, 0, 0, 0)*s**3 for s in (mp.mpf('1e-3'), mp.mpf('1e-4'))]; close(r[0], r[1], 1e-4)
reg = [abs(th(1, e, tau)**3/th(1, e, tau))/e**2 for e in (mp.mpf('1e-3'), mp.mpf('1e-4'))]
close(reg[0], reg[1], 1e-4)                        # six DD modes over one beta-gamma pair: O(eps^2), unambiguous zero
# index of the twisted D(-1)/D3 loop: fermion/boson oscillators cancel, prod 2 sin(pi v)
idx = lambda v: np.prod([2*np.sin(np.pi*a) for a in v])
assert abs(idx((0, 0, 0))) < 1e-12 and abs(idx((.5, -.5, 0))) < 1e-12 and abs(idx((1/3, 1/3, -2/3))+3*3**.5) < 1e-9
print("4 odd ghost factor finite; flat and ALE index 0, C^3/Z_3 twisted index magnitude 3 sqrt3")

# 5. One-mark annulus without Euler counting: even spin sums. (DD label, ND label, sign).
pure = [(3, 3, 1), (4, 4, -1), (2, 2, -1)]; mixed = [(3, 2, 1), (2, 3, -1)]      # (4,1) term has th1(0)^2=0
e_nu = lambda n, t: -th(n, 0, t, 2)/th(n, 0, t)+th(1, 0, t, 3)/(3*th(1, 0, t, 1)) # S_n(u)^2 = P(u)-e_n
for T in ('0.4', '1', '2.3'):
    t = mp.mpc(0, mp.mpf(T)); u = mp.mpc('.21', '.13')
    for L in (pure, mixed): close(sum(s*th(a, 0, t)**2*th(c, 0, t)**2 for a, c, s in L), 0, 1e-12)
    S2 = lambda n, u: (th(1, 0, t, 1)*th(n, u, t)/(th(n, 0, t)*th(1, u, t)))**2
    close(S2(3, u)-S2(2, u), (e_nu(2, t)-e_nu(3, t)), 1e-8)
    close(sum(s*th(a, 0, t)**4*S2(a, u) for a, c, s in pure), 0, 1e-9)           # fermion bilinear, pure
    K = sum(s*(th(a, 0, t)*th(c, 0, t))**2*S2(a, u) for a, c, s in mixed)        # DD-DD bilinear, mixed
    K2 = sum(s*(th(a, 0, t)*th(c, 0, t))**2*S2(a, mp.mpc('.37', '.05')) for a, c, s in mixed)
    close(K, K2, 1e-9); close(abs(K), abs(pi**2*(th(2, 0, t)*th(3, 0, t)*th(4, 0, t)**2)**2), 1e-8)
    for n in (2, 3, 4):                                                          # no 1/u term: no 1/p^2 enhancement
        h = mp.mpf('1e-3'); assert abs((S2(n, h)-S2(n, -h))*h) < 1e-9
print("5 one-mark spin sums vanish pointwise; mixed O(p^2) remainder has nonzero, u-independent coefficient")

# 6. mu-bar mu chi annulus: the DD-odd structure is finite and equals the even sum.
for T in ('0.6', '1.4'):
    t = mp.mpc(0, mp.mpf(T)); z = mp.mpc(0, '.23')*t; h = z/2
    close(sum(s*(th(a, h, t)*th(c, 0, t))**2 for a, c, s in pure), 0, 1e-12)      # inner D(-1): odd = th1(0)^2 th1(h)^2 = 0
    even = (th(3, h, t)*th(2, 0, t))**2-(th(2, h, t)*th(3, 0, t))**2
    odd = (th(1, h, t)*th(4, 0, t))**2; close(even, odd, 1e-12); assert abs(odd) > 1e-4
print("6 mu-bar mu chi: inner D(-1) odd part 0; inner D3 |odd| = |even|, so sum is 0 or doubled by chirality")

# 7. Annulus order is sqrt(g_B)^(W/2) (D386 SOURCE-CENSUS sec.2). List every monomial of W=2 by doubled weights.
dbl = {'w': 2, 'wbar': 2, 'chi': 2, 'mu': 3, 'mubar': 3, 'lam': 3, 'E': 4, 'J': 4}
W2 = sorted(tuple(m) for n in (1, 2, 3) for m in itertools.combinations_with_replacement(dbl, n) if sum(dbl[k] for k in m) == 4)
charge = lambda m: m.count('w')+m.count('mu')-m.count('wbar')-m.count('mubar')
neutral = [m for m in W2 if charge(m) == 0]
assert neutral == [('E',), ('J',), ('chi', 'chi'), ('w', 'wbar')]                # E, J alone are SO(4) triplets
assert all('mu' not in m and 'lam' not in m and 'mubar' not in m for m in W2)
print("7 neutral W=2 annuli: wbar w, chi^2, and single triplets E, J; no retained fermion pair")
