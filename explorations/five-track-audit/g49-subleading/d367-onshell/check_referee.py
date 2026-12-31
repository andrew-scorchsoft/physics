"""Adversarial referee check of ONSHELL.md. Own code; nothing is imported from check_onshell.py.
Part 1  direct numerical integration of the light integral with first-order insertions (SO(6) matrices, cubature)
Part 2  what p_2 is, the flux energy, and what external-leg factors do to route B
Part 3  the r^3 class: one supercharge, D eliminated, no group projection of the unknowns
Part 4  logarithms
Run: python -B check_referee.py   (numpy; one process, about 5 s).  Claude, separate referee agent.
"""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1')
import itertools, math, sys, time
from collections import defaultdict
from fractions import Fraction as Fr
from math import gamma
import numpy as np
T0 = time.time(); BAD = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name, info)
    if not ok: BAD.append(name)

# ================= Part 1 =================
# weight: exp[-chi^2 r - W^2 + J.W + 2i mub chi.Sigma mu - i(mub w lam + mu wb lam)], r=|w|^2=|W|, sqrt(a) absorbed.
# D enters as D' = iD, weight exp(-D^2/4+iD.W): mean -2W, covariance -2 (cubature nodes have variance 1/2).
eta = np.zeros((3, 4, 4)); etb = np.zeros((3, 4, 4))
for c in range(3):
    a, b = (c + 1) % 3, (c + 2) % 3
    for t in (eta, etb): t[c, a, b] = 1; t[c, b, a] = -1
    eta[c, c, 3] = 1; eta[c, 3, c] = -1; etb[c, c, 3] = -1; etb[c, 3, c] = 1
Sig = np.concatenate([eta, 1j * etb]).astype(complex)
eps4 = np.zeros((4,) * 4)
for p in itertools.permutations(range(4)): eps4[p] = np.linalg.det(np.eye(4)[list(p)])
Sbar = np.einsum('ABCD,aCD->aAB', eps4, Sig) / 2
pau = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]]); eps = np.array([[0, 1], [-1, 0]])
def cub(k, d):
    x, w = np.polynomial.hermite.hermgauss(k)
    return np.array(list(itertools.product(x, repeat=d))), np.prod(np.array(list(itertools.product(w, repeat=d))), 1) / np.pi ** (d / 2)
X4, W4 = cub(4, 6); X3, W3 = cub(3, 6); XD, WD = cub(3, 3)
lam = lambda a, A: 8 + 4 * a + A
def action(w, wb, chi):
    M = np.zeros((len(chi), 16, 16), complex); M[:, 4:8, 0:4] += 2j * np.einsum('na,aAB->nAB', chi, Sig)
    for A in range(4):
        for a in (0, 1):
            M[:, 4 + A, lam(a, A)] += -1j * w[a]
            for b in (0, 1): M[:, A, lam(b, A)] += -1j * wb[a] * eps[a, b]
    return M - np.swapaxes(M, 1, 2)
cacheC = {}
def ferm(key, w, wb, W, r, J):
    if (w.tobytes()) not in cacheC:
        chi = X3 / math.sqrt(r); cacheC[w.tobytes()] = (chi, np.linalg.inv(action(w, wb, chi)))
    chi, C = cacheC[w.tobytes()]; x2 = (chi ** 2).sum(1); T = np.zeros(C.shape, complex)
    if key == 'r mub chi mu': T[:, 4:8, 0:4] = r * np.einsum('na,aAB->nAB', chi, Sig)
    if key in ('r mub w lam', 'chi^2 mub w lam', 'mub F w lam', 'mub D w lam'):
        v = np.einsum('c,cab,b->a', J if 'F' in key else -2 * W, pau, w) if key[4] in 'FD' else w
        for A in range(4):
            for a in (0, 1): T[:, 4 + A, lam(a, A)] = v[a] * (r if key[0] == 'r' else x2 if key[0] == 'c' else 1)
    if key == 'r mu wb lam':
        for A in range(4):
            for a in (0, 1):
                for b in (0, 1): T[:, A, lam(b, A)] += r * wb[a] * eps[a, b]
    if key == 'chi W lam lam':
        Se = np.einsum('c,cad,db->ab', W, pau, eps); sX = np.einsum('na,aAB->nAB', chi, Sbar)
        for a in (0, 1):
            for b in (0, 1): T[:, 8 + 4 * a:12 + 4 * a, 8 + 4 * b:12 + 4 * b] += Se[a, b] * sX
    if key == 'mub mu lam lam':
        c = lambda i, j: C[:, i, j]
        return W3 @ sum(eps[a, b] * (c(4 + A, B) * c(lam(a, A), lam(b, B)) - c(4 + A, lam(a, A)) * c(B, lam(b, B)) + c(4 + A, lam(b, B)) * c(B, lam(a, A)))
                        for A in range(4) for B in range(4) for a, b in ((0, 1), (1, 0)))
    if key == '(mub mu)^2': return W3 @ np.abs(C[:, :8, :8]).sum((1, 2))      # every contraction needs a mu-mu propagator
    return W3 @ np.einsum('nij,nij->n', T, C)
def E(name, w, J):
    wb = w.conj(); W = np.einsum('a,cab,b->c', wb, pau, w).real; r = float((wb @ w).real); WJ = W @ J
    if 'mu' in name or 'lam' in name: return ferm(name, w, wb, W, r, J)
    x2 = (X4 ** 2).sum(1) / r; D = -2 * W + 2j * XD; d = lambda f: (WD @ f).real
    return {'r': lambda: r, 'chi^2': lambda: W4 @ x2, 'r^3': lambda: r ** 3, 'r chi^4': lambda: r * (W4 @ x2 ** 2), 'r^2 chi^2': lambda: r * r * (W4 @ x2),
            'r W.F': lambda: r * WJ, 'r F^2': lambda: r * (J @ J), 'chi^2 W.F': lambda: WJ * (W4 @ x2), 'r W.D': lambda: d(r * (D @ W)),
            'r D^2': lambda: d(r * (D * D).sum(1)), 'r D.F': lambda: d(r * (D @ J)), 'chi^2 W.D': lambda: d(D @ W) * (W4 @ x2),
            'W.DxF': lambda: d(np.cross(D, J) @ W)}[name]()
cx, cw = np.polynomial.legendre.leggauss(7)
NR = 5; mn = lambda n: gamma(n + 2) / gamma(n + 1.5)
Mn = lambda n: .5 * gamma((2 * n + 3) / 2) * 2 / (2 * n + 1) / math.factorial(2 * n)
def wvec(r, c): th = math.acos(c); return math.sqrt(r) * np.array([math.cos(th / 2), math.sin(th / 2)], complex)
def row(name):
    y = np.zeros(NR, complex); pw = set(); J = np.array([0, 0, 1.])
    rs = [.6, .8, 1., 1.3, 1.7, 2.2, 2.7]; al = range(-3, 4)
    def parts(r, c):
        w = wvec(r, c); a, b, z = E(name, w, J), E(name, w, -J), E(name, w, 0 * J); return [z, (a - b) / 2, (a + b) / 2 - z]
    T = np.array([[parts(q, c) for c in cx] for q in rs])
    co = np.linalg.solve(np.array([[q ** float(a) for a in al] for q in rs]), T.reshape(len(rs), -1)).reshape(len(al), len(cx), 3)
    for k in range(3):
        for a, ck in zip(al, co[:, :, k]):
            if abs(ck).max() < 1e-7: continue
            pw.add((k, a))                                     # (powers of F, power of r)
            for n in range(NR):
                q = 2 * n - k
                if q >= 0: y[n] += .5 * gamma((q + a + 3) / 2) * (cw @ (cx ** q * ck)) / math.factorial(q) / Mn(n) / mn(n)
    return y, pw
print('--- Part 1: responses y_0..y_3, own normalisation of each vertex')
chi = np.random.default_rng(1).normal(size=(4, 6)); w = wvec(1.7, .3)
check('SWY (3.3): fermion determinant = (r^4)^2, independent of chi', np.allclose(np.linalg.det(action(w, w.conj(), chi)), 1.7 ** 8))
# the author's rows, up to one factor per vertex; read from the output table of check_onshell.py
F_ = Fr
theirs = {'r': (1, 1, 1), 'chi^2': (F_(-3, 8), F_(-3, 16), F_(-1, 8)), 'r^3': (-16, -24, -32), 'r chi^4': (F_(-3, 2), F_(-3, 4), F_(-1, 2)), 'r^2 chi^2': (3, 3, 3),
          'r W.F': (0, -2, -4), 'r F^2': (0, F_(-3, 8), F_(-5, 6)), 'chi^2 W.F': (0, F_(3, 8), F_(1, 2)), 'r W.D': (-4, -6, -8), 'r D^2': (F_(-1, 4), F_(-3, 4), F_(-5, 4)),
          'r D.F': (0, 1, 2), 'chi^2 W.D': (F_(3, 4),) * 3, 'W.DxF': (0, 0, 0), 'r mub chi mu': (0, 0, 0), 'r mub w lam': (4, 4, 4), 'r mu wb lam': (4, 4, 4),
          'chi^2 mub w lam': (F_(-3, 2), F_(-3, 4), F_(-1, 2)), 'chi W lam lam': (F_(3, 4), F_(3, 8), F_(1, 4)), 'mub F w lam': (0, F_(1, 2), F_(2, 3)), 'mub D w lam': (1, 1, 1),
          'mub mu lam lam': (F_(5, 4), F_(5, 8), F_(5, 12)), '(mub mu)^2': (0, 0, 0)}
six = {(0, 1), (0, 3), (0, -1), (1, 2), (1, 0), (2, 1)}      # r, r^3, 1/r, r z, z/r, r s
okP = okT = ok6 = True; Y = {}
for nm, t in theirs.items():
    y, pw = row(nm); Y[nm] = y; P_ = np.array([(n + 1) * v for n, v in enumerate(y)])
    okP &= abs(np.diff(P_, 3)).max() < 1e-7 * (1 + abs(P_).max()); ok6 &= pw <= six
    t = np.array([float(v) for v in t]); okT &= abs(np.cross(y[:3].real, t)).max() + abs(np.cross(y[:3].imag, t)).max() < 1e-7 * (1 + abs(y).max()) and (abs(y).max() > 1e-7) == any(t)
    print('   %-16s' % nm, ' '.join('%9.4f' % (v.imag if abs(v.imag) > 1e-8 else v.real) for v in y[:4]), ' terms F^k r^p:', sorted(pw))
check('(n+1)y_n is quadratic in n, n=0..4, for 20 of the 24 vertices and 2 densities', okP)
check('after contraction only the six terms r, r^3, 1/r, r z, z/r, r s appear', ok6)
check('every row agrees with the author\'s row up to the vertex normalisation', okT)
# hand count: exponents of r after contraction: w 1/2, chi -1/2, lam -3/4, mu +1/4, D 1 or paired 0; F explicit
def lowest(k0):
    lo = 9
    for nw, nc, nl, nm_, nD, nF in itertools.product(range(7), range(7), range(5), range(5), range(3), range(3)):
        k2 = nw + nm_
        if 2 * nw + 2 * nc + 3 * nl + 3 * nm_ + 4 * nD + 4 * nF != 12 or k2 % 2 or (nl + nm_) % 2 or (k2 == 0) != k0 or nl < nm_: continue
        lo = min(lo, Fr(nw, 2) - Fr(nc, 2) - Fr(3 * nl, 4) + Fr(nm_, 4) + (nD % 2) + nF)
    return lo
check('power count: lowest power r^-1 with a charged pair, r^-3 without one', lowest(False) == -1 and lowest(True) == -3, '(chi^6 without a charged pair would break the quadratic form and diverge at n=0)')

# ================= Part 2 =================
print('--- Part 2: inputs')
for lab, f in (('y=n', lambda n: n), ('y=1', lambda n: 1), ('y=1/(n+1)', lambda n: 1 / (n + 1))):
    J = 60.; L = [n * math.log(J * J / 4) - math.lgamma(n + 1) for n in range(3000)]; m0 = max(L); g_ = [math.exp(x - m0) for x in L]
    mm = lambda n: math.exp(math.lgamma(n + 2) - math.lgamma(n + 1.5))
    R = sum(x * mm(n) * f(n) for n, x in enumerate(g_)) / sum(g_); print('   log-response at J=60 divided by J^3/8, %-10s %.6f' % (lab, R / (J ** 3 / 8)))
    if lab == 'y=n': check('p_2 alone carries |J|^3, with coefficient p_2|J|^3/8', abs(R / (J ** 3 / 8) - 1) < 2e-3)
def binding(b, A=1., D0=1e9):          # -(M-D3-A): central charges D0(1+ib1)(1+ib2) with b2=-b1, one unit of point charge
    D = D0 * (1 + b * b); return A - 2 * A * D * math.cos(2 * math.atan(b)) / (math.sqrt(A * A + D * D + 2 * A * D * math.cos(2 * math.atan(b))) + D) - A * A / (2 * D)
check('infinite volume: binding = A(1-cos 2arctan b) = 2A b^2/(1+b^2), even, no |b|^3', all(abs(binding(b) - 2 * b * b / (1 + b * b)) < 1e-7 for b in (-.7, -.2, .1, .3, 1.1)))
g = .37; b = 1e-3; a_ = g / (16 * math.pi ** 3)
check('normalisation: (arctan b/pi)^2/(4a) = 2(2pi/g) b^2 at leading order', abs((math.atan(b) / math.pi) ** 2 / (4 * a_) / (2 * 2 * math.pi / g * b * b) - 1) < 1e-5)
# route B with external-leg factors: hard rows H0=y0+e0, H1=y1+e1, H2=y2+e2
def solve(M, rhs):
    M = [list(map(Fr, r)) + [Fr(x)] for r, x in zip(M, rhs)]; n = len(M)
    for i in range(n):
        p = next(j for j in range(i, n) if M[j][i]); M[i], M[p] = M[p], M[i]; M[i] = [x / M[i][i] for x in M[i]]
        for j in range(n):
            if j != i: M[j] = [x - M[j][i] * y for x, y in zip(M[j], M[i])]
    return [r[-1] for r in M]
def H2(e0, e1, e2): p0, p1, p2 = solve([[1, 0, 0], [Fr(1, 2)] * 3, [0, 0, 1]], [-e0, -e1, 0]); return (p0 + 2 * p1 + 4 * p2) / 3 + e2
check('with p_2=0: c_half/m_2 = (3e_2-4e_1+e_0)/3', [H2(1, 0, 0), H2(0, 1, 0), H2(0, 0, 1)] == [Fr(1, 3), Fr(-4, 3), 1])
check('one common factor 1+c sqrt(g) r per closed leg, e=(2c,c,0): all three inputs hold and c_half/m_2 = -2c/3', H2(2, 1, 0) == Fr(-2, 3))
# unknowns a,q',p2,c ; add q'=0
sol = solve([[1, 1, 0, 2], [1, Fr(1, 2), Fr(1), 1], [0, 0, 1, 0], [0, 1, 0, 0]], [0] * 4)
check('adding the separated-annulus input q=0 removes that freedom (four conditions, four unknowns)', sol == [0] * 4)

# ================= Part 3 =================
print('--- Part 3: r^3 under one supercharge, D eliminated')
P = (1 << 61) - 1
N, ID, O, TW, SW, GH = [], {}, [], [], [], []
def add(n, odd, a, s4, u, w_, gh=0): ID[n] = len(N); N.append(n); O.append(odd); TW.append((a,) + tuple(s4) + (u,)); SW.append(w_); GH.append(gh)
U4 = lambda *A: tuple(sum(i == a for a in A) for i in range(4)); neg = lambda t: tuple(-i for i in t)
S2 = (1, -1); PR = list(itertools.combinations(range(4), 2))
for a in (0, 1): add(('w', a), 0, S2[a], U4(), 1, 2)
for a in (0, 1): add(('v', a), 0, S2[a], U4(), -1, 2)
for A in range(4): add(('m', A), 1, 0, U4(A), 1, 3)
for A in range(4): add(('n', A), 1, 0, U4(A), -1, 3)
for A, B in PR: add(('x', A, B), 0, 0, neg(U4(A, B)), 0, 2)
for a in (0, 1):
    for A in range(4): add(('l', a, A), 1, S2[a], neg(U4(A)), 0, 3)
NF = len(N); star = {}
for i in range(NF): add(('*',) + N[i], 1 - O[i], -TW[i][0], neg(TW[i][1:5]), -TW[i][5], 8 - SW[i], -1); star[i] = len(N) - 1
add('c', 1, 0, U4(), 0, 0, 1); C_ = ID['c']; add('c*', 0, 0, U4(), 0, 8, -2); CS = ID['c*']
for a in (0, 1):
    for A in range(4): add(('e', a, A), 0, S2[a], neg(U4(A)), 0, -1, 1)
for ab in ((0, 0), (0, 1), (1, 1)): add(('F',) + ab, 0, S2[ab[0]] + S2[ab[1]], U4(), 0, 4)
FL = [ID['F', 0, 0], ID['F', 0, 1], ID['F', 1, 1]]; PAIR = list(star.items()) + [(C_, CS)]
def fs(q):
    q = list(q); s = 1
    for i in range(1, len(q)):
        j = i
        while j and q[j - 1] > q[j]: q[j - 1], q[j] = q[j], q[j - 1]; s = -s; j -= 1
        if j and q[j - 1] == q[j]: return None, 0
    return tuple(q), s
cl = lambda r: {k: c % P for k, c in r.items() if c % P}
def mul(p, q):
    r = defaultdict(int)
    for (b, f), c in p.items():
        for (b2, f2), d in q.items():
            h, s = fs(f + f2)
            if s: r[(tuple(sorted(b + b2)), h)] += s * c * d
    return cl(r)
def lin(*tc):
    r = defaultdict(int)
    for c, p in tc:
        for k, d in p.items(): r[k] += c * d
    return cl(r)
tot = lambda L: lin(*[(1, p) for p in L])
def X(*n): i = ID[n]; return {((), (i,)): 1} if O[i] else {((i,), ()): 1}
def dd(p, i, right=False):
    r = defaultdict(int)
    for (b, f), c in p.items():
        if O[i]:
            if i in f: j = f.index(i); r[(b, f[:j] + f[j + 1:])] += c * (-1) ** (len(f) - 1 - j if right else j)
        elif i in b: l_ = list(b); l_.remove(i); r[(tuple(l_), f)] += c * b.count(i)
    return cl(r)
class Bracket:
    def __init__(s, S): s.R = {i: dd(S, i, True) for p in PAIR for i in p}
    def __call__(s, B):
        r = defaultdict(int); vs = {i for k in B for i in k[0] + k[1]}
        for i, j in PAIR:
            for x_, y_, sg in ((i, j, 1), (j, i, -1)):
                if y_ in vs and s.R[x_]:
                    for k, c in mul(s.R[x_], dd(B, y_)).items(): r[k] += sg * c
        return cl(r)
def reduce_(piv, r, t):
    while r:
        k = min(r)
        if k not in piv: c = pow(r[k], P - 2, P); piv[k] = ({q: d * c % P for q, d in r.items()}, {q: d * c % P for q, d in t.items()}); return None
        c = r[k]
        for tgt, src in ((r, piv[k][0]), (t, piv[k][1])):
            for q, d in src.items():
                z = (tgt.get(q, 0) - c * d) % P
                if z: tgt[q] = z
                else: tgt.pop(q, None)
    return t
def span(L):
    piv = {}
    for r in L: reduce_(piv, dict(r), {})
    return piv
def rels(L):
    piv = {}; out = []
    for i, r in enumerate(L):
        t = reduce_(piv, dict(r), {i: 1})
        if t is not None: out.append(t)
    return out
inside = lambda piv, r: reduce_(dict(piv), dict(r), {}) is not None
norm = lambda t: (t[0],) + tuple(q - min(t[1:5]) for q in t[1:5]) + (t[5],)
plus = lambda s, t, k=1: tuple(p + k * q for p, q in zip(s, t))
def monos(sw, gh, gho, F=True):
    """all monomials neutral under the maximal torus; no invariance imposed"""
    anti = [i for i in range(len(N)) if GH[i] < 0]; es = [i for i in range(len(N)) if N[i][0] == 'e' and N[i][1:] in gho]; fl = list(range(NF)) + (FL if F else []); byt = {}
    for tw_ in range(sw + 1):
        d = defaultdict(list)
        def rec(i, left, b, f, t):
            if left == 0: d[norm(t)].append((b, f)); return
            if i == len(fl): return
            u = fl[i]; rec(i + 1, left, b, f, t); k = 1
            while k * SW[u] <= left and not (O[u] and k > 1):
                rec(i + 1, left - k * SW[u], b if O[u] else b + (u,) * k, f + (u,) if O[u] else f, plus(t, TW[u], k)); k += 1
        rec(0, tw_, (), (), (0,) * 6); byt[tw_] = d
    out = []
    def antis(i, b, f, t, w_, g_):
        ne = gh - g_; left = sw - w_ + ne
        if ne >= 0 and left >= 0:
            for E_ in itertools.combinations_with_replacement(es, ne):
                t2 = t
                for u in E_: t2 = plus(t2, TW[u])
                for b2, f2 in byt.get(left, {}).get(norm(neg(t2)), ()): out.append((tuple(sorted(b + b2 + E_)), fs(f + f2)[0]))
        for j in range(i, len(anti)):
            u = anti[j]
            if (O[u] and u in f) or w_ + SW[u] - (gh - g_ - GH[u]) > sw: continue
            antis(j, b if O[u] else b + (u,), f + (u,) if O[u] else f, plus(t, TW[u]), w_ + SW[u], g_ + GH[u])
    antis(0, (), (), (0,) * 6, 0, 0); return out
w = [X('w', a) for a in (0, 1)]; v = [X('v', a) for a in (0, 1)]; m = [X('m', A) for A in range(4)]; n = [X('n', A) for A in range(4)]
l = [[X('l', a, A) for a in (0, 1)] for A in range(4)]; e = [[X('e', a, A) for a in (0, 1)] for A in range(4)]
x = lambda A, B: X('x', A, B) if A < B else (lin((-1, X('x', B, A))) if A > B else {})
def xd(A, B): return tot([lin((fs((A, B, c, d))[1], x(c, d))) for c, d in PR if len({A, B, c, d}) == 4])
dot = lambda p, q: lin((1, mul(p[0], q[1])), (-1, mul(p[1], q[0])))
rr = dot(v, w); r3 = mul(rr, mul(rr, rr)); low = lambda u: [u[1], lin((-1, u[0]))]
pf = lin((1, mul(x(0, 1), x(2, 3))), (-1, mul(x(0, 2), x(1, 3))), (1, mul(x(0, 3), x(1, 2))))
Fv = lambda a, b: X('F', min(a, b), max(a, b))
WF = lambda a, b: lin((2, mul(v[a], w[b])), (2, mul(v[b], w[a])), (1, Fv(a, b)))
QT = {}
for A in range(4):
    QT['m', A] = lin((-1, tot([mul(xd(A, B), dot(e[B], w)) for B in range(4)]))); QT['n', A] = tot([mul(xd(A, B), dot(e[B], v)) for B in range(4)])
    for a in (0, 1): QT['l', a, A] = lin((1, mul(WF(a, 0), e[A][1])), (-1, mul(WF(a, 1), e[A][0])))
for A, B in PR: QT['x', A, B] = lin((-1, dot(e[A], l[B])), (1, dot(e[B], l[A])))
for a in (0, 1): QT['w', a] = tot([mul(e[A][a], m[A]) for A in range(4)]); QT['v', a] = tot([mul(e[A][a], n[A]) for A in range(4)])
Q = lambda p: tot([mul(q, dd(p, ID[k])) for k, q in QT.items()])
terms = [mul(rr, rr), mul(pf, rr), tot([mul(x(A, B), mul(n[A], m[B])) for A in range(4) for B in range(4)]), tot([mul(dot(l[A], w), n[A]) for A in range(4)]),
         tot([mul(dot(l[A], v), m[A]) for A in range(4)]), tot([mul(Fv(a, b), mul(low(v)[a], low(w)[b])) for a in (0, 1) for b in (0, 1)])]
R = rels([Q(t) for t in terms]); S0 = lin(*[(R[0][i] * pow(R[0][0], P - 2, P), terms[i]) for i in R[0]])
check('own light action with flux is invariant for all eight charges and unique', len(R) == 1 and len(R[0]) == 6 and not Q(S0))
keep = lambda p, G: {k: c for k, c in p.items() if all(N[i][0] != 'e' or N[i][1:] in G for i in k[0])}
def extended(G):
    b = tot([S0] + [mul(keep(q, G), X('*', *k)) for k, q in QT.items()] + [lin((TW[i][5], mul({((), (C_,)): 1}, mul(X(*N[i]), X('*', *N[i]))))) for i in range(NF) if TW[i][5]])
    U = [{k: 1} for k in monos(8, 0, G) if sum(GH[i] < 0 for i in k[0] + k[1]) == 2 or CS in k[0]]; B = Bracket(b)
    t = [t for t in rels([B(u) for u in U] + [B(b)]) if len(U) in t][0]; c0 = pow(2 * t[len(U)], P - 2, P)
    S = lin((1, b), *[(c * c0, U[i]) for i, c in t.items() if i < len(U)]); assert not Bracket(S)(S); return Bracket(S)
af = lambda k: sum(GH[i] < 0 for i in k[0] + k[1])
G1 = {(0, 0)}; B1 = extended(G1)
allk = monos(12, 0, G1); f0 = [k for k in allk if af(k) == 0]; higher = [{k: 1} for k in allk if af(k)] + [mul({((), (C_,)): 1}, {k: 1}) for k in monos(12, -1, G1)]
# rotation-invariant polynomials by my own raising operators
def raise_ops():
    ops = []
    for g_ in range(4):
        act = {}
        for i in list(range(NF)) + FL:
            sp, lab = N[i][0], N[i][1:]; img = {}
            for s, t in enumerate({'w': 'a', 'v': 'a', 'm': 'U', 'n': 'U', 'x': 'LL', 'l': 'aL', 'F': 'aa'}[sp]):
                L = list(lab); c = 0
                if t == 'a' and g_ == 0 and L[s] == 1: L[s] = 0; c = 1
                if t == 'U' and g_ and L[s] == g_: L[s] -= 1; c = 1
                if t == 'L' and g_ and L[s] == g_ - 1: L[s] += 1; c = -1
                if c: img = lin((1, img), (c, x(*L) if sp == 'x' else Fv(*L) if sp == 'F' else X(sp, *L)))
            if img: act[i] = img
        ops.append(act)
    return ops
RA = raise_ops(); ap = lambda act, p: tot([mul(q, dd(p, i)) for i, q in act.items()])
Inv = [{f0[i]: c for i, c in t.items()} for t in rels([{(g_,) + k: c for g_, a in enumerate(RA) for k, c in ap(a, {q: 1}).items()} for q in f0])]
fields = lambda p: {k: c for k, c in p.items() if af(k) == 0}
Tim = span([fields(B1({k: 1})) for k in allk if af(k) == 1 and CS not in k[0]])
clo = dict(Tim)
for p in Inv: reduce_(clo, fields(B1(p)), {})
closed = len(Inv) - (len(clo) - len(Tim))
B0 = Bracket(S0); exl = [B0({k: 1}) for k in monos(12, -1, set()) if af(k) == 1]; Ex = span(exl)
exinv = len(Ex) + len(Inv) - len(span(exl + Inv))
check('weak invariance leaves exactly one class (own count: %d invariants, %d closed, %d exact)' % (len(Inv), closed, exinv), closed - exinv == 1)
check('r^3 is weakly closed and not a redefinition when flux is on', inside(Tim, fields(B1(r3))) and not inside(Ex, r3))
noF = lambda p: {k: c for k, c in p.items() if not set(k[0]) & set(FL)}
B00 = Bracket(noF(S0)); check('at zero flux r^3 IS a redefinition: the class exists only with flux', inside(span([B00({k: 1}) for k in monos(12, -1, set(), F=False) if af(k) == 1]), r3))
Hi = span([B1(p) for p in higher])
check('r^3 has no completion for ONE constant ghost, hence none for eight (%d unknowns)' % len(higher), not inside(Hi, B1(r3)))
check('control: 60 redefinition terms do have completions', all(inside(Hi, B1(p)) for p in exl[::max(1, len(exl) // 60)][:60]))
d0 = [rr, pf]; lo = [{k: 1} for k in monos(4, 0, G1) if af(k)] + [mul({((), (C_,)): 1}, {k: 1}) for k in monos(4, -1, G1)]; im = [B1(p) for p in lo]
check('no combination of r and chi^2 is closed by itself under one charge', len(span(im + [B1(p) for p in d0])) == len(span(im)) + 2)

# ================= Part 4 =================
print('--- Part 4: logarithms')
def dig(z):
    s = 0.
    while z < 8: s -= 1 / z; z += 1
    return s + math.log(z) - 1 / (2 * z) - 1 / (12 * z * z) + 1 / (120 * z ** 4) - 1 / (252 * z ** 6)
rx, rw = np.polynomial.legendre.leggauss(400); rx = 6 * (rx + 1) + 0; rw = 6 * rw                 # r on (0,12)
ux, uw = np.polynomial.legendre.leggauss(400); ux = 30 * (ux + 1); uw = 30 * uw
Eu = lambda f: float((uw * ux ** 2 / 2 * np.exp(-ux)) @ f(ux))                                      # chi^2 = sqrt(a) u/r, u~Gamma(3)
u1, ul = Eu(lambda u: u), Eu(lambda u: u * np.log(u)); l1 = Eu(np.log)
rad = lambda k, f: float((rw * rx ** (2 * k + 2) * np.exp(-rx ** 2)) @ f(rx))
den = lambda k: rad(k, lambda r: r)
La = lambda ap_, qp, lg, k: (ap_ * rad(k, lambda r: r * (lg + l1 - np.log(r))) + qp * rad(k, lambda r: ((lg) * u1 + ul - u1 * np.log(r)) / r)) / den(k)
ok = True
for ap_, qp in ((1, 0), (0, 1), (.7, -1.3)):
    for k in range(3): ok &= abs((La(ap_, qp, 2., k) - La(ap_, qp, 0., k)) / 2 - (ap_ + 3 * qp / (k + 1))) < 1e-6
check("(a' r + q' chi^2) log chi^2: coefficient of sqrt(g) log g is y_n(a' r + q' chi^2)/2, and two rows force a'=q'=0", ok)
yr = lambda k: (rad(k, lambda r: (ul - 2 * u1 * np.log(r)) / r)) / den(k) / 3                           # (1/3) chi^2 log(chi^2/(sqrt(a) r))
check('quadrature agrees with [psi(4)-psi(n+1)]/(n+1)', all(abs(yr(k) - (dig(4) - dig(k + 1)) / (k + 1)) < 1e-5 for k in range(3)))
A_ = 2 * (yr(0) / 2 - yr(1)); Q_ = -yr(0) - A_; res = A_ + Q_ / 3 + yr(2)
check('scale-invariant dressing chi^2 log(chi^2/(g wbar w)): no sqrt(g) log g, y_0=y_1=0, no |J|^3, yet y_2 = 1/6', abs(res - 1 / 6) < 1e-5, '%.6f' % res)
print('time %.1f s' % (time.time() - T0)); print('FAILED: %s' % BAD if BAD else 'all passed'); sys.exit(bool(BAD))
