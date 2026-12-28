"""Checks for REVIEW-BLIND.md (a fixed fraction of Bob's qubits). 27 December 2026.
AI-assisted, no specialist review. One core, under two minutes: python check_fraction.py

1 limit model: closed formula for the cubic strategy against matrices
2 four-factor trace with a J_y filter, exact finite N
3 limit model: thresholds c for l = 1,2,3,4 equal blocks (one-way, Gaussian side blocks)
4 limit model, l = 2: gain from optimising the side-block state (see-saw)
5 exact spins, l = 2 and 3: optimised one-way local measurements at small n
6 exact spins: the protocol of JOINT-BLIND Theorem 2 at growing N, against its limit
7 explicit lower bound c_l
8 Theorem 1: the uncertainty step and the sharp-line case
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import time
from functools import lru_cache
from math import comb, erf as merf, lgamma, log, exp, pi, sqrt
import numpy as np
from scipy.interpolate import RegularGridInterpolator as RGI
from scipy.special import erf, gammaln
from scipy.stats import qmc, norm

T0 = time.time()
BETA = (2 / pi) ** 1.5                      # 1 - r(S) <= BETA*S
KS = np.arange(1, 4001, 2)


def head(s): print(f"\n== {s}   [{time.time()-T0:.0f} s]", flush=True)


def fs(x, s):
    """sign(cos) smoothed by a Gaussian of deviation s (period 2 pi)."""
    x = np.mod(np.asarray(x, float), 2 * pi)
    if s < 1e-9: return np.sign(np.cos(x) + 1e-15)
    out = -np.ones_like(x)
    for m in range(-4, 6):
        c = 2 * pi * m
        out += erf((x - c + pi / 2) / (s * 2**.5)) - erf((x - c - pi / 2) / (s * 2**.5))
    return out


def tri(th): return 1 - 2 * np.abs(np.mod(th + pi, 2 * pi) - pi) / pi
def r(S): return (8 / pi**2 * np.exp(-S**2 * KS**2 / 2) / KS**2).sum()
def u(h, S): return (8 / pi**2 * np.exp(-S**2 * KS**2 / 2) / KS**2 * tri(KS * h)).sum()


def fourier(q, p):      # clock X, and Z = F diag F^dagger, with [X,Z] angle h = 2 pi p/q
    j = np.arange(q); return np.exp(2j * pi * np.outer(j, j) * pow(int(p), -1, q) / q) / q**.5


def tn(M): return np.abs(np.linalg.eigvalsh(M)).sum(-1)


# ---------------------------------------------------------------- 1
head("1 cubic strategy S = (9 r - u)/4: formula against clock-shift matrices, q = 101")
q = 101; g = 2 * pi * np.arange(q) / q
for p in (5, 20, 35, 50):
    F = fourier(q, p); h = 2 * pi * p / q; row = []
    for S in (0., .2):
        val = opt = 0
        for x0 in (.25, .75):
            for z0 in (.25, .75):
                o = 2 * pi / q
                A = np.diag(fs(g + x0 * o, 0)); B = (F * fs(g + z0 * o, 0)) @ F.conj().T
                a = np.diag(fs(g + x0 * o, S)); b = (F * fs(g + z0 * o, S)) @ F.conj().T
                Dp, Dm = [(3 * C / 4 - C @ C @ C / 16) for C in (A + B, A - B)]
                val += np.trace((a + b) @ Dp + (a - b) @ Dm).real / q / 4
                opt += (tn(a + b) + tn(a - b)) / q / 4
        row += [round((9 * r(S) - u(h, S)) / 4, 4), round(val, 4), round(opt, 4)]
    print(f"h={h:.3f}  S=0: formula {row[0]} matrix {row[1]} best {row[2]} | S=0.2: {row[3]} {row[4]} {row[5]}")
hh = np.linspace(2, pi, 400)
print("largest u(h,S) on 2<=h<=pi, S in {0,.1,.3,.6}:", round(max(u(x, S) for x in hh for S in (0, .1, .3, .6)), 4))

# ---------------------------------------------------------------- 2
head("2 tau( exp(i w J_y/sqrt N) U^k V^l U^h V^q ), exact, against exp(-(w -+ 2 H k l)^2/8)")
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1., -1.]).astype(complex)
rot = lambda s, a: np.cos(a / 2) * np.eye(2) + 1j * np.sin(a / 2) * s
H = 2.
for N in (10**3, 10**5, 10**7):
    t = sqrt(2 * H) * N**-.25; out = []
    for w, k, l, h, m in ((.7, 1, 1, -1, -1), (-.7, 1, 1, -1, -1), (.7, 1, 1, 1, -1), (.7, 1, 0, 1, 0)):
        M = rot(sy, w / N**.5) @ rot(sx, k * t) @ rot(sz, l * t) @ rot(sx, h * t) @ rot(sz, m * t)
        out.append(((np.trace(M) / 2)**N).real)
    print(N, np.round(out, 5))
print("limit", np.round([exp(-(.7 - 2 * H)**2 / 8), exp(-(.7 + 2 * H)**2 / 8), 0, 0], 5), "(first two may swap: sign convention)")

# ---------------------------------------------------------------- 3
head("3 limit model, best kept block, Gaussian side blocks, best squeezing: CHSH - 2")
sg = np.array([.003, .01, .02, .04, .07, .1, .14, .19, .25, .32, .4, .5, .62, .78, 1.0, 1.3, 1.7, 2.3, 3.2])
sf = np.geomspace(.003, 3.2, 60)
PP = [1, 2, 3, 4, 6, 8, 11, 15, 20, 27, 34, 42, 50]


def classical():        # commuting part 2 E max(|a|,|b|), done on a fine grid
    n = 1500; x = (np.arange(n) + .5) / n * pi / 2
    A = np.array([np.sort(np.abs(fs(x, s))) for s in sf]); C = np.zeros((60, 60))
    cs = np.concatenate([np.zeros((60, 1)), np.cumsum(A, 1)], 1)
    for i in range(60):
        for j in range(60):
            k = np.searchsorted(A[j], A[i]); C[i, j] = 2 * np.mean(A[i] * k / n + (cs[j, -1] - cs[j][k]) / n)
    return C


def excess():           # non-commuting excess over the commuting part, same grid points
    E = np.zeros((len(PP) + 1, len(sg), len(sg))); offs = (.125, .375)
    for ip, p in enumerate(PP):
        F = fourier(q, p)
        for o1 in offs:
            a = [fs(g + o1 * 2 * pi / q, s) for s in sg]
            for o2 in offs:
                if o1 > o2: continue
                b = [fs(g + o2 * 2 * pi / q, s) for s in sg]; B = [(F * y) @ F.conj().T for y in b]
                for i in range(len(sg)):
                    M = np.diag(a[i])
                    for j in range(len(sg) if o1 < o2 else i + 1):
                        e = (tn(M + B[j]) + tn(M - B[j])) / q - 2 * np.maximum(abs(a[i])[:, None], abs(b[j])[None]).mean()
                        E[ip + 1, i, j] += e / 4
                        if o1 < o2 or i != j: E[ip + 1, j, i] += e / 4
    return E


hg = 2 * pi * np.array([0] + PP) / q
Ei, Ci = RGI((hg, np.log(sg), np.log(sg)), excess()), RGI((np.log(sf), np.log(sf)), classical())
RR, kap = np.geomspace(.002, 500, 81), np.concatenate([[0], np.geomspace(3e-4, 14, 80)])


def star(nu):           # best value given (|hbar| of kept block, summed |hbar| of the rest)
    K_, R_ = np.meshgrid(kap, RR, indexing='ij'); lo, hi = np.log(.003), np.log(3.2)
    X = np.clip(.5 * np.log(K_ * R_ / 2 + nu**2 + 1e-12), lo, hi); Z = np.clip(.5 * np.log(K_ / 2 / R_ + nu**2 + 1e-12), lo, hi)
    c = Ci((X, Z)); return RGI((hg, kap), np.array([np.maximum((Ei((np.full(X.shape, h), X, Z)) + c).max(1), 2 * r(nu)) for h in hg]))


def value(l, H, c, m=14):
    S = star(c * l**.25 * sqrt(2 * H)); f = np.mod(np.abs(H * norm.ppf(qmc.Sobol(l, seed=1).random_base2(m))), 2 * pi)
    f = np.minimum(f, 2 * pi - f); tot = f.sum(1); best = np.full(len(f), -9.)
    for i in range(l): best = np.maximum(best, S(np.stack([np.minimum(f[:, i], hg[-1]), np.minimum(tot - f[:, i], 14)], 1)))
    return best.mean() - 2


Hs = (.2, .4, .6, .8, 1., 1.4, 2.)
for l, cs in ((1, (.05, .2, .28, .30)), (2, (0, .02, .05, .07, .08)), (3, (0, .003, .006, .008)), (4, (0, .0005, .001))):
    for c in cs:
        v = [value(l, H, c) for H in Hs]; i = int(np.argmax(v)); print(f"l={l} c={c:<7} best CHSH-2 = {v[i]:+.5f} at H={Hs[i]}")

# ---------------------------------------------------------------- 4
head("4 l = 2: optimised side-block state against its squeezed-like start (coarse grid; use the difference only)")


def sgn(M): w, v = np.linalg.eigh(M); return (v * np.sign(w)) @ v.conj().T, np.abs(w).sum()


def seesaw(q, p1, p2, nu, x0, z0):
    gg = 2 * pi * np.arange(q) / q; idx = (np.arange(q)[:, None] + np.arange(q)) % q
    FX, FZ = fs(gg + x0, nu)[idx], fs(gg + z0, nu)[idx]; F1, F2 = fourier(q, p1), fourier(q, p2)
    d = np.cos(gg); best = first = 2 * r(nu)
    for r_ in (.3, 1., 3.):
        psi = np.linalg.eigh(np.diag(d / r_) + (F2 * d * r_) @ F2.conj().T)[1][:, -1]
        for it in range(20):
            A = np.diag(FX @ np.abs(psi)**2); B = (F1 * (FZ @ np.abs(F2.conj().T @ psi)**2)) @ F1.conj().T
            (s1, v1), (s2, v2) = sgn(A + B), sgn(A - B); val = (v1 + v2) / q
            if it == 0: first = max(first, val)
            mx = FX.T @ np.real(np.diag(s1 + s2)) / q
            mz = FZ.T @ np.real(np.einsum('ij,ij->j', F1.conj(), (s1 - s2) @ F1)) / q
            w, v = np.linalg.eigh(np.diag(mx) + (F2 * mz) @ F2.conj().T); best = max(best, val)
            if w[-1] - val < 1e-6: break
            psi = v[:, -1]
    return best, first


qq = 31; n = (qq + 1) // 2; nu = .09; tb = np.zeros((n, n, 2)); tb[0] = 0
for p1 in range(1, n):
    for p2 in range(1, n): tb[p1, p2] = seesaw(qq, p1, p2, nu, pi / qq, pi / qq / 2)
tb = np.maximum(tb, tb.transpose(1, 0, 2))
for H in (.4, .6, 1., 1.4):
    hh = 2 * pi * np.arange(qq) / qq; w = sum(np.exp(-(hh + 2 * pi * m)**2 / 2 / H**2) for m in range(-6, 7)); w /= w.sum()
    W = w[:n].copy(); W[1:] *= 2; d = np.einsum('i,j,ij->', W, W, tb[..., 0] - tb[..., 1])
    print(f"H={H} c={nu/2**.25/sqrt(2*H):.3f}: optimised minus start = {d:.4f}")

# ---------------------------------------------------------------- 5
head("5 exact spins, one-way local measurements (sum over spin sectors, POVMs by see-saw)")
rng = np.random.default_rng(0)


def spin(d):
    j = (d - 1) / 2; m = np.arange(d) - j; s = np.sqrt(np.maximum(j * (j + 1) - m[:-1] * m[1:], 0))
    return m, np.linalg.eigh((np.diag(s, 1) + np.diag(s, -1)) / 2)[1]


def law(N): return [(N - 2 * k + 1, (comb(N, k) - (comb(N, k - 1) if k else 0)) * (N - 2 * k + 1) / 2**N) for k in range(N // 2 + 1)]


def tens(ds, f, n, sgn_):
    s = [spin(d) for d in ds]; m = s[0][0]; V = s[0][1]
    for mm, v in s[1:]: m = (m[:, None] + mm[None]).ravel(); V = np.kron(V, v)
    fx = f[np.rint(m + n / 2).astype(int)]; return ((V * fx) @ V.T + sgn_ * np.diag(fx)).reshape(tuple(ds) * 2)


def povm(Y):
    w, v = np.linalg.eigh(np.einsum('...wa,...wb->...ab', Y, Y.conj()))
    return np.einsum('...ai,...i,...bi,...wb->...wa', v, 1 / np.sqrt(np.maximum(w, 1e-14)), v.conj(), Y, optimize=True)


def rnd(s): return povm(rng.normal(size=s) + 1j * rng.normal(size=s))


def three(N0, N, f, iters=50, K=2, check=False):
    """Blocks: last (N0 qubits), middle (N), first (N); N=0 for 'first' gives two blocks."""
    N1, N2, N3 = N0, N[0], N[1]; n = N1 + N2 + N3; tot = 0; full = 0
    for sg_ in (1, -1):
        for d3, w3 in law(N3):
            Ts = {(d1, d2): tens((d1, d2, d3), f, n, sg_) for d1, _ in law(N1) for d2, _ in law(N2)}
            n3 = K * d3 if d3 > 1 else 1; Z3 = rnd((n3, d3)); Z2 = {d2: rnd((n3, K * d2, d2)) for d2, _ in law(N2)}; last = -9
            for it in range(iters):
                val = 0; M3 = np.zeros((n3, d3, d3), complex); new = {}; eff = 0
                for d2, w2 in law(N2):
                    M2 = np.zeros((n3, K * d2, d2, d2), complex)
                    for d1, w1 in law(N1):
                        T = Ts[d1, d2]; R3 = np.einsum('abcdef,wc,wf->wabde', T, Z3.conj(), Z3, optimize=True)
                        R = np.einsum('wabde,wvb,wve->wvad', R3, Z2[d2].conj(), Z2[d2], optimize=True)
                        e, v = np.linalg.eigh(R); val += w1 * w2 * np.abs(e).sum() / (d1 * d2 * d3)
                        D = np.einsum('wvai,wvi,wvci->wvac', v, np.sign(e), v.conj(), optimize=True)
                        M2 += w1 / d1 * np.einsum('wabde,wvda->wvbe', R3, D, optimize=True)
                        Q = np.einsum('wvda,wvb,wve->wdaeb', D, Z2[d2].conj(), Z2[d2], optimize=True)
                        M3 += w1 * w2 / (d1 * d2) * np.einsum('abcdef,wdaeb->wcf', T, Q, optimize=True)
                        if check:   # Bob's full observable, rebuilt from product effects
                            O = np.einsum('wvda,wve,wvb,wf,wc->defabc', D, Z2[d2], Z2[d2].conj(), Z3, Z3.conj(), optimize=True)
                            m_ = d1 * d2 * d3; O = O.reshape(m_, m_); I_ = np.einsum('wve,wvb,wf,wc->efbc', Z2[d2], Z2[d2].conj(), Z3, Z3.conj(), optimize=True).reshape(d2 * d3, -1)
                            assert np.abs(I_ - np.eye(d2 * d3)).max() < 1e-9 and np.abs(np.linalg.eigvalsh(O)).max() < 1 + 1e-9
                            eff += w1 * w2 * np.trace(T.reshape(m_, m_) @ O).real / m_
                    sc = np.maximum((np.abs(Z3)**2).sum(1), 1e-14)
                    new[d2] = povm(np.einsum('wvbe,wve->wvb', M2 / sc[:, None, None, None] + 2 * np.eye(d2), Z2[d2]))
                if val - last < 1e-6 and it > 8: break
                last = val; Z2 = new; Z3 = povm(np.einsum('wbd,wd->wb', M3 + 2 * np.eye(d3), Z3))
            tot += w3 * val; full += w3 * eff
    return (tot, full) if check else tot


sig = lambda n: np.sign(np.arange(n + 1) - n / 2 + 1e-9)
print("l=2, one qubit each, Alice's answer -1 only for 'both down': CHSH", np.round(three(1, (1, 0), np.array([-1., 1, 1]), check=True), 5), "(see-saw, rebuilt from effects)")
print("l=3, one qubit each, Alice returns the sign of the count: CHSH", np.round(three(1, (1, 1), sig(3), check=True), 5), " 7/(2 sqrt 2) =", round(7 / 8**.5, 5))
for N in (2, 3): print(f"l=3, blocks of {N}, sign of the count (tie to +): CHSH", round(three(N, (N, N), sig(3 * N)), 4))
print("l=2 with the periodic test sign cos(t J), Alice's noise s = c n^(1/4):")
for n in (4, 6, 8, 12):
    for c in (0, .05):
        v = [(three(n // 2, (n // 2, 0), fs(sqrt(2 * H) * (n / 2)**-.25 * (np.arange(n + 1) - n / 2) + 1e-9, sqrt(2 * H) * 2**.25 * c), iters=40), H) for H in (.6, 1., 1.5, 2.2)]
        print(f"  n={n} c={c}: CHSH {max(v)[0]:.4f} at H={max(v)[1]}")

# ---------------------------------------------------------------- 6
head("6 exact spins: filter / fail / pass protocol of Theorem 2 (l = 2), smooth J_y filter")


@lru_cache(maxsize=500)
def axes(j):
    m, vx = spin(2 * j + 1); return m, vx, ((-1j)**(m - m[0]))[:, None] * vx


def g1(k, a, b): w = np.clip((np.abs(k) - a) / (b - a), 0, 1); return np.cos(pi / 2 * w * w * (3 - 2 * w))


def protocol(N, H, c, a, b, sx_, np_, nf, seed=1):
    rg = np.random.default_rng(seed); t = sqrt(2 * H) * N**-.25; nu = sqrt(2 * H) * 2**.25 * c
    J = np.arange(N // 2 + 1); lc = lambda k: gammaln(N + 1) - gammaln(k + 1) - gammaln(N - k + 1)
    pj = np.exp(lc(N / 2 - J) + np.log((2 * J + 1.)**2 / (N / 2 + J + 1)) - N * log(2)); pj /= pj.sum()
    P = sum(p * np.mean(g1(t * t * np.arange(-j, j + 1), a, b)**2) for j, p in zip(J, pj) if p > 1e-14)

    def one(ok):
        while True:
            j = int(rg.choice(J, p=pj)); i = rg.integers(2 * j + 1)
            if (rg.random() < g1(t * t * (i - j), a, b)**2) == ok: break
        m, vx, vy = axes(j); ax = vx.T @ vy[:, i]; p = np.abs(ax)**2; k = rg.choice(len(m), p=p / p.sum())
        if ok:
            s = sx_ / t; K = np.exp(-(m - m[k] - s * rg.normal())**2 / 4 / s**2); p = np.abs(vx @ (K * ax))**2
            phi = vx @ (K * vx[rg.choice(len(m), p=p / p.sum())])
        else: phi = vx[:, k]
        G = g1(t * t * m, a, b); phi = vy @ ((G if ok else np.sqrt(np.clip(1 - G * G, 0, 1))) * (vy.conj().T @ phi)); phi /= np.linalg.norm(phi)
        m1, v, _ = axes(int(rg.choice(J, p=pj))); F = fs(t * (m1[:, None] + m[None]), nu); A = F @ np.abs(vx.T @ phi)**2
        if not ok: return 2 * np.abs(A).mean()
        A = (v * A) @ v.T; B = np.diag(F @ np.abs(phi)**2); return (tn(A + B) + tn(A - B)) / len(m1)
    x, y = np.array([one(True) for _ in range(np_)]), np.array([one(False) for _ in range(nf)])
    return P, x.mean(), y.mean(), P * x.mean() + (1 - P) * y.mean(), np.hypot(P * x.std() / np_**.5, (1 - P) * y.std() / nf**.5)


H, c, a, b, s_ = 1.4, .005, .8 / 3, .8, .5 * sqrt(.4); rows = []
for N, m1, m2 in ((100, 1500, 1500), (400, 1500, 1500), (1600, 1200, 1200), (6400, 500, 1200)):
    v = protocol(N, H, c, a, b, s_, m1, m2); rows.append((N**-.25, v[3], v[4]))
    print(f"N={N}: P(pass)={v[0]:.3f} pass {v[1]:.3f} fail {v[2]:.3f} CHSH {v[3]:.3f}({v[4]:.3f})")
rg = np.random.default_rng(5); nu = sqrt(2 * H) * 2**.25 * c; v = []
while len(v) < 1500:
    y = H * rg.normal()
    if rg.random() < g1(y, a, b)**2:
        p = max(1, int(round((abs(H * rg.normal()) % (2 * pi)) * 61 / 2 / pi)) % 61); F = fourier(61, p); gg = 2 * pi * (np.arange(61) + rg.random()) / 61
        A = np.diag(fs(gg, np.hypot(s_, nu))); B = (F * fs(gg + rg.random(), np.hypot(y / 2 / s_, nu))) @ F.conj().T; v.append((tn(A + B) + tn(A - B)) / 61)
x = np.linspace(-8, 8, 20001); P = (np.exp(-x * x / 2) * g1(H * x, a, b)**2).sum() / np.exp(-x * x / 2).sum()
print(f"limit: P(pass)={P:.3f} pass {np.mean(v):.3f}({np.std(v)/1500**.5:.3f}) fail {2*r(nu):.3f} CHSH {P*np.mean(v)+(1-P)*2*r(nu):.4f}({P*np.std(v)/1500**.5:.4f})")
X = np.array(rows); co = np.polyfit(X[1:, 0], X[1:, 1], 1, w=1 / X[1:, 2]); print(f"straight line in N^(-1/4) through the last three: intercept {co[1]:.3f}, slope {co[0]:.2f}")

# ---------------------------------------------------------------- 7
head("7 explicit violation for s <= c_l n^(1/4) (REVIEW-BLIND, Theorem 2')")


def lnerfc_gap(a, b):   # ln P(a<=|g|<=b)
    x = np.linspace(a, b, 20001); y = -x * x / 2; m = y.max(); return m + log(np.trapezoid(np.exp(y - m), x) * sqrt(2 / pi))


for l in (2, 3, 4, 5, 8, 16, 64, 256, 1024):
    best = (-1e99,)
    for f in (.8, .9, 1, 1.15, 1.3, 1.5, 1.8, 2.2):
        H = 2 / sqrt(l) * f; tail = lnerfc_gap(2 / H, (2 * pi - 2) / H)
        for x in np.arange(.02, .2175, .0025):
            a = 2 * x * x / H; gain = .25 - 2.25 * BETA * x
            lp = log(l) + tail + (l - 1) * (.5 * log(2 / pi) + log(a)) - lgamma(l) - a * a / 2
            best = max(best, (lp + log(gain / 2.25 / BETA / 2) - .25 * log(l) - .5 * log(2 * H), H, 2 * x * x, lp, gain))
    simple = -.5 * l * log(l) - 6 * l
    print(f"l={l}: ln c_l = {best[0]:.2f} (H={best[1]:.2f}, k0={best[2]:.3f}), ln gap = {best[3]+log(best[4]/2):.2f}; simple bound {simple:.2f}; (ln c_l + l ln l/2)/l = {(best[0]+.5*l*log(l))/l:.2f}")

# ---------------------------------------------------------------- 8
head("8 Theorem 1: |omega| <= 2 pi sqrt(d d') when both costs <= 1/4; negative mass of squeezed blocks")
D = 60; am = np.diag(np.sqrt(np.arange(1., D)), 1); Xo, Zo = (am + am.T) / 2**.5, (am - am.T) / (1j * 2**.5); worst = 0; cnt = 0
for _ in range(400):
    k = rng.integers(1, 6); psi = np.zeros(D, complex); psi[:k] = rng.normal(size=k) + 1j * rng.normal(size=k); psi /= np.linalg.norm(psi)
    th = rng.normal(size=(2, 2)) * rng.uniform(.05, .6); ds = []
    for w in th:
        e, v = np.linalg.eigh(w[0] * Xo + w[1] * Zo); ds.append(1 - abs((np.abs(v.conj().T @ psi)**2 * np.exp(1j * e)).sum())**2)
    if max(ds) <= .25: cnt += 1; worst = max(worst, abs(np.linalg.det(th)) / (2 * pi * sqrt(ds[0] * ds[1])))
print(f"{cnt} random cases, largest ratio of the two sides {worst:.3f} (must stay below 1)")
M = 512; ax_ = (np.arange(M) - M // 2)
for c in (.1,):
    for m_, L in ((1, lambda x: 1 - x), (3, lambda x: 1 - 3 * x + 1.5 * x * x - x**3 / 6)):
        row = []
        for l in (1, 2, 3, 4, 8, 16):
            best = 0
            for s in (1, 2, 4, 8, 16, 32):      # all blocks squeezed the same way; |hbar_i| = 1/sqrt l
                R = 9 * l**-.25; xi = ax_ * 2 * R / M; A, B = np.meshgrid(xi, xi, indexing='ij'); z = (A * A + B * B) / 2 / sqrt(l)
                f = (L(z) * np.exp(-z / 2))**l * np.exp(-c * c / 2 * (A * A / s**2 + B * B * s**2))
                W = np.fft.fft2(np.fft.ifftshift(f)).real; W /= W.sum(); best = max(best, -W[W < 0].sum())
            row.append(round(best, 4))
        print(f"c={c}, Fock {m_}, l=1,2,3,4,8,16: largest negative mass over squeezing 1..32 =", row)
print(f"\ntotal {time.time()-T0:.0f} s")
