"""Numerical checks for ERRORS.md. numpy/scipy only, one core, under two minutes."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from functools import reduce
from scipy.special import gammaln, xlogy
from scipy.stats import binom, norm
from scipy.optimize import brentq

SX = np.array([[0, 1], [1, 0]], float); SZ = np.diag([1.0, -1.0]); I2 = np.eye(2)
rng = np.random.default_rng(1)
OK = True
def check(name, cond, info=""):
    global OK
    OK &= bool(cond)
    print(("PASS " if cond else "FAIL ") + name, info)

# ---------- helpers ----------
def pj(n):
    """Law of total spin in the maximally mixed state: list of (2j, prob)."""
    tj = np.arange(n % 2, n + 1, 2); k = (n + tj) // 2
    logp = gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1) - n * np.log(2)
    return tj, (tj + 1.0) ** 2 / (n / 2 + tj / 2 + 1) * np.exp(logp)

def spin(tj):
    j = tj / 2; m = j - np.arange(tj + 1)
    c = 0.5 * np.sqrt(np.maximum(j * (j + 1) - m[:-1] * m[1:], 0))
    return m, np.diag(c, 1) + np.diag(c, -1)

def flip_channel(n, e):
    """W[k,l]: k true pluses become l reported pluses when each of n readouts flips w.p. e."""
    W = np.zeros((n + 1, n + 1)); r = np.arange(n + 1)
    for k in r:
        W[k] = np.convolve(binom.pmf(np.arange(k + 1), k, 1 - e),
                           binom.pmf(np.arange(n - k + 1), n - k, e))
    return W

def chsh_best_bob(n, fx, fz):
    """sum over spin sectors of tau|A+B|+tau|A-B|, A=fx(J_x), B=fz(J_z) given on plus counts."""
    tj, p = pj(n); S = 0
    for t, q in zip(tj, p):
        if q < 1e-13: continue
        m, Jx = spin(t); idx = np.rint(m + n / 2).astype(int)
        w, V = np.linalg.eigh(Jx); ix = np.rint(w + n / 2).astype(int)
        A = (V * fx[ix]) @ V.T; B = np.diag(fz[idx])
        S += q / (t + 1) * (np.abs(np.linalg.eigvalsh(A + B)).sum() + np.abs(np.linalg.eigvalsh(A - B)).sum())
    return S

def wave(n, t, s=0.0):
    m = np.arange(n + 1) - n / 2
    f = lambda u: np.where(np.cos(u) >= 0, 1.0, -1.0)
    if s == 0: return f(t * m)
    x, w = np.polynomial.hermite_e.hermegauss(101); w = w / w.sum()
    return f(t * (m[:, None] + s * x)) @ w

# ---------- 1. brute force on the full tensor product against the spin-sector formula ----------
def brute(n, t, px, pz):
    def coll(P): return sum(reduce(np.kron, [P if i == k else I2 for i in range(n)]) for k in range(n)) / 2
    def shrink(M, P, lam):           # keep I and P components, P damped by lam, on each qubit
        T = M.reshape([2] * (2 * n))
        for k in range(n):
            Mk = np.moveaxis(T, (k, n + k), (0, 1))
            c0 = np.einsum("aa...->...", Mk) / 2; c1 = np.einsum("ab,ba...->...", P, Mk) / 2
            Mk = np.multiply.outer(I2, c0) + lam * np.multiply.outer(P, c1)
            T = np.moveaxis(Mk, (0, 1), (k, n + k))
        return T.reshape(2 ** n, 2 ** n)
    def f(J):
        w, V = np.linalg.eigh(J); m = np.rint(2 * w) / 2
        return (V * np.where(np.cos(t * m) >= 0, 1.0, -1.0)) @ V.T
    A = shrink(f(coll(SX)), SX, 1 - px); B = shrink(f(coll(SZ)), SZ, 1 - pz)
    return (np.abs(np.linalg.eigvalsh(A + B)).sum() + np.abs(np.linalg.eigvalsh(A - B)).sum()) / 2 ** n

err = 0
for n in (3, 4, 5, 6):
    for px, pz in ((0, 0), (0.1, 0.1), (0.3, 0), (0.2, 0.05)):
        t = 1.3; f = wave(n, t)
        a = brute(n, t, px, pz); b = chsh_best_bob(n, flip_channel(n, px / 2) @ f, flip_channel(n, pz / 2) @ f)
        err = max(err, abs(a - b))
check("1 full 2^n matrices agree with spin-sector formula", err < 1e-9, f"max diff {err:.1e}")

# ---------- 2. noisy four-factor trace: product formula, Monte Carlo, limit ----------
n, lam, k, l = 10 ** 6, 0.4, 1, 1; t = 2 * n ** -0.25; p = lam / np.sqrt(n)
c, s2 = np.cos(k * t / 2), 2 * np.sin(k * t / 2) ** 2 * np.sin(l * t / 2) ** 2
prod = ((1 - p) * (1 - s2) + p * c ** 2) ** n
M = rng.binomial(n, p, 200000); mc = np.mean((1 - s2) ** (n - M) * c ** (2 * M))
lim = np.exp(-2 * k * k * l * l - lam * k * k)
check("2 trace factor: product, Monte Carlo, limit", abs(prod - mc) < 1e-3 and abs(prod - lim) < 5e-3, f"{prod:.5f} {mc:.5f} {lim:.5f}")

def S_limit(theta, tau=2.0, K=4001):
    """limit CHSH of the cubic-observable test, theta = total phase-noise variance."""
    kk = np.arange(1, K, 2); w = 8 / np.pi ** 2 / kk ** 2          # both signs of k
    r = np.sum(w * np.exp(-theta * kk ** 2 / 2))
    kk = kk[:200]; w = w[:200]
    u = np.sum(np.outer(w * np.exp(-theta * kk ** 2 / 2), w) * np.exp(-np.outer(kk ** 2, kk ** 2) * tau ** 4 / 8))
    return (9 * r - u) / 4
print("   limiting CHSH, cubic Bob, by theta:", {th: round(S_limit(th), 4) for th in (0, .01, .02, .04, .06)})
thc = brentq(lambda th: S_limit(th) - 2, 1e-4, 0.5); print(f"   cubic Bob, tau=2: S>2 for theta<{thc:.4f}, i.e. p sqrt(n) < {thc/2:.4f} at s=0")
check("2b S_limit(0.01)>2.10", S_limit(0.01) > 2.10)

# ---------- 3. best Bob, exact finite n: scaling variable is p sqrt(n) ----------
print("   exact CHSH, best Bob, square-wave Alice, s=0; rows p*sqrt(n)=lam")
# phase pi/2 and the periods below came from a scan of alpha (steps 0.05 to 0.1) and of phases 0, pi/2, pi
BEST = {0: (2.8, 3.3, 3.9), .05: (1.9, 2.25, 2.0), .1: (1.9, 1.6, 1.6), .15: (1.3, 1.2, 1.2), .2: (.2, .2, .05), .5: (.2, .2, .05)}
def tuned(n, lam, al):
    f = np.where(np.cos(al * n ** -.25 * (np.arange(n + 1) - n / 2) + np.pi / 2 + 1e-9) >= 0, 1., -1.)
    g = flip_channel(n, lam / np.sqrt(n) / 2) @ f
    return chsh_best_bob(n, g, g)
tab = {}
for lam, als in BEST.items():
    tab[lam] = [tuned(n, lam, al) for n, al in zip((51, 101, 201), als)]
    print(f"   lam={lam:<5}", " ".join(f"{x:.5f}" for x in tab[lam]))
check("3 violation survives at lam<=0.15, gone for these rules at lam=0.5", min(tab[.15]) > 2.02 and max(tab[.5]) < 2)
fixed = [chsh_best_bob(n, W @ wave(n, 2 * n ** -.25), W @ wave(n, 2 * n ** -.25))
         for n in (51, 101, 201, 401) for W in [flip_channel(n, .01)]]
print("   fixed p=0.02, n=51..401:", np.round(fixed, 4))

# ---------- 4. exact simulator cost, M heralded replacements, s=0 ----------
def H(p): return -xlogy(p, p).sum() / np.log(2)
def cost(n, M):
    """E_j I(X;X+B_M | z) with X~Bin(2j,q), q uniform.  Also direct KL of joint law with data (m,y)."""
    tj, p = pj(n - M); b = binom.pmf(np.arange(M + 1), M, .5); hb = H(b)
    z, w = np.polynomial.legendre.leggauss(40); I = D = 0
    for t, q in zip(tj, p):
        if q < 1e-10: continue
        X = np.array([binom.pmf(np.arange(t + 1), t, (1 + zz) / 2) for zz in z])
        Y = np.array([np.convolve(x, b) for x in X])
        I += q * np.sum(w / 2 * np.array([H(y) - hb for y in Y]))
        loc = np.einsum("z,zm,zy->my", w / 2, X, Y)
        true = np.zeros_like(loc)
        for m in range(t + 1): true[m, m:m + M + 1] = b / (t + 1)
        g = true > 0
        D += q * np.sum(true[g] * np.log2(true[g] / loc[g]))
    return I, D, 2 * np.sum(p * tj / 2) / (M + 1)
good = True
for n, M in ((60, 5), (60, 20), (150, 12), (150, 60)):
    I, D, B = cost(n, M); good &= D <= I + 1e-9 <= B + 2e-9
    print(f"   n={n} M={M}: exact KL {D:.4f} <= information {I:.4f} <= 2Ej/(M+1) {B:.4f} bits")
check("4 simulator cost ordering", good)

# ---------- 5. ingredients of the two-axis theorem ----------
good = True; worst = 0
for M in range(1, 400):
    b = binom.pmf(np.arange(M + 1), M, .5); y = np.arange(M + 1) - M / 2; v = M / 4
    BC = np.sqrt(b[1:] * b[:-1]).sum(); good &= 1 - BC <= 1 / (M + 1) + 1e-12
    yy = np.arange(-10 * M - 20, 11 * M + 21) - M / 2; lnZ = np.log(np.exp(-yy ** 2 / 2 / v).sum())
    kl = np.sum(b * np.log(b.clip(1e-300)) * (b > 0)) + .5 + lnZ; worst = max(worst, kl * M)
check("5 1-BC<=1/(M+1), KL(Bin||lattice Gaussian)<=0.6/M", good and worst <= .6, f"worst M*KL={worst:.3f}")

def two_axis(n, Mx, Mz):
    """Full 2^n check: measured-in-joint-basis quantum KL for the z question, sets Rx, Rz disjoint-random."""
    Z = [reduce(np.kron, [SZ if i == k else I2 for i in range(n)]) / 2 for k in range(n)]
    X = [reduce(np.kron, [SX if i == k else I2 for i in range(n)]) / 2 for k in range(n)]
    Rx, Rz = set(rng.choice(n, Mx, False)), set(rng.choice(n, Mz, False))
    Jx = sum(X[i] for i in range(n) if i not in Rx); Jz = sum(Z[i] for i in range(n) if i not in Rz)
    bx = binom.pmf(np.arange(Mx + 1), Mx, .5); ac = np.correlate(np.sqrt(bx), np.sqrt(bx), "full")
    w, V = np.linalg.eigh(Jx); d = np.rint(w[:, None] - w[None]).astype(int)
    C = np.where(abs(d) <= Mx, ac[np.clip(d + Mx, 0, 2 * Mx)], 0)
    v = Mz / 4; ys = np.arange(-25, 26) + ((n - Mz) + Mz) % 2 / 2; y0 = np.arange(-40, 41) + Mz % 2 / 2
    Zg = np.exp(-y0 ** 2 / 2 / v).sum(); jz = np.diag(Jz); D = 0
    for y in ys:
        e = binom.pmf(np.rint(y - jz + Mz / 2), Mz, .5)
        if e.max() < 1e-15: continue
        g = np.exp(-(y - jz) ** 2 / 2 / v) / Zg
        L = V @ (C * (V.T @ np.diag(g) @ V)) @ V.T
        lw, lV = np.linalg.eigh(L)
        D += (xlogy(e, e).sum() - np.einsum("i,ij,j->", e, lV ** 2, np.log(np.maximum(lw, 1e-300)))) / 2 ** n
    return D, .6 / Mz + n / Mz / (Mx + 1)
good = True
for a in ((4, 1, 2), (5, 2, 2), (6, 2, 3), (6, 4, 4), (7, 5, 5)):
    D, B = two_axis(*a); good &= 0 <= D <= B; print(f"   n,Mx,Mz={a}: quantum KL {D:.4f} <= bound {B:.4f} nats")
check("5b two-axis simulator bound", good)

# ---------- 6. dephasing along z, perfect counter: parity on z, sign on x ----------
print("   z-dephasing fraction eta, best Bob: exact n=51,201; limit 2E sqrt(1+g^2)")
x, w = np.polynomial.hermite_e.hermegauss(101); w = w / w.sum(); good = True
for eta in (0, .11, .3, .6, .9):
    out = []
    for n in (51, 201):
        k = np.arange(n + 1); par = np.where((n - k) % 2 == 0, 1., -1.); sg = np.where(k > n / 2, 1., -1.)
        out.append(chsh_best_bob(n, flip_channel(n, eta / 2) @ sg, par))
    r = 1 - eta; g = 2 * norm.cdf(x * r / np.sqrt(1 - r * r)) - 1 if eta else np.ones_like(x)
    L = 2 * np.sum(w * np.sqrt(1 + g ** 2)); good &= abs(out[1] - L) < .02 and L > 2
    print(f"   eta={eta:<4} {out[0]:.4f} {out[1]:.4f} limit {L:.4f}")
check("6 z-dephasing violation at every eta<1", good)

def kappa(s, m, n=None):
    """mean parity of count m + noise after rounding; clipped to [-n/2,n/2] if n is given."""
    k = np.arange(-60, 61); pr = norm.cdf((k + .5) / s) - norm.cdf((k - .5) / s)
    out = m + k if n is None else np.clip(m + k, -n / 2, n / 2)
    return np.sum(pr * (-1.) ** np.rint(out - m))
u = [kappa(.3, m) for m in np.arange(6) - 2.5]; cl = [kappa(.3, m, 5) for m in np.arange(6) - 2.5]
check("6b unbounded rounding gives a constant factor, clipping does not", np.ptp(u) < 1e-12 and np.ptp(cl) > .05, f"{u[0]:.3f}; clipped {cl[0]:.3f} at ends, {cl[2]:.3f} inside")

# ---------- 6c. any unital noise: the count is a flipped count along a' (Theorem 1a) ----------
n = 4; PA = [SX.astype(complex), np.array([[0, -1j], [1j, 0]]), SZ.astype(complex)]
T = np.linalg.qr(rng.normal(size=(3, 3)))[0] @ np.diag([.6, .4, .3]) @ np.linalg.qr(rng.normal(size=(3, 3)))[0]
pp = 1 - .6; a = rng.normal(size=3); a /= np.linalg.norm(a); b = T.T @ a; la = np.linalg.norm(b); b = b / la
O = lambda v: sum(x * P for x, P in zip(v, PA))
ef = [(I2 - la * O(b)) / 2, (I2 + la * O(b)) / 2]; sh = [(I2 - O(b)) / 2, (I2 + O(b)) / 2]
def counts(e):
    E = [0] * (n + 1)
    for w in range(2 ** n):
        bits = [(w >> i) & 1 for i in range(n)]; E[sum(bits)] = E[sum(bits)] + reduce(np.kron, [e[x] for x in bits])
    return np.array(E)
W = flip_channel(n, pp / 2) @ flip_channel(n, (1 - la / (1 - pp)) / 2)
check("6c general unital noise = depolarising then a flip of the total", abs(counts(ef) - np.einsum("ky,kab->yab", W, counts(sh))).max() < 1e-12)

# ---------- 7. loss ----------
def loss_channel(n, l):
    """true plus count k -> (surviving plus) - (surviving minus), index shifted by n."""
    W = np.zeros((n + 1, 2 * n + 1))
    for k in range(n + 1):
        W[k] = np.convolve(binom.pmf(np.arange(n + 1), k, 1 - l), binom.pmf(np.arange(n + 1), n - k, 1 - l)[::-1])
    return W
print("   Alice loss, Bob not told, difference counter; l*sqrt(n)=lam")
for lam in (0.04, .1, 1.):
    r = []
    for n in (51, 201):
        W = loss_channel(n, lam / np.sqrt(n)); y = (np.arange(2 * n + 1) - n) / 2
        f = W @ np.where(np.cos(2 * n ** -.25 * y) >= 0, 1., -1.); r.append(chsh_best_bob(n, f, f))
    print(f"   lam={lam:<5}", np.round(r, 4))
r = []
for n in (100, 101, 102, 103):    # told Bob: n surviving pairs, arbitrary phase offset
    m = np.arange(n + 1) - n / 2; t = 2 * n ** -.25
    r += [chsh_best_bob(n, *[np.where(np.cos(t * m + a) >= 0, 1., -1.)] * 2) for a in (0, .4, .9, 1.5)]
check("7 heralded loss: violation for every known offset", min(r) > 2.05, f"min {min(r):.4f}")
good = True
for h in (5, 20, 80):
    for l in (.05, .3, .8):
        q = binom.pmf(np.arange(h + 1), h, 1 - l); T = np.convolve(q, q[::-1]); T = T / T.sum()
        a = np.r_[T, 0, 0]; b = np.r_[0, 0, T]; mm = (a + b) / 2; good &= H(mm) - H(T) <= 2 / ((h + 1) * l * (1 - l)) + 1e-12
check("7b loss information step", good)
# ---------- 7c. the million-pair table ----------
n = 1e6
two = brentq(lambda p: .5 / np.log(2) * (1.2 / n / p + 2 / n / p ** 2 + np.exp(n * np.log1p(-p)) * np.log(n + 1)) - .01, 1e-3, .9)
print(f"   n=10^6 bad pairs: Theorem 3(a) {.005*np.sqrt(n):.0f}; K<0.01 bit above {two*n:.0f} (two axes), {np.sqrt(3)/.01*np.sqrt(n):.0f} (all axes)")

# ---------- 8. operator-Jensen lemma with the z-then-coherent parent (dephasing theorem, all axes) ----------
def parent_test(tj, delta, v, th):
    m, Jx = spin(tj); Jz = np.diag(m); j = tj / 2; d = tj + 1
    xg, xw = np.polynomial.hermite_e.hermegauss(60); xw = xw / xw.sum()
    c, cw = np.polynomial.legendre.leggauss(16); ph = 2 * np.pi * np.arange(24) / 24
    k = np.arange(d); lb = .5 * (gammaln(tj + 1) - gammaln(k + 1) - gammaln(tj - k + 1))
    Js = np.cos(th) * Jz + np.sin(th) * Jx
    w, V = np.linalg.eigh(Js); ys = np.linspace(-j - 9 * np.sqrt(v), j + 9 * np.sqrt(v), 241); dy = ys[1] - ys[0]
    g = lambda u: np.exp(-u ** 2 / 2 / v) / np.sqrt(2 * np.pi * v)
    sig = np.zeros((len(ys), d, d), complex); tot = np.zeros((d, d), complex)
    span = np.arange(-j - 7 * delta, j + 7 * delta + 1e-9, delta / 3)
    for x in span:                                   # outcome of the unsharp J_z measurement
        K = np.sqrt(np.exp(-(x - m) ** 2 / 2 / delta ** 2) / np.sqrt(2 * np.pi) / delta * delta / 3)
        for cc, ww in zip(c, cw):
            for f in ph:
                vec = K * np.exp(lb + (tj - k) * np.log(np.sqrt((1 + cc) / 2)) + k * np.log(np.sqrt((1 - cc) / 2)) + 1j * k * f)
                P = np.outer(vec, vec.conj()) * d * ww / 2 / 24
                est = np.cos(th) * x + np.sin(th) * j * np.sqrt(1 - cc * cc) * np.cos(f)
                sig += g(ys - est)[:, None, None] * P; tot += P
    D = 0
    for y, L in zip(ys, sig):
        e = np.maximum(g(y - w), 1e-300); lw, lV = np.linalg.eigh(L); O = abs(V.T @ lV) ** 2
        D += dy / d * (np.sum(e * np.log(e)) - e @ O @ np.log(np.maximum(lw, 1e-300)))
    eps2 = np.cos(th) ** 2 * delta ** 2 + np.sin(th) ** 2 * (j / 3 + 2 * j * j / 3 * (1 - np.exp(-1 / 8 / delta ** 2)))
    return abs(tot - np.eye(d)).max(), D, eps2 / 2 / v
good = True
for tj, de, v in ((3, .8, 2.), (6, 1., 4.)):
    for th in (0, .4, np.pi / 2):
        e, D, B = parent_test(tj, de, v, th); good &= e < 1e-6 and -1e-6 < D <= B
        print(f"   2j={tj} angle={th:.2f}: quantum KL {D:.4f} <= mean-square error bound {B:.4f} nats")
check("8 operator-Jensen bound for a z-first parent", good)

# ---------- 9. heuristic: faulty adder tree in Bob's circuit, collapse in eps*n^(3/4) ----------
print("   faulty adder tree: chance the reported sign is wrong (classical bit flips only)")
for x in (.02, .1, .5):
    out = []
    for lg in (8, 12, 16):
        n = 2 ** lg; eps = x * n ** -.75; t = 2 * n ** -.25; bad = 0; T = 400 if lg < 16 else 60
        for _ in range(T):
            a = rng.integers(0, 2, n); c0 = a.sum(); r = 1
            while len(a) > 1:
                a = a[::2] + a[1::2]
                for i in range(r + 1): a = a ^ ((rng.random(len(a)) < eps).astype(int) << i)
                r += 1
            bad += (np.cos(t * (a[0] - n / 2)) >= 0) != (np.cos(t * (c0 - n / 2)) >= 0)
        out.append(bad / T)
    print(f"   eps*n^0.75={x:<5} n=2^8,2^12,2^16:", np.round(out, 3))
print("ALL PASS" if OK else "SOME FAILED")
