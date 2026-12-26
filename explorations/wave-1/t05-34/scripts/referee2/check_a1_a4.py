"""Second referee's checks of Corollary A1 and Theorem A4. Independent of verify.py.
Run: OMP_NUM_THREADS=1 python scripts/referee2/check_a1_a4.py   (a few seconds)
Signature (-,+,+,+), p^2 > 0 spacelike. Tensors carry upper indices, p a lower one.
"""
import itertools
import numpy as np
import sympy as sp
from scipy.linalg import expm, null_space

rng = np.random.default_rng(7)
eta = np.diag([-1.0, 1, 1, 1])
fails = 0


def report(name, good, note=""):
    global fails
    fails += not good
    print(("ok    " if good else "WRONG ") + name + ("   " + note if note else ""))


def gen(m, n):
    """Generator of the Lorentz group, acting on upper-index vectors."""
    X = np.zeros((4, 4))
    X[m, n], X[n, m] = 1, -1
    return X @ eta


def little(p_low):
    """Lie algebra of the group that fixes the covector p."""
    G = [gen(m, n) for m, n in itertools.combinations(range(4), 2)]
    A = np.array([(p_low @ g) for g in G]).T
    N = null_space(A, rcond=1e-10)
    return [sum(c * g for c, g in zip(N[:, k], G)) for k in range(N.shape[1])]


def msq(p):
    return p @ eta @ p


# 1. Invariant bilinear forms, not assumed symmetric, on conserved tensors at spacelike p
p0 = np.array([0.7, 0.3, -1.1, 0.9])
E = []
for i, j in itertools.combinations_with_replacement(range(4), 2):
    S = np.zeros((4, 4)); S[i, j] = S[j, i] = 1
    E.append(S)
A = np.array([(S @ p0) for S in E]).T
V = [sum(c * S for c, S in zip(col, E)) for col in null_space(A).T]
Vm = np.array([v.ravel() for v in V]).T
L = little(p0)
reps = [np.linalg.lstsq(Vm, np.array([(X @ v + v @ X.T).ravel() for v in V]).T, rcond=None)[0] for X in L]
d = len(V)
eqs = np.vstack([np.kron(R.T, np.eye(d)) + np.kron(np.eye(d), R.T) for R in reps])
forms = null_space(eqs, rcond=1e-10)
tr = np.array([np.trace(v @ eta) for v in V])
T5 = null_space(tr[None, :])                      # traceless ones
tv = np.linalg.lstsq(Vm, (eta - np.outer(eta @ p0, eta @ p0) / msq(p0)).ravel(), rcond=None)[0]
cross = max(np.abs(T5.T @ F.reshape(d, d) @ tv).max() + np.abs(tv @ F.reshape(d, d) @ T5).max() for F in forms.T)
report("conserved tensors: 6 dims, little group 3 dims", d == 6 and len(L) == 3)
report("invariant bilinear forms: exactly 2, both symmetric, none mixing trace and spin 2",
       forms.shape[1] == 2 and cross < 1e-10 and
       max(np.abs(F.reshape(d, d) - F.reshape(d, d).T).max() for F in forms.T) < 1e-10)
sig = [np.linalg.eigvalsh(T5.T @ (F.reshape(d, d) + F.reshape(d, d).T) @ T5) for F in forms.T]
report("the spin-2 form is indefinite", all(s.min() * s.max() < 0 or np.abs(s).max() < 1e-9 for s in sig))


# 2. Spanning and reconstruction with an actual compact source
def box_hat(p, c, w):
    """Fourier transform of a product of B-splines: compact support, centre c (C^4, not C^inf, which does not matter here)."""
    return np.exp(-1j * p @ c) * np.prod(np.sinc(p * w / 2 / np.pi) ** 6)


def make(traceless):
    parts = []
    for _ in range(2):
        S = rng.normal(size=(4, 4)); S = S + S.T
        parts.append((S, rng.normal(size=4), 0.8 + 0.4 * rng.random()))

    def bhat(p):
        q = eta @ p; s = msq(p)
        P = s * np.eye(4) - np.outer(q, p)
        b = sum(P @ S @ P.T * box_hat(p, c, w) for S, c, w in parts)
        if traceless:
            b = s * b - (s * eta - np.outer(q, q)) * np.trace(b @ eta) / 3
        return b
    return bhat


def moved(bhat, g):
    gi = np.linalg.inv(g)
    return lambda p: g @ bhat(p @ g) @ g.T        # b-hat at g^{-1}p, for a lower index p


for traceless in (False, True):
    b = make(traceless)
    want = 5 if traceless else 6
    q = b(p0)
    gs = [expm(sum(c * X for c, X in zip(rng.normal(size=3) * 0.8, L))) for _ in range(9)]
    src = [moved(b, g) for g in gs]
    worst, recon, real = 1e9, 0, 0
    for _ in range(40):
        p = p0 + rng.normal(size=4) * 0.01
        B = np.array([s(p).ravel() for s in src]).T
        sv = np.linalg.svd(B, compute_uv=False)
        worst = min(worst, sv[want - 1] / sv[0]); extra = sv[want] / sv[0] if want < len(sv) else 0
        S = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)); S = S + S.T
        up = eta @ p; s = msq(p); P = s * np.eye(4) - np.outer(up, p)
        c = P @ S @ P.T
        c = s * c - (s * eta - np.outer(up, up)) * np.trace(c @ eta) / 3
        f = np.linalg.pinv(B, rcond=1e-9) @ c.ravel()
        recon = max(recon, np.abs(B @ f - c.ravel()).max() / np.abs(c).max())
        Bm = np.array([s_(-p).ravel() for s_ in src]).T
        fm = np.linalg.pinv(Bm, rcond=1e-9) @ c.conj().ravel()
        real = max(real, np.abs(fm - f.conj()).max() / np.abs(f).max())
    report(f"{'traceless' if traceless else 'general'} compact b: orbit spans {want}, stays so nearby",
           worst > 1e-7 and extra < 1e-10, f"smallest/largest singular value {worst:.1e}")
    report("   any traceless c rebuilt, with f-hat(-p) = conj f-hat(p), so f is real", recon < 1e-6 and real < 1e-5,
           f"{recon:.0e}, {real:.0e}")

# 3. What 'traceless part' has to mean: a pure spin-0 source has a non-zero b - eta tr b/4
up = eta @ p0
b0 = msq(p0) * eta - np.outer(up, up)
naive = b0 - eta * np.trace(b0 @ eta) / 4
spin2 = msq(p0) * b0 - b0 * np.trace(b0 @ eta) / 3
report("b = (p^2 eta - pp): spin-2 part zero, but b - eta tr b/4 is not",
       np.abs(spin2).max() < 1e-12 and np.abs(naive).max() > 0.1)

# 4. Weyl smearing: a = dd W is conserved, symmetric, traceless; and the constant
W = rng.normal(size=(4,) * 4)
W = W - W.transpose(1, 0, 2, 3); W = W - W.transpose(0, 1, 3, 2); W = W + W.transpose(2, 3, 0, 1)
cyc = (W + W.transpose(0, 2, 3, 1) + W.transpose(0, 3, 1, 2)) / 3
W = W - cyc                                       # Riemann symmetries, upper indices
Ric = np.einsum('mavb,ab->mv', W, eta) * 1.0      # contract 2nd and 4th
R = np.einsum('mv,mv', Ric, eta)


def kn(h, k):
    return (np.einsum('mv,ab->mavb', h, k) + np.einsum('ab,mv->mavb', h, k)
            - np.einsum('mb,av->mavb', h, k) - np.einsum('av,mb->mavb', h, k))


W = W - kn(Ric, eta) / 2 + R * kn(eta, eta) / 12
report("W is trace-free", np.abs(np.einsum('mavb,ab->mv', W, eta)).max() < 1e-12)
a = -np.einsum('mavb,a,b->mv', W, p0, p0)
report("dd W is symmetric, conserved, traceless",
       max(np.abs(a - a.T).max(), np.abs(a @ p0).max(), abs(np.trace(a @ eta))) < 1e-12)
h = rng.normal(size=(4, 4)); h = h + h.T          # lower indices
pp = np.outer(p0, p0)
Riem = 0.5 * -(np.einsum('av,mb->mavb', pp, h) + np.einsum('mb,av->mavb', pp, h)
               - np.einsum('mv,ab->mavb', pp, h) - np.einsum('ab,mv->mavb', pp, h))
ratio = np.einsum('mavb,mavb', Riem, W) / np.einsum('mv,mv', h, a)
report("smeared linearised Weyl is a constant times h(dd W)", abs(ratio - round(ratio)) < 1e-9, f"constant {ratio:.3f}")

# 5. Frame dragging with a compact source: a ring plus a far counter-rotating shell
t, x, y, z = X4 = sp.symbols('t x y z')
chi, Phi = sp.Function('chi')(t), sp.Function('Phi')(x, y, z)
eps = {(1, 2): 1, (2, 1): -1}
Vv = [0] + [sum(eps.get((i, j), 0) * sp.diff(Phi, X4[j]) for j in (1, 2, 3)) for i in (1, 2, 3)]
lap = lambda f: sum(sp.diff(f, X4[i], 2) for i in (1, 2, 3))
b = sp.zeros(4)
for i in (1, 2, 3):
    b[0, i] = b[i, 0] = chi * lap(Vv[i])
    for j in (1, 2, 3):
        b[i, j] = -sp.diff(chi, t) * (sp.diff(Vv[j], X4[i]) + sp.diff(Vv[i], X4[j]))
cons = [sp.simplify(sum(sp.diff(b[m, n], X4[m]) for m in range(4)).doit()) for n in range(4)]
report("spin-up source built from any chi(t), Phi(x): conserved and traceless",
       cons == [0] * 4 and sp.simplify(b[1, 1] + b[2, 2] + b[3, 3] - b[0, 0]) == 0)

# 6. Smearing bound and closability, in a model with a singular but lower semicontinuous D
#    1 time dimension, b-hat = a compact spline, D = integral |b-hat|^2 (1+w^2)^8 (infinite for rough b)
w = np.linspace(-40, 40, 16001); dw = w[1] - w[0]; tt = np.linspace(-30, 30, 6001); dt = tt[1] - tt[0]
bh = np.sinc(w / 8 / np.pi) ** 24
wt = (1 + w ** 2) ** 8
D = lambda c: np.sum(np.abs(c) ** 2 * wt) * dw
bad = 0
for k in range(20):
    f = np.exp(-tt ** 2 / 2) * np.cos(rng.uniform(0, 6) * tt + rng.uniform(0, 6))
    n = 40
    fh = np.exp(-1j * np.outer(w[::n], tt)) @ f * dt
    lhs = np.sum(np.abs(fh * bh[::n]) ** 2 * wt[::n]) * dw * n
    bad = max(bad, np.sqrt(lhs / D(bh)) / (np.abs(f).sum() * dt))
report("sqrt D(f*b) <= ||f||_1 sqrt D(b)", bad <= 1 + 1e-9, f"largest ratio {bad:.3f}")
print("\nall fine" if not fails else f"\n{fails} WRONG")
