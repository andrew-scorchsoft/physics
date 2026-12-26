"""Is the unexplained pull in galaxies an ordinary second force made by visible matter?

An ordinary force adds up: at fixed radius it grows as mass^1, whatever its law of distance.
Usage: python two_forces.py FOLDER
"""
import sys, numpy as np
from galaxies import load, basis, KPC
SEED = 3

def fit(lm, lr, y):
    x = (lr - lr.mean()) / lr.std()
    A = np.column_stack([lm - lm.mean(), basis(x, *np.quantile(x, [0.02, 0.98]))])
    return np.linalg.lstsq(A, y, rcond=None)[0][0]

def pairs(lm, lr, y, gid, n):
    """Median slope between galaxies compared at the same radius (within 5%), one value per pair."""
    s = []
    for i in range(n):
        a = np.flatnonzero(gid == i)
        for j in range(i + 1, n):
            b = np.flatnonzero(gid == j)
            if not len(a) or not len(b) or abs(lm[a[0]] - lm[b[0]]) < 0.5: continue
            d = np.abs(lr[a][:, None] - lr[b][None]); k = np.unravel_index(d.argmin(), d.shape)
            if d[k] < 0.0212: s.append(((y[a[k[0]]] - y[b[k[1]]]) / (lm[a[0]] - lm[b[0]]), i, j))
    s = np.array(s); return np.median(s[:, 0]), s

def boot(lm, lr, y, gid, n, k=400):
    rng = np.random.default_rng(SEED); m = [np.flatnonzero(gid == i) for i in range(n)]
    return np.percentile([fit(lm[i], lr[i], y[i]) for i in (np.concatenate([m[j] for j in rng.integers(0, n, n)]) for _ in range(k))], [2.5, 97.5])

gal, names, R, V, eV, vb2 = load(sys.argv[1])
extra = {}
for line in open(sys.argv[1] + "/SPARC_Lelli2016c.mrt"):
    f = line.split()
    if len(f) >= 18 and f[0] in gal: extra[f[0]] = (0.5 * float(f[7]) + 1.33 * float(f[13]), float(f[11]))
M = np.array([extra[k][0] for k in names]); Rd = np.array([extra[k][1] for k in names])
sel = R > 3 * Rd
drop = np.sum(sel & (V**2 <= vb2)); sel &= V**2 > vb2
names, R, V, eV, vb2, M = (a[sel] for a in (names, R, V, eV, vb2, M))
u, gid = np.unique(names, return_inverse=True); n = len(u)
w = 1e6 / KPC
y, lm, lr = np.log10((V**2 - vb2) / R * w), np.log10(M), np.log10(R)
print(f"{n} galaxies, {len(R)} points beyond 3 scale lengths ({drop} dropped with no extra pull); masses span {np.ptp(lm):.1f} powers of ten")
print("scatter of log mass at fixed radius: %.2f" % np.std(lm - np.poly1d(np.polyfit(lr, lm, 3))(lr)))
a = fit(lm, lr, y); lo, hi = boot(lm, lr, y, gid, n)
print(f"smooth-curve fit: extra pull grows as mass^{a:.2f} (95%: {lo:.2f} to {hi:.2f})")
m, s = pairs(lm, lr, y, gid, n)
rng = np.random.default_rng(SEED); b = []
for _ in range(400):
    c = np.bincount(rng.integers(0, n, n), minlength=n); wt = c[s[:, 1].astype(int)] * c[s[:, 2].astype(int)]
    o = s[:, 0].argsort(); cw = wt[o].cumsum(); b.append(s[o, 0][np.searchsorted(cw, cw[-1] / 2)])
print(f"matched pairs ({len(s)}): mass^{m:.2f} (95%: {np.percentile(b,2.5):.2f} to {np.percentile(b,97.5):.2f})")
print("other choices: ", end="")
for lab, c in (("bright only (M>1e10)", M > 10), ("faint only", M <= 10), ("last point only", np.array([R[i] == R[gid == gid[i]].max() for i in range(len(R))])), ("extra > half the pull", V**2 > 2 * vb2)):
    print(f"{lab} {fit(lm[c], lr[c], y[c]):.2f}; ", end="")
print("\nplanted rules (distance, tilt, starlight and speed errors), 40 fakes each:")
D = np.array([gal[k]["eD"] / gal[k]["D"] for k in u]); I = np.radians([gal[k]["inc"] for k in u]); eI = np.radians([gal[k]["einc"] for k in u])
for true in (1.0, 0.5):
    base = y - (a - true) * (lm - lm.mean())            # same data shape, true slope planted
    curve = np.polyval(np.polyfit(lr, base - true * lm, 3), lr) + true * lm
    out = []
    for k in range(40):
        rng = np.random.default_rng(50 + k); fd = np.clip(1 + D * rng.standard_normal(n), .4, 1.6)[gid]
        fi = (np.sin(np.clip(I + eI * rng.standard_normal(n), .35, np.pi/2)) / np.sin(I))[gid]
        ml = 10**(0.12 * rng.standard_normal(n))[gid]; intr = 0.1 * rng.standard_normal(n)[gid]
        v2 = (vb2 + 10**(curve + intr) / w * R) * (fi * (1 + eV / V * rng.standard_normal(len(V))))**2
        vb, r, mm = vb2 * fd * ml, R * fd, lm + np.log10(ml * fd**2); ok = v2 > vb
        out.append(fit(mm[ok], np.log10(r[ok]), np.log10((v2 - vb)[ok] / r[ok] * w)))
    print(f"  planted {true}: recovered {np.mean(out):.2f} +- {np.std(out):.2f}")
