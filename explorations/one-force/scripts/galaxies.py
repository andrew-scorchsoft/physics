"""Which quantity sorts missing mass in galaxies: pull, density, well depth or radius?

Usage: python galaxies.py FOLDER   (needs the two SPARC .mrt files, see README)
Sorts by g_bar / R^p. p=0 is pull, p=1 is mean enclosed density, p=-1 is well depth.
"""
import sys, csv, pathlib
import numpy as np
from concurrent.futures import ProcessPoolExecutor

KPC, G = 3.0857e19, 6.674e-11
P = np.round(np.arange(-1.5, 2.51, 0.1), 2)
KNOTS, FOLDS = 6, 10


def load(folder):
    folder = pathlib.Path(folder)
    gal = {}
    for line in open(folder / "SPARC_Lelli2016c.mrt"):
        f = line.split()
        if len(f) < 18:
            continue
        try:
            gal[f[0]] = dict(inc=float(f[5]), einc=float(f[6]), D=float(f[2]), eD=float(f[3]), Q=int(f[17]))
        except ValueError:
            continue
    rows = []
    for line in open(folder / "MassModels_Lelli2016c.mrt"):
        f = line.split()
        if len(f) != 10 or f[0] not in gal:
            continue
        try:
            R, V, eV, Vg, Vd, Vb, SBd, SBb = map(float, f[2:])
        except ValueError:
            continue
        g = gal[f[0]]
        if g["Q"] > 2 or g["inc"] < 30 or V <= 0 or eV / V > 0.1:
            continue
        rows.append((f[0], R, V, eV, Vg, Vd, Vb))
    names = np.array([r[0] for r in rows])
    a = np.array([r[1:] for r in rows])
    R, V, eV, Vg, Vd, Vb = a.T
    vb2 = Vg * abs(Vg) + 0.5 * Vd * abs(Vd) + 0.7 * Vb * abs(Vb)
    ok = vb2 > 0
    return gal, names[ok], R[ok], V[ok], eV[ok], vb2[ok]


def basis(x, lo, hi):
    """Natural cubic spline basis with evenly spaced knots in the range of the fit."""
    k = np.linspace(lo, hi, KNOTS)
    d = lambda i: (np.clip(x - k[i], 0, None) ** 3 - np.clip(x - k[-1], 0, None) ** 3) / (k[-1] - k[i])
    return np.column_stack([np.ones_like(x), x] + [d(i) - d(KNOTS - 2) for i in range(KNOTS - 2)])


def scatter(x, y, gid, fold):
    """Out-of-galaxy rms of y about a smooth function of x."""
    x = (x - x.mean()) / x.std()
    res = np.empty_like(y)
    for f in range(FOLDS):
        t = fold[gid] == f
        if not t.any():
            continue
        lo, hi = np.quantile(x[~t], [0.02, 0.98])
        c, *_ = np.linalg.lstsq(basis(x[~t], lo, hi), y[~t], rcond=None)
        res[t] = y[t] - basis(x[t], lo, hi) @ c
    return np.sqrt(np.mean(res ** 2))


def scan(R, vb2, y, gid, fold):
    lg, lr = np.log10(vb2 / R), np.log10(R)
    s = np.array([scatter(lg - p * lr, y, gid, fold) for p in P])
    return s, scatter(lr, y, gid, fold)


def one(args):
    """One resample of whole galaxies. A galaxy drawn twice stays in one fold."""
    seed, R, vb2, y, gid, n = args
    rng = np.random.default_rng(seed)
    idx, new = [], []
    members = [np.flatnonzero(gid == i) for i in range(n)]
    for i in rng.integers(0, n, n):
        idx.append(members[i]); new.append(np.full(len(members[i]), i))
    idx, new = np.concatenate(idx), np.concatenate(new)
    s, sr = scan(R[idx], vb2[idx], y[idx], new, rng.permutation(n) % FOLDS)
    return P[s.argmin()], s[P == 0][0], s[P == 1][0], s[P == -1][0], sr


def plant(kind, gal, names, R, V, eV, vb2, gid, n, seed):
    """Fake speeds from a rule in pull or density, with distance, tilt, starlight and speed errors."""
    rng = np.random.default_rng(seed)
    u = np.unique(names)
    D = np.array([gal[k]["eD"] / gal[k]["D"] for k in u]); I = np.radians([gal[k]["inc"] for k in u])
    eI = np.radians([gal[k]["einc"] for k in u])
    q = np.log10(vb2 / R) if kind == "pull" else np.log10(vb2 / R ** 2)
    # match the real size of the effect: boost = 1 + (c/q)^(1/2), c at the point where real data turn over
    y0 = np.log10(V ** 2 / vb2)
    turn = np.median(q[(y0 > 0.25) & (y0 < 0.35)])
    boost = 1 + 10 ** (0.5 * (turn - q))
    v2 = vb2 * boost
    fd = np.clip(1 + D * rng.standard_normal(n), 0.4, 1.6)[gid]
    fi = (np.sin(np.clip(I + eI * rng.standard_normal(n), 0.35, np.pi / 2)) / np.sin(I))[gid]
    ml = 10 ** (0.1 * rng.standard_normal(n))[gid]
    vobs = np.sqrt(v2) * fi * (1 + eV / V * rng.standard_normal(len(V)))
    Rm, vbm = R * fd, vb2 * fd * ml
    return Rm, vbm, np.log10(np.clip(vobs, 1, None) ** 2 / vbm)


if __name__ == "__main__":
    gal, names, R, V, eV, vb2 = load(sys.argv[1])
    u, gid = np.unique(names, return_inverse=True)
    n = len(u)
    y = np.log10(V ** 2 / vb2)
    out = pathlib.Path(__file__).parent.parent / "results"
    fold = np.random.default_rng(1).permutation(n) % FOLDS
    s, sr = scan(R, vb2, y, gid, fold)
    print(f"{n} galaxies, {len(R)} points; best p = {P[s.argmin()]:.1f}")
    print(f"scatter (dex): pull {s[P==0][0]:.3f}  density {s[P==1][0]:.3f}  well depth {s[P==-1][0]:.3f}  radius {sr:.3f}  none {y.std():.3f}")
    # sign: outermost point of each galaxy
    last = np.array([np.flatnonzero(gid == i)[R[gid == i].argmax()] for i in range(n)])
    print(f"outermost points: median observed/visible pull = {10**np.median(y[last]):.2f}; below 1 in {np.sum(y[last]<0)} of {n}")
    # fixed-length check: radius where the discrepancy first passes 2
    r2 = [R[gid == i][np.flatnonzero(y[gid == i] > np.log10(2))[0]] for i in range(n) if (y[gid == i] > np.log10(2)).any() and y[gid==i][0] <= np.log10(2)]
    print(f"radius where missing mass passes half: {np.percentile(r2,5):.1f} to {np.percentile(r2,95):.1f} kpc (5-95%) in {len(r2)} galaxies")
    with ProcessPoolExecutor(4) as ex:
        b = np.array(list(ex.map(one, [(k, R, vb2, y, gid, n) for k in range(200)], chunksize=10)))
        jobs = {k: [plant(k, gal, names, R, V, eV, vb2, gid, n, 100 + j) for j in range(20)] for k in ("pull", "density")}
        fits = {k: list(ex.map(scan, *zip(*[(r, v, yy, gid, fold) for r, v, yy in jobs[k]]))) for k in jobs}
    lo, hi = np.percentile(b[:, 0], [2.5, 97.5])
    print(f"best p, 95% range from resampling galaxies: {lo:.1f} to {hi:.1f}")
    print(f"density beats pull in {np.mean(b[:,2]<b[:,1])*100:.1f}% of resamples")
    for k in fits:
        ps = [P[f[0].argmin()] for f in fits[k]]
        print(f"planted {k} rule: recovered p = {np.mean(ps):.2f} (range {min(ps):.1f} to {max(ps):.1f}), scatter {np.mean([f[0].min() for f in fits[k]]):.3f}")
    with open(out / "galaxies.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["p", "scatter_dex"]); w.writerows(zip(P, s.round(4))); w.writerow(["radius_only", round(sr, 4)])
