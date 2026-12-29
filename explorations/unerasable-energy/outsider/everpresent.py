"""Everpresent Lambda "Model 1" (2307.13743, eqs 2.1-2.4) against the 13 DESI DR2 BAO distances.

  python everpresent.py tempered --alpha 0.004,0.006,0.009            about 35 s
  python everpresent.py tempered --alpha 0.008 --step 0.01            about 30 s
  python everpresent.py plain --alpha 0.006,0.009 --draws 1000000     about 55 s
Add --distances bracket for a cleaner interpolation than the one first used in REPORT.md.

lnB = ln(evidence for Model 1) - ln(evidence for flat LCDM). Negative is against Model 1.
Overall scale A = c/(r_d 100 sqrt(omega_m)): flat prior in ln A in both models, so it cancels.
LCDM: flat prior on Omega_m in [0.1, 0.6].
"DESI+angle" adds D_M(1089)/r_d = 94.29 +- 0.1%, which assumes ordinary early physics.
"""
import argparse, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
STEM = os.path.join(HERE, 'data', 'desi_gaussian_bao_ALL_GCcomb_')
ROWS = [l.split() for l in open(STEM + 'mean.txt') if l[0] != '#']
Z = np.array([float(r[0]) for r in ROWS])
D = np.array([float(r[1]) for r in ROWS])
Q = [r[2] for r in ROWS]
COV = np.loadtxt(STEM + 'cov.txt')
ANGLE, ANGLE_SD, ZSTAR = 94.29, 0.09429, 1089
RAD = 1 / 3400.                      # radiation / matter today
LNA0 = np.log(1e-4)                  # start of the simulation
NAMES = ('DESI', 'DESI+angle')


def data(angle):
    if not angle:
        return D, np.linalg.inv(COV)
    n = len(D)
    c = np.zeros((n + 1, n + 1)); c[:n, :n] = COV; c[n, n] = ANGLE_SD**2
    return np.append(D, ANGLE), np.linalg.inv(c)


def fit(T, angle):
    """T = distances for A=1. Returns best chi2 and ln of the likelihood integrated over ln A."""
    d, ci = data(angle); T = T[:, :len(d)]
    tt = np.einsum('si,ij,sj->s', T, ci, T); td = T @ (ci @ d); A = td / tt
    chi2 = d @ ci @ d - td**2 / tt
    return chi2, -chi2 / 2 + 0.5 * np.log(2 * np.pi / tt) - np.log(np.abs(A))


def distances(lna, invE, mode):
    """D_M, D_H, D_V at the data redshifts, then D_M(z*). D_H is averaged over |dz| < 0.1."""
    a = np.exp(lna); zz = 1 / a - 1
    f = invE / a
    seg = 0.5 * (f[:, 1:] + f[:, :-1]) * np.diff(lna)
    DM = np.concatenate([np.cumsum(seg[:, ::-1], 1)[:, ::-1], np.zeros((len(f), 1))], 1)
    out = []
    for z, q in zip(Z, Q):
        if mode == 'report':         # extrapolates up to half a cell
            k = np.argmin(abs(zz - z))
            dm = DM[:, k] + (DM[:, k + 1] - DM[:, k]) * (z - zz[k]) / (zz[k + 1] - zz[k])
            dh = invE[:, abs(zz - z) < 0.1].mean(1)
        else:                        # trapezoid integral, stopping exactly at z; mean of 1/E in z
            def upto(x, g):          # integral of g dz from 0 to x along the grid
                k = np.where(zz >= x)[0][-1]
                h = -np.diff(zz); s = (0.5 * (g[:, 1:] + g[:, :-1]) * h)[:, k + 1:].sum(1)
                w = (x - zz[k + 1]) / (zz[k] - zz[k + 1])
                gx = g[:, k + 1] + w * (g[:, k] - g[:, k + 1])
                return s + 0.5 * (gx + g[:, k + 1]) * (x - zz[k + 1])
            dm = upto(z, invE)
            dh = (upto(z + 0.1, invE) - upto(z - 0.1, invE)) / 0.2
        out.append(dm if q[:2] == 'DM' else dh if q[:2] == 'DH' else (z * dm**2 * dh)**(1 / 3))
    out.append(DM[:, np.argmin(abs(zz - ZSTAR))])
    return np.array(out).T


def simulate(alpha, N, step, draw):
    """Model 1 histories. draw() gives N standard normals. Time unit: H^2 = a^-3 for matter alone."""
    E2 = lambda a: a**-3 * (1 + RAD / a)
    n = int(round(-LNA0 / step)); lna = np.linspace(LNA0, 0, n + 1); h = -LNA0 / n
    a = np.exp(lna[0]); E = np.full(N, np.sqrt(E2(a)))
    eta = np.full(N, 1 / (a * E[0])); eta0 = eta.copy(); I = np.zeros((4, N))
    V0 = 0.1 * (1 / (2 * E[0]))**4 * np.ones(N); Vp = V0.copy()
    S = 8 * np.pi * alpha * np.sqrt(V0) * draw()
    ok = np.ones(N, bool); invE = np.zeros((N, n + 1)); invE[:, 0] = 1 / E
    for i in range(n):
        a = np.exp(lna[i] + h / 2); dt = h / E; mid = eta + dt / (2 * a)
        g = a**3 * dt
        for k in range(4):           # moments, so (eta - eta')^3 needs no double loop
            I[k] += g; g = g * mid
        eta = eta + dt / a
        V = 4 * np.pi / 3 * (eta**3 * I[0] - 3 * eta**2 * I[1] + 3 * eta * I[2] - I[3]) + V0 * (eta / eta0)**3
        S = S + 8 * np.pi * alpha * np.sqrt(np.maximum(V - Vp, 0)) * draw(); Vp = V
        e2 = E2(np.exp(lna[i + 1])) + S / V / 3
        ok &= e2 > 0                 # H^2 < 0 "crash"
        E = np.sqrt(np.where(ok, e2, 1.)); invE[:, i + 1] = 1 / E
    return lna, invE[ok], ok


def lme(x):
    m = x.max(); return m + np.log(np.mean(np.exp(x - m)))


def lcdm(step, mode):
    lna = np.linspace(LNA0, 0, int(round(-LNA0 / step)) + 1); a = np.exp(lna); om = np.linspace(0.1, 0.6, 501)
    T = distances(lna, np.array([1 / np.sqrt(a**-3 * (1 + RAD / a) + (1 - o) / o) for o in om]), mode)
    ref = []
    for k in (0, 1):
        c, l = fit(T, k); ref.append(lme(l))
        print(f'LCDM {NAMES[k]}: best chi2 {c.min():.2f} at Omega_m {om[c.argmin()]:.3f}')
    return ref


def tempered(alpha, angle, step, mode, N, seed, moves=8):
    """Annealed sampling over the random numbers with prior-preserving moves."""
    rng = np.random.default_rng(seed); X = rng.standard_normal((N, int(round(-LNA0 / step)) + 1))

    def run(X):
        col = iter(X.T); lna, invE, ok = simulate(alpha, N, step, lambda: next(col))
        L = np.full(N, -1e300); c = np.full(N, 1e9)
        if ok.any(): c[ok], L[ok] = fit(distances(lna, invE, mode), angle)
        return L, c, ok
    L, c, ok = run(X); survive = ok.mean(); lnZ = np.log(survive); b, size = 0., 0.5
    i = rng.choice(np.where(ok)[0], N); X, L, c = X[i], L[i], c[i]
    while b < 1:
        def ess(bb):
            w = (bb - b) * L; w = np.exp(w - w.max()); return w.sum()**2 / (w**2).sum() / N
        nb = 1.
        if ess(1.) < 0.5:
            lo, hi = b, 1.
            for _ in range(40):
                m = (lo + hi) / 2; lo, hi = (m, hi) if ess(m) > 0.5 else (lo, m)
            nb = lo
        w = (nb - b) * L; lnZ += lme(w); p = np.exp(w - w.max()); p /= p.sum()
        i = rng.choice(N, N, p=p); X, L, c = X[i], L[i], c[i]; b = nb
        for _ in range(moves):
            Y = np.sqrt(1 - size**2) * X + size * rng.standard_normal(X.shape); L2, c2, _o = run(Y)
            acc = np.log(rng.random(N)) < b * (L2 - L); X[acc], L[acc], c[acc] = Y[acc], L2[acc], c2[acc]
            size = min(0.95, max(1e-3, size * np.exp(acc.mean() - 0.25)))
    return lnZ, survive, c


if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('method', choices=['tempered', 'plain'])
    p.add_argument('--alpha', default='0.004,0.006,0.009'); p.add_argument('--step', type=float, default=0.02)
    p.add_argument('--distances', choices=['report', 'bracket'], default='report')
    p.add_argument('--walkers', type=int, default=1000); p.add_argument('--draws', type=int, default=1000000)
    o = p.parse_args(); print(vars(o)); ref = lcdm(o.step, o.distances)
    for al in map(float, o.alpha.split(',')):
        if o.method == 'tempered':
            for k in (0, 1):
                for seed in (1, 2):
                    z, s, c = tempered(al, k, o.step, o.distances, o.walkers, seed)
                    print(f'{NAMES[k]:10s} alpha {al} seed {seed}: lnB {z-ref[k]:.1f} (crashes count as failures), '
                          f'{z-np.log(s)-ref[k]:.1f} (survivors only); chi2 median {np.median(c):.1f}, min {c.min():.1f}', flush=True)
        else:
            rng = np.random.default_rng(5); ls = ([], []); cs = ([], []); n = 0
            for _ in range(o.draws // 10000):
                lna, invE, ok = simulate(al, 10000, o.step, lambda: rng.standard_normal(10000)); n += ok.sum()
                T = distances(lna, invE, o.distances)
                for k in (0, 1):
                    c, l = fit(T, k); cs[k].append(c); ls[k].append(l)
            for k in (0, 1):
                l = np.concatenate(ls[k]); w = np.exp(l - l.max()); s = n / (o.draws // 10000 * 10000)
                print(f'{NAMES[k]:10s} alpha {al}: lnB {lme(l)+np.log(s)-ref[k]:.1f} (crashes count as failures), '
                      f'{lme(l)-ref[k]:.1f} (survivors only); effective histories {w.sum()**2/(w**2).sum():.1f}, '
                      f'min chi2 {np.concatenate(cs[k]).min():.1f}', flush=True)
