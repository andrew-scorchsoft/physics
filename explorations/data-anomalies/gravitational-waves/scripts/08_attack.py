"""After the hidden half was opened: is the surviving claim (L1) more than two ordinary peaks?
Uses both halves, so nothing here counts as a fresh test. Usage: python -I 08_attack.py DATA_DIR SPLIT.csv"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from load import *
from ladder import *
from scipy.optimize import minimize
D, split = sys.argv[1:3]
A = [load(D, split, h) for h in ('open', 'hidden')]
ls = [np.log(np.nanmedian(a[1]['chirp_mass_source'], 1)) for a in A]
rng = np.random.default_rng(5)


def two(l, k=2):
    """Best-fitting sum of k plain bell curves in log mass; returns weights, centres, widths."""
    def unpack(p):
        w = np.exp(np.append(p[:k - 1], 0)); w = w / w.sum()
        return w, p[k - 1:2 * k - 1], np.exp(p[2 * k - 1:]) + .05
    def nll(p):
        w, m, s = unpack(p)
        return -np.sum(np.log(np.sum(w * stats.norm.pdf(l[:, None], m, s), 1) + 1e-12))
    best = None
    for t in range(12):
        m0 = np.log([8, 28] if k == 2 else [8, 14.7, 28, 46][:k]) + rng.normal(size=k) * .15 * (t > 0)
        r = minimize(nll, np.concatenate([np.zeros(k - 1), m0, np.log(np.full(k, .2))]), method='Nelder-Mead', options=dict(maxiter=20000, maxfev=20000, xatol=1e-4, fatol=1e-4))
        best = r if best is None or r.fun < best.fun else best
    return unpack(best.x), best.fun


for name, l in zip(('open', 'hidden', 'both'), ls + [np.concatenate(ls)]):
    (w, m, s), f2 = two(l)
    (w3, m3, s3), f3 = two(l, 3)
    _, f4 = two(l, 4)
    d = lambda: rng.normal(m[(i := rng.choice(2, len(l), p=w))], s[i])
    n = np.array([harmonic(d(), 1.84, 8.0) for _ in range(5000)])
    c = np.array([half_rungs(d(), (10.2, 19.4, 37.0)) for _ in range(5000)])
    h, c0 = harmonic(l, 1.84, 8.0), half_rungs(l, (10.2, 19.4, 37.0))
    print(f'{name} ({len(l)}): two bell curves at {np.exp(m).round(1)}, widths {s.round(2)}, shares {w.round(2)}')
    print(f'   repeat seen {h:.3f}; two curves give {n.mean():.3f} +/- {n.std():.3f}, p {mc_p(h, n):.4f}. gaps seen {c0}; two curves give {c.mean():.1f} +/- {c.std():.1f}, p {mc_p(c0, c, "low"):.4f}')
    d3 = lambda: rng.normal(m3[(i := rng.choice(3, len(l), p=w3))], s3[i])
    n3 = np.array([harmonic(d3(), 1.84, 8.0) for _ in range(5000)])
    c3 = np.array([half_rungs(d3(), (10.2, 19.4, 37.0)) for _ in range(5000)])
    print(f'   three curves at {np.exp(m3).round(1)}, widths {s3.round(2)}, shares {w3.round(2)}: repeat {n3.mean():.3f} +/- {n3.std():.3f}, gaps {c3.mean():.1f} +/- {c3.std():.1f}')
    b = lambda f, k: 2 * f + (3 * k - 1) * np.log(len(l))
    print(f'   BIC: two {b(f2,2):.1f}, three {b(f3,3):.1f}, four {b(f4,4):.1f} (lower is better)')
    print('   counts by equal steps in log mass:', dict(zip((np.exp(np.arange(1.6, 4.5, .15))).round(1).tolist(), np.histogram(l, np.arange(1.6, 4.6, .15))[0].tolist())))
# released headline masses (mixed waveforms) instead of one waveform
for h, a in zip(('open', 'hidden'), A):
    x = np.log(a[0]['mc'][a[0]['bbh']])
    n = np.array([harmonic(y, 1.84, 8.0) for y in smooth_redraws(x, rng, 5000)])
    print(h, 'catalogue headline masses: repeat', round(harmonic(x, 1.84, 8.0), 3), 'p', mc_p(harmonic(x, 1.84, 8.0), n))
    r = a[0]['run'][a[0]['bbh']]
    print('   by run', {RUNS[k]: (int((r == k).sum()), round(float(harmonic(x[r == k], 1.84, 8.0)), 2)) for k in range(2, 7)})
# simulated detections, whose true masses are spread smoothly: does the search itself make a repeat?
j = np.load(D + '/found.npz')
mc = np.log((j['m1'] * j['m2']) ** .6 / (j['m1'] + j['m2']) ** .2)
w = j['w'] * np.exp(-j['lnp']) * j['m1'] ** -2.35 * j['m2'] / j['m1'] ** 2 * j['dl'] ** 2 / np.sqrt(.3 * (1 + j['z']) ** 3 + .7) * np.sin(j['t1']) * np.sin(j['t2'])
ok = mc > np.log(5)
print('simulated detections of a smooth power-law population: repeat', round(np.sum(w[ok] * np.cos(2 * np.pi * (mc[ok] - np.log(8)) / np.log(1.84))) / w[ok].sum(), 3))
