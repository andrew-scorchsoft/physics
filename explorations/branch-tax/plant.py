"""Planted-signal check on simulated data with the real circuit sizes and shot counts.
Usage: python3 -I plant.py GATES.csv   (circuit counts only; no result files)"""
import sys, csv, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib import *
rows = [r for r in csv.DictReader(open(sys.argv[1])) if r['kind'] == 'MB']
rows = [r for r in rows if not (r['folder'] == 'N_scan_depth12' and r['N'] == '56')]   # duplicate folder
keys = sorted({(r['folder'], int(r['N']), int(r['d']), int(r['G'])) for r in rows})
N = np.array([k[1] for k in keys]); d = np.array([k[2] for k in keys]); G = np.array([k[3] for k in keys])
ver = np.array([k[0] == 'N40_verification' for k in keys]).astype(float)
shots = np.where(d == 24, 100, 20); C = 50; n = C * shots
print(len(keys), 'settings', n.sum(), 'shots')
memtab = {16: (1.5, .4), 24: (2.5, .4), 32: (4.2, .4), 40: (4.1, .5), 48: (4.1, .4), 56: (4.0, .4)}  # paper Table A1
def msplit(f):  # verification set has its own transport run
    m = np.array([memtab[x][0] for x in N]) * 1e-4; s = np.array([memtab[x][1] for x in N]) * 1e-4
    return np.where(ver == 1, 4.6e-4, m), np.where(ver == 1, .5e-4, s)
m, ms = msplit(0)
rng = np.random.default_rng(1)
eps0 = 1.25 * 1.57e-3; S = 2000; B = 400
X1 = design1(N, G)
grp = np.array([x + 1000 * v for x, v in zip(N, ver)]); ug = np.unique(grp)
Z = np.stack([3 * G * (grp == g) * ms[grp == g][0] for g in ug], 1)     # nuisance: unit-normal memory shifts
def f1A(k): return fit(X1, k, n)
def f1B(k, mm): return fit(np.hstack([X1, Z]), k, n, offset=3 * mm * G, prior=[0]*3 + [1]*len(ug))
def f1C(k, mm): return fit(np.hstack([X1, (ver * G)[:, None], Z]), k, n, offset=3 * mm * G, prior=[0]*4 + [1]*len(ug))
a = 1.47e-3 - .56 * 3.2e-3
for label, mem, spread in [('constant memory (what the plan assumes)', np.full(len(N), 4.1e-4), 0), ('memory rising with N as in Table A1', m, 0),
                           ('rising memory, 20% circuit-to-circuit spread in error rate', m, .2)]:
    for e1 in (0., .0005):
        eta = a * N + G * (3 * mem + eps0 + e1 * (N - 40) / 16)
        def sim(S):
            u = 1 + spread * rng.standard_normal((S, C, len(N)))
            return rng.binomial(shots, np.exp(-np.clip(eta * u, 0, None)))
        kc = sim(S); k = kc.sum(1)
        mm = m if mem is m else mem
        mmeas = mm + ms * rng.standard_normal((S, 1)) if 0 else mm + (rng.standard_normal((S, len(ug)))[:, [list(ug).index(g) for g in grp]] * ms)
        out = [('1A', f1A(k)), ('1B', f1B(k, mmeas)), ('1C', f1C(k, mmeas))]
        print(f'\n{label}; true e1 = {e1}')
        for nm, (b, cov, dev) in out:
            est = b[:, 2]; se = np.sqrt(cov[:, 2, 2])
            print(f'  {nm}: mean {est.mean():.2e}  scatter {est.std():.2e}  mean se {se.mean():.2e}  >3 se: {np.mean(est > 3*se):.3f}  95% limit covers truth: {np.mean(est + 1.645*se > e1):.3f}')
        # bootstrap over circuits on 200 of the simulated experiments, model 1A and 1B
        hit = np.zeros(2); sb = [[], []]
        for s in range(200):
            kb = boot_counts(rng, [kc[s, :, j] for j in range(len(N))], B)
            for q, ff in enumerate((lambda x: f1A(x), lambda x: f1B(x, mmeas[s] + rng.standard_normal((B, len(ug)))[:, [list(ug).index(g) for g in grp]] * ms))):
                bb = ff(kb)[0][:, 2]; sb[q].append(bb.std()); hit[q] += out[q][1][0][s, 2] > 3 * bb.std()
        print(f'  bootstrap: 1A se {np.mean(sb[0]):.2e} hits {hit[0]/200:.3f};  1B se {np.mean(sb[1]):.2e} hits {hit[1]/200:.3f}')
