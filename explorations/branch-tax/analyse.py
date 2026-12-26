"""Tests 1-3 plus component fits. Usage: python3 -I analyse.py   (reads the csv tables next to it)"""
import csv, os, sys, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import curve_fit
from lib import *
H = os.path.dirname(os.path.abspath(__file__)); rd = lambda f: list(csv.DictReader(open(os.path.join(H, f))))
rng = np.random.default_rng(7); B = 4000
def show(nm, e, s, extra=''): print(f'{nm:58s} {e: .2e} +- {s:.1e}  z={e/s:5.2f}  95% upper {limits(e,s)[0]: .2e} (safer {limits(e,s)[1]:.2e}) {extra}')

# ---------- parts ----------
def rbfit(L, y, asy):                                         # A r^L + asy, average infidelity (1-asy)(1-r)
    f = lambda x, A, r: A * r**x + asy
    return curve_fit(f, L, y, [1 - asy, .997])[0]
def rb(rows, key, asy, power=1., R=1000):
    """rows -> dict length -> list of (survival fraction) over repeats; bootstrap = resample repeats, then shots."""
    D = collections.defaultdict(list); n = None
    for r in rows: D[int(r['length_or_state'])].append(int(r['survived'])); n = int(r['shots'])
    L = np.array(sorted(D)); y = [np.array(D[l]) / n for l in L]
    est = lambda yy: (1 - asy) * (1 - rbfit(L, yy, asy)[1]**power)
    e = est([v.mean() for v in y])
    bs = [est([rng.binomial(n, np.clip(v[rng.integers(0, len(v), len(v))], 0, 1)).mean() / n for v in y]) for _ in range(R)]
    bn = [est([v[rng.integers(0, len(v), len(v))].mean() for v in y]) for _ in range(R)]
    return e, np.std(bs), np.std(bn)
C = rd('counts_components.csv')
sel = lambda t: [r for r in C if r['test'] == t]
e2, e2s, e2n = rb(sel('2Q_interleaved'), None, .25, 1/1.5)
print(f'two-qubit error, May 1-9 (interleaved): {e2:.3e} +- {e2s:.1e} (repeats only {e2n:.1e}); paper 1.57(5)e-3')
f2, f2s, _ = rb(sel('TQ_RB'), None, .25, 1/1.5); print(f'two-qubit error, 2024_05_20 set:        {f2:.3e} +- {f2s:.1e}; paper 1.28(8)e-3')
fm, fms, _ = rb(sel('Memory_RB'), None, .5); print(f'memory error, 2024_05_20 set (N=56):    {fm:.3e} +- {fms:.1e}')
days = sorted({r['date'] for r in sel('2Q_interleaved')})
dd = [rb([r for r in sel('2Q_interleaved') if r['date'] == x], None, .25, 1/1.5, 200)[:2] for x in days]
print('  by day:', ' '.join(f'{a*1e3:.2f}({b*1e3:.2f})' for a, b in dd))
sp = sel('SPAM'); ps = np.mean([1 - int(r['survived']) / int(r['shots']) for r in sp]); pss = np.sqrt(ps / sum(int(r['shots']) for r in sp))
print(f'readout error, 2024_05_20 set: {ps:.3e} +- {pss:.1e}; paper 1.47(9)e-3')
SP, SPs = 1.47e-3, .09e-3
T = rd('counts_transport.csv'); mem = {}
print('memory error per qubit per layer from Transport_1QRB (resample circuits); all-right fraction vs what independent qubits would give')
for fol, N in sorted({(r['folder'], int(r['N'])) for r in T}, key=lambda x: (x[1], x[0])):
    R = [r for r in T if r['folder'] == fol and int(r['N']) == N]; L = np.array(sorted({int(r['d']) for r in R}))
    y = [np.array([int(r['qubits_correct']) / int(r['shots']) / N for r in R if int(r['d']) == l]) for l in L]
    est = lambda yy: .5 * (1 - rbfit(L, yy, .5)[1])
    bs = [est([v[rng.integers(0, len(v), len(v))].mean() for v in y]) for _ in range(1000)]
    allr = [sum(int(r['all_correct']) for r in R if int(r['d']) == l) for l in L]; ns = [sum(int(r['shots']) for r in R if int(r['d']) == l) for l in L]
    mem[(fol == 'N40_verification', N)] = (est([v.mean() for v in y]), np.std(bs))
    print(f'  N={N} {"verif" if fol=="N40_verification" else "main "} {mem[(fol=="N40_verification",N)][0]:.2e} +- {np.std(bs):.1e} | ' + ' '.join(f'{a/n:.2f}/{v.mean()**N:.2f}' for a, n, v in zip(allr, ns, y)))

# ---------- mirror data ----------
M = rd('counts_mirror.csv'); keys = sorted({(r['folder'], int(r['N']), int(r['d']), int(r['G'])) for r in M})
kc = [np.array([int(r['correct']) for r in M if (r['folder'], int(r['N']), int(r['d'])) == k[:3]]) for k in keys]
sh = [np.array([int(r['shots']) for r in M if (r['folder'], int(r['N']), int(r['d'])) == k[:3]]) for k in keys]
N = np.array([k[1] for k in keys]); d = np.array([k[2] for k in keys]); G = np.array([k[3] for k in keys]); ver = np.array([k[0] == 'N40_verification' for k in keys])
n = np.array([s.sum() for s in sh]); k = np.array([x.sum() for x in kc]); kb = boot_counts(rng, kc, B)
chi = sum(((x - s * x.sum()/s.sum())**2 / (s * (x.sum()/s.sum()) * (1 - x.sum()/s.sum()))).sum() for x, s in zip(kc, sh)); df = sum(len(x) - 1 for x in kc)
print(f'circuit-to-circuit scatter: chi2/df = {chi/df:.3f} (df {df}; 1 = pure counting noise)')
print('\nTEST 1: e1 (growth of error per gate with qubit number, per 16 qubits)')
X1 = design1(N, G); mm = np.array([mem[(v, x)][0] for v, x in zip(ver, N)]); ms = np.array([mem[(v, x)][1] for v, x in zip(ver, N)])
grp = [(v, x) for v, x in zip(ver, N)]; ug = sorted(set(grp)); gi = np.array([ug.index(g) for g in grp])
Z = np.stack([3 * G * (gi == q) * ms for q in range(len(ug))], 1)
Dv = (ver * G)[:, None]; res = {}
jit = rng.standard_normal((B, len(ug)))[:, gi] * ms
def run(nm, X, off=0., pr=None, i=2, mask=slice(None), jitter=False):
    b, c, dev = fit(X[mask], k[mask], n[mask], np.broadcast_to(off, k.shape)[mask], pr)
    o = np.broadcast_to(off, kb.shape) + (3 * G * jit if jitter else 0)
    bb = fit(X[mask], kb[:, mask], n[mask], o[:, mask], pr)[0]
    se, sb = np.sqrt(c[i, i]), bb[:, i].std(); res[nm] = (b, se, sb, bb)
    show(nm + ' (fit)', b[i], se, f'chi2 {dev:.1f}, {len(k[mask]) - X.shape[1] + (0 if pr is None else sum(np.array(pr) > 0))} df'); show(nm + ' (bootstrap)', b[i], sb, f'bootstrap 95th centile {np.quantile(bb[:, i], .95):.2e}')
    return b, c
b, c = run('1A as in the plan', X1); print('   a, e0 =', b[:2], np.sqrt(np.diag(c))[:2])
b, c = run('1B measured memory taken out', np.hstack([X1, Z]), 3 * mm * G, [0]*3 + [1]*len(ug), jitter=True); print('   a, e0 =', b[:2], np.sqrt(np.diag(c))[:2])
b, c = run('1C as 1B, later N=40 set has its own rate', np.hstack([X1, Dv, Z]), 3 * mm * G, [0]*4 + [1]*len(ug), jitter=True)
# checks added after seeing the results
run('1A with own rate for later N=40 set', np.hstack([X1, Dv])); run('1A without the later N=40 set', X1, mask=~ver); run('1A without depth 24', X1, mask=d < 24); run('1A, N >= 40 only', X1, mask=N >= 40); run('1A, N <= 40 only', X1, mask=N <= 40)
X1B = np.hstack([X1, Z]); pB = [0]*3 + [1]*len(ug)
for lab, mk in (('without the later N=40 set', ~ver), ('N >= 40 only', N >= 40), ('N <= 40 only', N <= 40)): run('1B ' + lab, X1B, 3 * mm * G, pB, mask=mk, jitter=True)

print('\nTEST 2: error per gate beyond the parts')
def eps(e, m): return -np.log1p(-(1.25 * e + 3 * m))
for lab, E, Es, MM in [('May 1-9 parts', e2, e2s, None), ('2024_05_20 parts', f2, f2s, (fm, fms))]:
    print(' ', lab)
    for NN, vv in ((56, False), (40, True)):
        s = (N == NN) & (ver == vv); X = np.stack([np.ones(s.sum()), G[s]], 1)
        b, c, dev = fit(X, k[s], n[s]); bb = fit(X, kb[:, s], n[s])[0][:, 1]; m, sm = MM if MM and NN == 56 else mem[(vv, NN)]
        p = eps(E, m); spd = np.hypot(1.25 * Es, 3 * sm); sl = max(np.sqrt(c[1, 1]), bb.std())
        print(f'   N={NN}: slope per gate {b[1]:.3e} +- {np.sqrt(c[1,1]):.1e} (boot {bb.std():.1e}); parts predict {p:.3e} +- {spd:.1e}; at G=0: {b[0]:.3f} +- {np.sqrt(c[0,0]):.3f}')
        show(f'   2A excess per gate, N={NN}', b[1] - p, np.hypot(sl, spd))
        if NN == 56 and MM is None: print(f'      = per qubit per layer: {(b[1]-p)/2:.2e}, 95% upper {limits(b[1]-p, np.hypot(sl,spd))[1]/2:.2e}')
def two_b(E, Es, mv, sv, shift, spam=SP, spams=SPs, extra=None, label='', i=0):
    Ge = G - shift * N / 2; off = N * -np.log1p(-spam) + Ge * eps(E, mv)
    q = np.stack([3 * Ge * (gi == j) * sv for j in range(len(ug))] + [1.25 * Es * Ge, spams * N], 1)
    X = np.hstack([G[:, None]] + ([extra] if extra is not None else []) + [q]); P0 = X.shape[1] - q.shape[1]
    b, c, dev = fit(X, k, n, off, [0]*P0 + [1]*q.shape[1]); show(label, b[i], np.sqrt(c[i, i]), f'chi2 {dev:.1f}, {len(k)-P0} df'); return b, c
print('  2B: all settings, constant excess x per gate, readout and depth shift put in')
two_b(e2, e2s, mm, ms, 1.12, label='   2B x (shift 1.12 layers)'); two_b(e2, e2s, mm, ms, 0., label='   2B x (no shift: pure gate counting)')
two_b(e2, e2s, mm, ms, 1.12, spam=ps, spams=pss, label='   2B x (readout from 2024_05_20)')
two_b(e2, e2s, mm, ms, 1.12, extra=(G * N / 56.)[:, None], label='   2B growing part t in t*N/56, with constant x free', i=1)
Ge = G - 1.12 * N / 2; off = N * -np.log1p(-SP) + Ge * eps(e2, mm)
X = np.hstack([(G * N / 56.)[:, None], np.stack([3 * Ge * (gi == j) * ms for j in range(len(ug))] + [1.25 * e2s * Ge, SPs * N], 1)])
bt, ct, dv = fit(X, k, n, off, [0] + [1] * (X.shape[1] - 1)); show('   2B growing part t in t*N/56, no constant excess', bt[0], np.sqrt(ct[0, 0]), f'chi2 {dv:.1f}')
print('    parts-only prediction against data:'); pred = np.exp(-off)
for j in np.lexsort((d, ver, N)): print(f'      N={N[j]} d={d[j]:2d} {"later" if ver[j] else "main "} data {k[j]/n[j]:.3f} +- {np.sqrt(k[j]/n[j]*(1-k[j]/n[j])/n[j]):.3f}  parts {pred[j]:.3f}')

print('\nTEST 3: G-squared term')
for NN, vv in ((56, False), (40, True)):
    s = (N == NN) & (ver == vv); g = G[s]; X = np.stack([np.ones(s.sum()), g, g**2.], 1)
    b, c, dev = fit(X, k[s], n[s]); bb = fit(X, kb[:, s], n[s])[0][:, 2]
    show(f'  N={NN} c2 (fit)', b[2], np.sqrt(c[2, 2]), f'chi2 {dev:.1f}, {s.sum()-3} df'); show(f'  N={NN} c2 (bootstrap)', b[2], bb.std())
    if NN == 56: print(f'    at depth 24 (G=672) the limit is an extra {limits(b[2], max(bb.std(), np.sqrt(c[2,2])))[1]*672:.1e} per gate, or {limits(b[2], max(bb.std(), np.sqrt(c[2,2])))[1]*672**2:.2f} in -ln F of {-np.log(k[s][-1]/n[s][-1]):.2f}')
