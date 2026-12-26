"""Second method (cross-entropy, N <= 40) and dull-cause checks. Usage: python3 -I second.py SCRATCH_DIR"""
import sys, os, io, contextlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize, minimize_scalar, curve_fit
with contextlib.redirect_stdout(io.StringIO()):
    from analyse import *
shots = np.load(os.path.join(sys.argv[1], 'xeb_shots.npz')); R = 500; rng = np.random.default_rng(3)
xk = sorted({tuple(k.split('|')[:3]) for k in shots.files}, key=lambda t: (int(t[1]), t[0], int(t[2])))
def mle(x):                                                   # P(string) = F p + (1-F)/2^N
    return minimize_scalar(lambda F: -np.log1p(F * (x - 1)).sum(), bounds=(0, .9999), method='bounded').x
xN = np.array([int(a[1]) for a in xk]); xd = np.array([int(a[2]) for a in xk]); xv = np.array([a[0] == 'N40_verification' for a in xk]); xG = xN * xd // 2
data = [np.stack([shots['|'.join(a) + f'|{r}'] for r in range(1, 51)]) for a in xk]      # 50 circuits x 20 shots
est = {}
for nm, f in (('linear', lambda x: x.mean() - 1), ('likelihood', lambda x: mle(x.ravel()))):
    est[nm] = (np.array([f(x) for x in data]), np.array([[f(x[rng.integers(0, 50, 50)]) for x in data] for _ in range(R)]))
print('fidelity estimates, N <= 40:   N  d  mirror  linear-XEB  likelihood-XEB')
mb = np.array([k[(N == a) & (d == b) & (ver == v)][0] / 1000 for a, b, v in zip(xN, xd, xv)])
for j in range(len(xk)): print(f'  {xN[j]} {xd[j]:2d} {"later" if xv[j] else "main "}  {mb[j]:.3f}({np.sqrt(mb[j]*(1-mb[j])/1000):.3f})  ' + '  '.join(f'{est[e][0][j]:.3f}({est[e][1][:, j].std():.3f})' for e in est))
xm = np.array([mem[(v, a)][0] for v, a in zip(xv, xN)]); xs = np.array([mem[(v, a)][1] for v, a in zip(xv, xN)])
def wls(F, s, off, X):                                       # least squares on F itself, not on ln F
    b = np.zeros(X.shape[1]); b[1] = .003 if not off.any() else .002
    for _ in range(50):
        p = np.exp(-off - X @ b); J = -X * p[:, None] / s[:, None]; db = np.linalg.lstsq(J, (F - p) / s, rcond=None)[0]; b = b + db
        if np.abs(db).max() < 1e-12: break
    return b, (((F - np.exp(-off - X @ b)) / s)**2).sum()
Xx = design1(xN, xG)
mbb = rng.binomial(1000, mb, (R, len(mb))) / 1000
for nm, (F, Fb) in list(est.items()) + [('mirror, same settings', (mb, mbb))]:
    s = Fb.std(0); g = {(v, a): i for i, (v, a) in enumerate(sorted({*zip(xv, xN)}))}; gi2 = [g[(v, a)] for v, a in zip(xv, xN)]
    for lab, off, js in (('1A', 0 * xG, 0), ('1B', 3 * xm * xG, 1)):
        for dl, mk in (('', xd > 0), (' d>=10', xd >= 10)):
            b, c2 = wls(F[mk], s[mk], off[mk], Xx[mk])
            bs = [wls(f[mk], s[mk], (off + js * 3 * xG * xs * rng.standard_normal(len(g))[gi2])[mk], Xx[mk])[0][2] for f in Fb]
            show(f'  {nm} {lab}{dl} e1, N<=40', b[2], np.std(bs), f'chi2 {c2:.1f}, {mk.sum()-3} df')
# excess over the parts from XEB alone (same formula as 2B)
for nm, (F, Fb) in est.items():
    s = Fb.std(0); Ge = xG - 1.12 * xN / 2
    def x2(F, m, e, sp):
        off = -xN * np.log1p(-sp) + Ge * eps(e, m); b = np.array([0.])
        for _ in range(30): p = np.exp(-off - xG * b); b = b - (((F - p) / s) @ (xG * p / s)) / ((xG * p / s) @ (xG * p / s))
        return b[0]
    b = x2(F, xm, e2, SP); bs = [x2(f, xm + (rng.standard_normal(len(g))[gi2]) * xs, e2 + e2s * rng.standard_normal(), SP + SPs * rng.standard_normal()) for f in Fb]
    show(f'  {nm} XEB: excess per gate over the parts, N<=40', b, np.std(bs))

print('\nIndependent code for 1A: per-circuit likelihood, Nelder-Mead')
K = np.concatenate(kc); Sx = np.concatenate(sh); NN = np.repeat(N, 50); GG = np.repeat(G, 50)
def nll(t):
    e = t[0] * 1e-3 * NN + GG * 1e-3 * (t[1] + t[2] * (NN - 40) / 16)
    if e.min() <= 0: return 1e9
    return (K * e - (Sx - K) * np.log(-np.expm1(-e))).sum()
print('  e1 =', minimize(nll, [0, 3, 0], method='Nelder-Mead', options=dict(xatol=1e-7, fatol=1e-9, maxiter=5000)).x * 1e-3)

print('\nCorrelated memory faults: loss of the all-right fraction per layer, depth <= 32, against independent qubits with the same per-qubit average')
rat = {}
for v, a in sorted(mem, key=lambda t: (t[1], t[0])):
    Q = [r for r in T if (r['folder'] == 'N40_verification') == v and int(r['N']) == a and int(r['d']) <= 32]; L = np.array([int(r['d']) for r in Q], float)
    A = np.array([int(r['all_correct']) for r in Q]); q = np.array([int(r['qubits_correct']) / a for r in Q]); s = np.array([int(r['shots']) for r in Q])
    def slope(ix):
        Y = [(-np.log(A[ix][L[ix] == l].sum() / s[ix][L[ix] == l].sum()), -a * np.log(q[ix][L[ix] == l].sum() / s[ix][L[ix] == l].sum())) for l in (4, 16, 32)]
        return np.polyfit([4, 16, 32], np.array(Y), 1)[0]
    J0 = slope(np.arange(len(Q))); bs = np.array([slope(np.concatenate([rng.choice(np.where(L == l)[0], 10) for l in (4, 16, 32)])) for _ in range(500)])
    rat[(v, a)] = (J0[0] / J0[1], np.std(bs[:, 0] / bs[:, 1])); print(f'  N={a} {"later" if v else "main "} all-right {J0[0]:.4f} independent {J0[1]:.4f} ratio {rat[(v,a)][0]:.2f} +- {rat[(v,a)][1]:.2f}')
w = np.array([1 / x[1]**2 for x in rat.values()]); rbar = (w * [x[0] for x in rat.values()]).sum() / w.sum(); print(f'  weighted mean ratio {rbar:.2f} +- {w.sum()**-.5:.2f}')
s = (N == 56); b, c, _ = fit(np.stack([np.ones(s.sum()), G[s]], 1), k[s], n[s]); m56, s56 = mem[(False, 56)]
sd = np.sqrt(c[1, 1] + (1.25 * e2s)**2 + (3 * s56 * rbar)**2 + 0)
show('  2A at N=56 if memory loss is scaled by that ratio', b[1] - eps(e2, m56 * rbar), sd)
u2 = []                                                       # spread in error rate implied by extra circuit-to-circuit scatter
for x, y in zip(kc, sh):
    p = x.sum() / y.sum(); u2.append((((x / y - p)**2).sum() / 49 - p * (1 - p) / y[0], (p * np.log(p))**2))
u2 = np.array(u2); print(f'\nimplied circuit-to-circuit spread in error rate: {np.sqrt(max(0, (u2[:,0]/1).sum()/u2[:,1].sum())):.2f} (fraction)')
