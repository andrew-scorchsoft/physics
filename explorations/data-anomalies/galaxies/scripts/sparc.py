"""SPARC rotation curves. usage: GALDATA=... python3 sparc.py open|all"""
import sys, re, numpy as np
from scipy.optimize import least_squares
from common import *
KPC = 3.0857e19; G0 = 1.2e-10
def rar(gb, a=G0): return gb/(1-np.exp(-np.sqrt(gb/a)))

def load(half):
    S = {}
    for l in open(f'{DATA}/sparc/SPARC_Lelli2016c.mrt'):
        p = l.split()
        if len(p) >= 18 and re.match(r'^-?\d+$', p[1]) and not l.startswith(('Title', 'Table')):
            try: v = [float(x) for x in p[1:18]]
            except ValueError: continue
            S[p[0]] = dict(zip('T D eD fD inc einc L eL Reff SBeff Rd SBd MHI RHI Vf eVf Q'.split(), v), ref=p[18] if len(p) > 18 else '')
    for l in open(f'{DATA}/other/sparc_pos.tsv'):
        p = l.rstrip('\n').split('\t')
        if len(p) == 4 and p[2].strip() in S: S[p[2].strip()].update(ra=float(p[0]), dec=float(p[1]))
    for l in open(f'{DATA}/sparc/MassModels_Lelli2016c.mrt'):
        p = l.split()
        if len(p) == 10 and p[0] in S:
            S[p[0]].setdefault('rc', []).append([float(x) for x in p[2:]])
    names = sorted(S); ok = pick(names, half); out = {}
    for n, o in zip(names, ok):
        if o: S[n]['rc'] = np.array(S[n]['rc']).T; S[n]['name'] = n; out[n] = S[n]
    return out

def acc(g, yd=.5, yb=.7):
    R, V, e, vg, vd, vb = g['rc'][:6]
    f = 1e6/(R*KPC); return V**2*f, 2*e/V, (vg*abs(vg)+yd*vd*abs(vd)+yb*vb*abs(vb))*f

def fit(g):
    """Fit distance, inclination and the stellar mass-to-light ratios with Gaussian priors, so
    what is left is only the SHAPE that those errors cannot make."""
    R, V, e, vg, vd, vb = g['rc'][:6]; i0 = np.radians(g['inc']); si = np.radians(max(g['einc'], 1))
    sD = g['eD']/g['D']/np.log(10); sD = max(sD, .02); bul = vb.max() > 0
    def gb(t): return (vg*abs(vg)+.5*10**t[2]*vd*abs(vd)+.7*10**t[3]*vb*abs(vb))*1e6/(R*KPC)
    def res(t):
        b = gb(t); b = np.where(b > 1e-14, b, 1e-14)
        lo = np.log10(V**2*1e6/(R*KPC))-t[0]-2*np.log10(np.sin(i0+t[1])/np.sin(i0))
        return lo-np.log10(rar(b)), b
    sig = np.hypot(2*e/V/np.log(10), .03)
    def f(t): return np.r_[res(t)[0]/sig, t[0]/sD, t[1]/si, t[2]/.1, t[3]/.1]
    hi = min(np.radians(90)-i0+1e-6, 4*si)
    s = least_squares(f, [0, min(0, hi/2), 0, 0], bounds=([-1, -min(4*si, i0*.8), -1, -1], [1, max(hi, 1e-4), 1, 1]))
    r, b = res(s.x); return s.x, r, b, sig, [s.x[0]/sD, s.x[1]/si, s.x[2]/.1, s.x[3]/.1]

NSIM = 1000
def main(half):
    if half == 'all':       # published check only: McGaugh, Lelli & Schombert 2016
        S = load('all'); x = []; y = []; n = 0
        for g in S.values():
            if g['Q'] == 3 or g['inc'] < 30: continue
            go, fe, gb = acc(g); k = (fe/2 < .1) & (gb > 0); n += k.any(); x += list(gb[k]); y += list(go[k])
        x, y = np.array(x), np.array(y)
        a = np.linspace(.8, 1.6, 401)*1e-10; r = [np.mean(abs(np.log10(y/rar(x, k)))) for k in a]
        d = np.log10(y/rar(x)); print('galaxies', n, 'points', len(x), 'best g+', a[np.argmin(r)], 'scatter dex rms', d.std(), 'robust', 1.4826*np.median(abs(d-np.median(d))))
        return
    S = load(half); G = [g for g in S.values() if g['Q'] < 3 and g['inc'] >= 30 and g['rc'].shape[1] >= 5]
    print(len(S), 'galaxies in half;', len(G), 'usable'); rng = np.random.default_rng(5)
    v = {k: np.array([g[k] for g in G], float) for k in 'T D eD fD inc einc L Reff SBeff Rd SBd MHI RHI Vf Q ra dec'.split()}
    F = [fit(g) for g in G]; shape = []; m = []
    for g, (t, r, b, s, pull) in zip(G, F):
        go, fe, gb = acc(g); k = gb > 0; m.append(np.mean(np.log10(go[k]/rar(gb[k]))))
        x = np.log10(g['rc'][0]); shape.append(np.polyfit(x, r, 1, w=1/s)[0])
    m = np.array(m); shape = np.array(shape)
    sm = np.sqrt((v['eD']/v['D']/2.303)**2+(2*np.radians(v['einc'])/np.tan(np.radians(v['inc']))/2.303)**2+.08**2)
    z = m/sm; N = len(G); fg = 1.33*v['MHI']/(1.33*v['MHI']+.5*v['L']); U = unit(v['ra'], v['dec'])
    d, p, nul = perm_dipole(z, U); log('S1', 'SPARC', 'Does a galaxy\'s offset from the usual gravity rule depend on sky direction (dipole)?', N, f'dipole {np.linalg.norm(d):.2f} sigma, shuffled median {nul:.2f}', p)
    l, b = galactic(v['ra'], v['dec'])
    r, p, s = perm_corr(z, abs(b)); log('S2', 'SPARC', 'Offset against height above the Milky Way plane', N, f'r={r:+.3f}', p)
    r, p, s = perm_corr(z, v['inc']); log('S3', 'SPARC', 'Offset against tilt (should be none after error scaling)', N, f'r={r:+.3f}', p)
    r, p, s = perm_corr(shape, fg); log('S4', 'SPARC', 'Leftover radial slope against gas fraction, after fitting distance, tilt and star mass', N, f'r={r:+.3f}', p)
    r, p, s = perm_corr(shape, np.log(v['Rd'])); log('S5', 'SPARC', 'Leftover radial slope against disc size', N, f'r={r:+.3f}', p)
    r, p, s = perm_corr(shape, np.log(v['SBd'])); log('S5b', 'SPARC', 'Leftover radial slope against disc surface brightness', N, f'r={r:+.3f}', p)
    yr = []
    for g in G:
        q = re.search(r'(\d\d)', g['ref']); y = int(q.group(1)) if q else 5; yr.append(y+1900 if y > 50 else y+2000)
    r, p, s = perm_corr(z, yr); log('S6', 'SPARC', 'Offset against the year the rotation curve was published', N, f'r={r:+.3f}', p)
    # periodic wiggles: common spacing in R/Rd or in kpc, null flips the sign of each galaxy's residual blocks
    def wig(scale, flips=None):
        P = np.linspace(.5, 5, 60); tot = np.zeros(60)
        for j, (g, f) in enumerate(zip(G, F)):
            r = f[1]; x = g['rc'][0]/scale[j]
            if len(r) < 10: continue
            r = r-np.polyval(np.polyfit(x, r, 3), x)
            if flips is not None: r = np.roll(r[::flips.choice([1, -1])], flips.integers(len(r)))*flips.choice([1, -1])
            ph = 2*np.pi*x[:, None]/P; tot += abs((r[:, None]*np.exp(1j*ph)).sum(0))**2/((r**2).sum()+1e-9)
        return (tot/np.median(tot)).max(), P[np.argmax(tot)]
    for id, sc, nm in [('S7', v['Rd'], 'disc lengths'), ('S8', np.ones(N), 'kpc')]:
        o = wig(sc); q = [wig(sc, rng)[0] for _ in range(300)]
        log(id, 'SPARC', f'Do leftover wiggles share a common spacing in {nm}?', N, f'peak ratio {o[0]:.2f} at {o[1]:.2f}', pval(o[0], q))
    # Do local wiggles track gas or stars? The null must be simulated, because the same star and gas
    # curves enter both sides: fake speeds are made from the rule itself plus the quoted noise.
    def loc(a, x): return a-np.polyval(np.polyfit(x, a, 3), x)
    W = [(g, f) for g, f in zip(G, F) if g['rc'].shape[1] >= 12]
    def wiggle(sim):
        cg, cs, num, den = [], [], [], []
        for g, f in W:
            R, V, e, vg, vd, vb = g['rc'][:6]; x = np.log(R); pred = np.log10(rar(f[2]))
            if sim:   # keep each galaxy's smooth misfit, replace only its wiggles
                sm = f[1]-loc(f[1], x); lo = pred+sm+f[3]*rng.normal(size=len(R)); V2 = 10**(lo+f[0][0])*R*KPC/1e6
            else: lo = pred+f[1]; V2 = V**2
            r = loc(lo-pred, x); w = loc(pred, x)
            cg.append(corr(r, loc(vg*abs(vg)/V2, x))); cs.append(corr(r, loc((.5*vd**2+.7*vb**2)/V2, x)))
            num.append(loc(lo, x)@w); den.append(w@w)
        num, den = np.array(num), np.array(den); c = np.minimum(1, np.median(den)*3/den)
        return np.mean(cg), np.mean(cs), (c*num).sum()/(c*den).sum()
    o = wiggle(False); q = np.array([wiggle(True) for _ in range(NSIM)]); c0 = q.mean(0)
    for j, id, t in [(0, 'S9', 'Do leftover wiggles follow the gas?'), (1, 'S10', 'Do leftover wiggles follow the stars?'),
                     (2, 'S15', 'Strength of real wiggles relative to those the usual rule predicts (1 = equal)')]:
        log(id, 'SPARC', t, len(W), f'{o[j]:+.3f}, simulated {c0[j]:+.3f} +- {q[:, j].std():.3f}', pval(abs(o[j]-c0[j]), abs(q[:, j]-c0[j])))
    # gap in flat speeds
    vf = np.sort(np.log10(v['Vf'][v['Vf'] > 0])); gp = np.diff(vf)[4:-4].max()
    k = 1.06*vf.std()*len(vf)**-.2; q = [np.diff(np.sort(rng.choice(vf, len(vf))+k*rng.normal(size=len(vf))))[4:-4].max() for _ in range(3000)]
    log('S11', 'SPARC', 'Is there a gap in the list of flat rotation speeds?', len(vf), f'largest gap {gp:.3f} dex', pval(gp, q))
    # smoothness against quoted errors
    chi = []
    for g in G:
        R, V, e = g['rc'][:3]
        if len(R) < 8: continue
        x = np.log(R); w = (x[2:]-x[1:-1])/(x[2:]-x[:-2]); d = V[1:-1]-w*V[:-2]-(1-w)*V[2:]
        chi.append(np.median(abs(d)/np.sqrt(e[1:-1]**2+(w*e[:-2])**2+((1-w)*e[2:])**2))/.6745)
    chi = np.array(chi); q = [abs(np.median(np.log(chi)*rng.choice([-1, 1], len(chi)))) for _ in range(5000)]
    log('S12', 'SPARC', 'Do neighbouring points scatter as much as their error bars say?', len(chi), f'typical ratio {np.median(chi):.2f}', pval(abs(np.median(np.log(chi))), q))
    k = v['Vf'] > 0; bt = resid(np.log10(1.33*v['MHI']+.5*v['L'])[k], np.log10(v['Vf'][k]))
    d, p, nul = perm_dipole(bt, U[k]); log('S13', 'SPARC', 'Mass-speed law: sky dipole', k.sum(), f'dipole {np.linalg.norm(d):.3f} dex, shuffled {nul:.3f}', p)
    # a distance error moves mass (as D^2) and size (as D) together, so it is put into the null
    rd = resid(np.log10(v['Rd'])[k], np.log10(v['Vf'][k])); sd = (v['eD']/v['D']/2.303)[k]; r = corr(rank(bt), rank(rd)); q = []
    sb, sr = np.sqrt(max(bt.var()-np.mean(4*sd**2), .003)), np.sqrt(max(rd.var()-np.mean(sd**2), .003))
    for _ in range(3000):
        e = sd*rng.normal(size=len(sd)); q.append(corr(rank(sb*rng.permutation(bt)/bt.std()+2*e), rank(sr*rng.permutation(rd)/rd.std()+e)))
    q = np.array(q); log('S14', 'SPARC', 'Mass-speed law: leftover against disc size, allowing for shared distance errors', k.sum(), f'r={r:+.3f}, expected from distance errors {q.mean():+.3f}', pval(abs(r-q.mean()), abs(q-q.mean())))
if __name__ == '__main__':
    main(sys.argv[1])
    if sys.argv[1] != 'all': save(f'sparc_{sys.argv[1]}.csv')
