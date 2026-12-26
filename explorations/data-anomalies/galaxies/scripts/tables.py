"""ALFALFA hydrogen survey, Cosmicflows-4 distances, SLACS lenses. usage: python3 tables.py open|all"""
import sys, numpy as np
from scipy.spatial import cKDTree
from common import *
def read(f):
    L = [l.rstrip('\n').split('\t') for l in open(f'{DATA}/other/{f}') if l.strip()]; h = L[0]; R = [r for r in L[3:] if len(r) == len(h)]
    def num(x):
        try: return float(x)
        except ValueError: return np.nan
    return {n: np.array([r[i].strip() for r in R]) if n in ('AGC', 'SDSS', 'MType', 'RAO', 'DEO') else np.array([num(r[i]) for r in R]) for i, n in enumerate(h)}
def sub(d, k): return {n: v[k] for n, v in d.items()}
def alfalfa(half):
    a = read('alfalfa.tsv'); a = sub(a, (a['HI'] == 1) & (a['Dist'] > 15) & (a['W50'] > 30) & np.isfinite(a['logMHI'])); ce = cell(a['_RAJ2000'], a['_DEJ2000']); k = pick(ce, half); a, ce = sub(a, k), ce[k]
    U = unit(a['_RAJ2000'], a['_DEJ2000']); lD = np.log10(a['Dist']); n = len(lD)
    e = binresid(a['logMHI'], np.c_[lD, np.log10(a['W50']), a['rms']]); v, p, nul = perm_dipole(e, U, ce); log('A1', 'ALFALFA', 'Hydrogen mass at fixed distance and line width: sky dipole', n, f'dipole {np.linalg.norm(v):.3f} dex, shuffled {nul:.3f}', p)
    k = (a['SNR'] > 10) & (a['W20'] > a['W50']); q = np.log10(a['W20']/a['W50'].clip(1)); e = np.zeros(n); e[k] = binresid(q[k], np.c_[np.log10(a['W50']), np.log10(a['SNR']), lD, a['logMHI']][k]); k[k] &= clip(e[k])
    r, p, s = perm_corr(e[k], ecl_lat(a['_RAJ2000'], a['_DEJ2000'])[k], ce[k]); log('A2', 'ALFALFA', 'Shape of the hydrogen line edges against ecliptic latitude', k.sum(), f'r={r:+.3f}', p)
    v, p, nul = perm_dipole(e[k], U[k], ce[k]); log('A3', 'ALFALFA', 'Shape of the hydrogen line edges: sky dipole', k.sum(), f'dipole {np.linalg.norm(v):.4f} dex, shuffled {nul:.4f}', p)
    X = U*a['Dist'][:, None]; t = cKDTree(X); pr = t.query_pairs(1.5, output_type='ndarray'); rng = np.random.default_rng(3)
    od = np.argsort(a['Dist'], kind='stable'); b = np.arange(n)//50
    # First try controlled for signal-to-noise, which with mass and distance gives away the line width and leaves
    # only the local noise level. The corrected version controls for that noise level directly.
    for id, ctl, nt in [('A4', a['SNR'], '(flawed: signal-to-noise already contains the line width)'), ('A4c', a['rms'], '(corrected)')]:
        f = binresid(np.log10(a['W50']), np.c_[lD, a['logMHI'], np.log10(ctl)]); o = np.mean(f[pr[:, 0]]*f[pr[:, 1]])/f.var(); q = []
        for _ in range(1000):
            g = f.copy(); j = np.lexsort((rng.random(n), b)); g[od] = f[od][j]; q.append(np.mean(g[pr[:, 0]]*g[pr[:, 1]])/f.var())
        q = np.array(q); log(id, 'ALFALFA', 'Do near neighbours in space share line width at fixed hydrogen mass?', len(pr), f'correlation {o:+.4f}, shuffled {q.mean():+.4f} +- {q.std():.4f}', pval(abs(o-q.mean()), abs(q-q.mean())), nt)
    hr = lambda s, m: np.array([np.nan if len(x.split()) != 3 else (abs(float(x.split()[0]))+float(x.split()[1])/60+float(x.split()[2])/3600)*m*(-1 if x[0] == '-' else 1) for x in s])
    dx = (a['_RAJ2000']-hr(a['RAO'], 15))*np.cos(np.radians(a['_DEJ2000']))*3600; dy = (a['_DEJ2000']-hr(a['DEO'], 1))*3600; k = np.isfinite(dx+dy) & (np.hypot(dx, dy) < 90) & (a['SNR'] > 8)
    e = binresid(np.log(np.hypot(dx, dy)[k]+1), np.c_[np.log10(a['SNR']), lD, np.log10(a['HIflux'].clip(.05))][k]); r, p, s = perm_corr(e, np.log10(a['W50'])[k]); log('A5', 'ALFALFA', 'Distance between the hydrogen centre and the galaxy: against line width', k.sum(), f'r={r:+.3f}, sd {s:.3f}', p)
def cosmicflows(half):
    # Cosmicflows-4: different ways of measuring distance, compared inside the same group
    c = read('cf4.tsv'); k = pick(c['1PGC'].astype(int), half); c = sub(c, k); _, g = np.unique(c['1PGC'], return_inverse=True); ng = g.max()+1
    def gm(x): ok = np.isfinite(x); w = np.bincount(g[ok], minlength=ng); return np.where(w > 0, np.bincount(g[ok], x[ok], minlength=ng)/np.maximum(w, 1), np.nan), w
    tf, nt = gm(c['DMtf']); fp, nf = gm(c['DMfp']); V, _ = gm(c['Vcmb']); G = np.c_[[gm(u)[0] for u in unit(c['RAJ2000'], c['DEJ2000']).T]].T; gb = gm(abs(c['GLAT']))[0]; dc = gm(c['DEJ2000'])[0]
    k = (nt > 0) & (nf > 0) & (V > 3000); d = tf-fp; k[k] &= clip(d[k]); e = binresid(d[k], np.log(V[k])[:, None])
    v, p, nul = perm_dipole(e, G[k]); log('C1', 'Cosmicflows-4', 'Two ways of measuring distance to the same group disagree: sky dipole', k.sum(), f'mean {d[k].mean():+.3f} mag, dipole {np.linalg.norm(v):.3f}, shuffled {nul:.3f}', p)
    r, p, s = perm_corr(e, gb[k]); log('C2', 'Cosmicflows-4', 'Same disagreement against height above the Milky Way plane', k.sum(), f'r={r:+.3f}', p)
    for id, col, nm in [('C3', 'DMtf', 'spiral-galaxy'), ('C4', 'DMfp', 'elliptical-galaxy')]:
        m, nn = gm(c[col]); k = np.isfinite(c[col]) & (nn[g] >= 3) & (V[g] > 1500); x = (c[col]-m[g])[k]; y = (c['Vcmb']-V[g])[k]; j = abs(x) < 1.5; r, p, s = perm_corr(x[j], y[j]); log(id, 'Cosmicflows-4', f'Inside groups ({nm} distances): do farther members have higher redshift?', j.sum(), f'r={r:+.4f}, sd {s:.4f}', p)
    # how strongly do elliptical-galaxy distances inside one group follow each galaxy's own redshift?
    # 0 = members really are at one distance; 1 = the distance simply repeats the redshift
    k = np.isfinite(c['DMfp']); nn = np.bincount(g[k], minlength=ng); ids = np.where(nn >= 10)[0]; vm = np.full(ng, np.nan); mm = vm.copy()
    for i in ids: q = k & (g == i); vm[i], mm[i] = np.median(c['Vcmb'][q]), np.median(c['DMfp'][q])
    k &= (nn[g] >= 10) & (vm[g] > 1500); x = (c['DMfp']-mm[g])[k]; y = 5*np.log10(c['Vcmb'][k]/vm[g][k]); u = g[k]; no = (c['DEJ2000'][k] > 0); j = abs(x) < 1.5; x, y, u, no = x[j], y[j], u[j], no[j]
    rng = np.random.default_rng(8); xy, yy = [np.bincount(u, v, minlength=ng) for v in (x*y, y*y)]; hn = np.bincount(u, no, minlength=ng) > 0
    def boot(w): i = np.where(w & (yy > 0))[0]; B = rng.choice(i, (4000, len(i))); return xy[i].sum()/yy[i].sum(), xy[B].sum(1)/yy[B].sum(1), len(i)
    (s1, b1, n1), (s2, b2, n2) = boot(hn), boot(~hn); pv = lambda b: max(2*min((b <= 0).mean(), (b >= 0).mean()), 1/4000)
    log('C5', 'Cosmicflows-4', 'Rich groups, northern sky (SDSS spectra): slope of distance against own redshift', int(hn[u].sum()), f'slope {s1:.2f} +- {b1.std():.2f} over {n1} groups', pv(b1), '(p by resampling groups)')
    log('C6', 'Cosmicflows-4', 'Same, southern sky (6dF spectra)', int((~hn[u]).sum()), f'slope {s2:.2f} +- {b2.std():.2f} over {n2} groups', pv(b2), '(p by resampling groups)')
    log('C7', 'Cosmicflows-4', 'North minus south difference in that slope', len(x), f'{s1-s2:+.2f} +- {np.hypot(b1.std(), b2.std()):.2f}', pv(b1-b2), '(p by resampling groups)')
def lenses(half):
    # strong lenses
    s = read('slacs.tsv'); k = np.isfinite(s['RE']+s['Mass']+s['sigma']+s['zsrc']) & pick(s['SDSS'], half); s = sub(s, k)
    f = s['Mass']-2*np.log10(s['sigma'])-np.log10(s['RE']); e = resid(f, np.c_[np.log10(s['sigma']), s['zlens']]); n = len(f)
    r, p, _ = perm_corr(e, s['zsrc']); log('L1', 'SLACS lenses', 'Lens mass over star-speed mass: does it depend on how far away the background galaxy is?', n, f'r={r:+.3f}', p)
    r, p, _ = perm_corr(resid(f, np.log10(s['sigma'])[:, None]), s['zlens']); log('L2', 'SLACS lenses', 'Lens mass over star-speed mass: against lens redshift', n, f'r={r:+.3f}', p)
    v, p, nul = perm_dipole(e, unit(s['_RAJ2000'], s['_DEJ2000'])); log('L3', 'SLACS lenses', 'Lens mass over star-speed mass: sky dipole', n, f'dipole {np.linalg.norm(v):.3f} dex, shuffled {nul:.3f}', p)
def main(half): alfalfa(half); cosmicflows(half); lenses(half)
if __name__ == '__main__':
    main(sys.argv[1]); save(f'tables_{sys.argv[1]}.csv')
