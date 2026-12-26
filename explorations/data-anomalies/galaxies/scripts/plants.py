"""Do the methods stay quiet on scrambled data and catch a planted signal? Open half only."""
import csv, io, contextlib, numpy as np, common, sparc, manga, sdss, tables, gaia
from common import *
rng = np.random.default_rng(99); rows = []
def run(main, ids, *a):
    common.LOG.clear(); common.ONLY = set(ids)
    with contextlib.redirect_stdout(io.StringIO()): main(*a)
    r = {x[0]: float(x[5]) for x in common.LOG}; common.LOG.clear(); return [r[i] for i in ids]
def add(test, what, P):
    P = np.array(P); rows.append([test, what, len(P), f'{(P < .05).mean():.2f}', f'{np.median(P):.3g}']); print(rows[-1], flush=True)
np.seterr(all='ignore')

# MaNGA new-minus-old redshift against mass (M17) and star lopsidedness against tilt (M6b)
full = manga.load('open'); m = full[0]; o17 = m['stellar_z'].copy(); mass = m['nsa_elpetro_mass'].copy(); lm = np.log10(mass)
lo, hi_ = m['stellar_vel_lo_clip'].copy(), m['stellar_vel_hi_clip'].copy(); ba = m['nsa_elpetro_ba'].copy()
manga.load = lambda half: full
def try17(plant):
    q = rng.permutation(len(lm)); d = (o17-m['nsa_z'])[q]; m.d['stellar_z'] = m['nsa_z']+d+plant*(lm-lm.mean())/lm.std()/C*(1+m['nsa_z']); return run(manga.main, ['M17'], 'open')[0]
add('M17', 'scrambled', [try17(0) for _ in range(60)]); add('M17', 'planted 1.0 km/s per standard step of mass', [try17(1.) for _ in range(20)]); m.d['stellar_z'] = o17
def try6(plant):
    s = np.where(rng.random(len(lm)) < .5, 1, -1); c = C*(o17-m['nsa_z'])/(1+m['nsa_z']); a = (hi_+lo)/2-c; w = (hi_-lo)/2; a = s*a+plant*(ba.mean()-ba)/ba.std(); m.d['stellar_vel_hi_clip'], m.d['stellar_vel_lo_clip'] = a+c+w, a+c-w; return run(manga.main, ['M6b'], 'open')[0]
add('M6b', 'scrambled (signs flipped)', [try6(0) for _ in range(60)]); add('M6b', 'planted 1.0 km/s per standard step of tilt', [try6(1.) for _ in range(20)])

# star pairs: one-way circling (W1), measured directly on the sign of each pair's motion
o = gaia.load('open'); b = (o['err'] < .1) & (o['vt'] < 2.5) & (o['err']/o['vc'] < .25); ce = o['cell'][b]; n = b.sum()
f = lambda e: gaia.signp(np.where(rng.random(n) < .5+e/2, 1, -1), rng, ce, 1000)[1]
add('W1', 'scrambled', [f(0) for _ in range(200)]); add('W1', 'planted 3% excess', [f(.03) for _ in range(100)])

# distances that follow the galaxy's own redshift inside groups (C5, C7)
T = tables.read('cf4.tsv'); real = tables.read; _, g = np.unique(T['1PGC'], return_inverse=True); ok = np.isfinite(T['DMfp']); nn = np.bincount(g[ok], minlength=g.max()+1)
gmean = lambda v: (np.bincount(g[ok], v[ok], minlength=len(nn))/np.maximum(nn, 1))[g]
D0 = T['DMfp'].copy(); res = np.where(ok, D0-gmean(D0), np.nan); base = gmean(D0); y = 5*np.log10(np.clip(T['Vcmb'], 100, None)/np.clip(gmean(T['Vcmb']), 100, None))
def tryc(pl):
    r = res.copy(); i = np.where(ok)[0]; r[i] = r[i][rng.permutation(len(i))]; T['DMfp'] = np.where(ok, base+r+pl*y*(T['DEJ2000'] > 0), np.nan)
    tables.read = lambda f_: {k: v.copy() for k, v in T.items()} if f_ == 'cf4.tsv' else real(f_); return run(tables.cosmicflows, ['C5', 'C7'], 'open')
for pl, nm in [(0, 'scrambled'), (.5, 'planted slope 0.5 in the north')]:
    P = np.array([tryc(pl) for _ in range(30 if pl else 60)]); add('C5', nm, P[:, 0]); add('C7', nm, P[:, 1])
tables.read = real

# SDSS: colour-dependent radio-optical offset (H1)
sdss_load = sdss.load
A = real('alfalfa.tsv'); from scipy.spatial import cKDTree
hr = lambda s, k: np.array([np.nan if len(x.split()) != 3 else (abs(float(x.split()[0]))+float(x.split()[1])/60+float(x.split()[2])/3600)*k*(-1 if x[0] == '-' else 1) for x in s])
ra, dec = hr(A['RAO'], 15), hr(A['DEO'], 1); k = np.isfinite(ra+dec) & (A['HI'] == 1) & (A['Vhel'] > 6000) & (A['SNR'] > 8); D = sdss_load('open')
ds, i = cKDTree(unit(D['ra'], D['dec'])).query(unit(ra[k], dec[k])); x = A['Vhel'][k]-C*D['z'][i]; j = (ds < np.radians(4/3600)) & (abs(x) < 300); j[j] &= clip(x[j]); x = x[j]; col = (D['dg']-D['dr'])[i[j]]; sc = (rank(col)/len(col)-.5)*np.sqrt(12)
f = lambda pl: perm_corr(rng.permutation(x)+pl*sc, col, n=400)[1]
add('H1', 'scrambled', [f(0) for _ in range(200)]); add('H1', 'planted 1.0 km/s per standard step of colour', [f(1.) for _ in range(100)])

# rotation-curve wiggles (S15): fake galaxies obeying the rule exactly, or with half-strength wiggles
load0 = sparc.load; sparc.NSIM = 100
S = {k_: v for k_, v in load0('open').items() if v['Q'] < 3 and v['inc'] >= 30 and v['rc'].shape[1] >= 5}; F = {k_: sparc.fit(v) for k_, v in S.items()}
def fake(beta):
    out = {}
    for k_, v in S.items():
        w = dict(v); rc = v['rc'].copy(); t, r, gb, sig, _ = F[k_]; lx = np.log(rc[0]); p = np.log10(sparc.rar(gb)); sm = lambda q: np.polyval(np.polyfit(lx, q, 3), lx)
        rc[1] = np.sqrt(10**(sm(p)+sm(r)+beta*(p-sm(p))+t[0]+np.log10((np.sin(np.radians(v['inc'])+t[1])/np.sin(np.radians(v['inc'])))**2)+sig*rng.normal(size=len(p)))*rc[0]*sparc.KPC/1e6); w['rc'] = rc; out[k_] = w
    return out
for beta, nm in [(1, 'fake galaxies with full-strength wiggles'), (.4, 'fake galaxies with wiggles at 0.4 strength')]:
    P = []
    for _ in range(25): q = fake(beta); sparc.load = lambda h: q; P.append(run(sparc.main, ['S15'], 'open')[0])
    add('S15', nm, P)
with open(f'{HERE}/results/plants.csv', 'w', newline='') as fh: w = csv.writer(fh); w.writerow(['test', 'data', 'runs', 'fraction_p_below_0.05', 'median_p']); w.writerows(rows)
