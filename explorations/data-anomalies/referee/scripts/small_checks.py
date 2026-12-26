"""Referee's own quick checks: Auger array position, DES transient positions, Pantheon+ repeats and tails. usage: HES_DATA=.. EXPANSION_DATA=.. SPLIT=expansion/SPLIT.csv python3 -I small_checks.py"""
import os, hashlib, numpy as np, pandas as pd
from scipy import stats
A, X = os.environ['HES_DATA'], os.environ['EXPANSION_DATA']; rng = np.random.default_rng(4)
a = pd.read_csv(A+'/auger/summary/dataSummarySD1500.csv').drop_duplicates('id'); a = a[(a.sd_energy >= 2.5) & (a.sd_theta < 60)]
hid = np.array([hashlib.sha256(f'20261226:{int(i)}'.encode()).digest()[0] % 2 == 1 for i in a.sdid]); E, N, Z = a.sd_easting, a.sd_northing, a.sd_altitude; L = np.log(a.sd_energy).values
def harm(k):
    ph = np.arctan2(N[k]-N[k].mean(), E[k]-E[k].mean()).values; y = L[k]-np.polyval(np.polyfit(a.gpstime[k], L[k], 1), a.gpstime[k]); x = 2*np.cos(ph+np.radians(24)); x = x-x.mean(); y = y-y.mean(); s = np.sqrt((x**2).mean()*(y**2).mean()/len(y)); return (x*y).mean(), (x*y).mean()/s
for nm, k in (('open', ~hid), ('hidden', hid)): print(f'Auger {nm}: n={k.sum()}, harmonic {harm(k)[0]:+.4f}, {harm(k)[1]:+.1f} sigma, one-sided p {stats.norm.sf(harm(k)[1]):.3f}')
q = pd.qcut(Z, 4, labels=False).values; hy = (np.isfinite(a.fd_totalEnergy) & (a.fd_hdCalibEye == 1)).values; r = np.log(a.sd_energy/a.fd_totalEnergy).values
for i in range(4):
    k = q == i; w = k & hy; print(f'   altitude quarter {i+1} (median {Z[k].median():.0f} m): mean log energy above 2.5/4/8 EeV:', *(f'{L[k & (a.sd_energy >= e)].mean()-L[a.sd_energy >= e].mean():+.4f}+-{L[k & (a.sd_energy >= e)].std()/np.sqrt((k & (a.sd_energy >= e)).sum()):.4f}' for e in (2.5, 4, 8)), f'| surface/fluorescence {r[w].mean():+.3f}+-{r[w].std()/w.sum()**.5:.3f} (n={w.sum()})')
d = pd.read_csv(X+'/des_obs.csv'); sp = pd.read_csv(os.environ['SPLIT']); print('split columns', list(sp.columns))
n = sp.set_index(sp.columns[0]); hf = [c for c in sp.columns if sp[c].astype(str).isin(['open', 'hidden']).all()][0]; m = dict(zip(sp[sp.columns[0]].astype(str).str.lower(), sp[hf])); h = d.key.astype(str).str.lower().map(m)
dx = (d.SNRA-d.HRA)*np.cos(np.radians(d.HDEC))*3600; dy = (d.SNDEC-d.HDEC)*3600; R = np.hypot(dx, dy); ok = (R > .3) & (R < 10)
for half in ('open', 'hidden'):
    k = ok & (h == half); west = (dx[k] < 0).sum(); print(f'DES {half}: {west} of {k.sum()} supernovae lie west of their host; plain coin-toss p {stats.binomtest(west, k.sum()).pvalue:.2g}; median shift east {dx[k].median():+.3f} arcsec, north {dy[k].median():+.3f}')
p = pd.read_csv(X+'/pp.dat', sep=r'\s+'); v = np.fromstring(open(X+'/pp.cov').read(), sep='\n')[1:]; C = v.reshape(len(p), len(p)); k = np.flatnonzero(p.zHD > .01); g = {}
for i in k: g.setdefault(str(p.CID[i]).lower(), []).append(i)
for half in ('open', 'hidden'):
    rows = [(i[j], i[j+1]) for c, i in g.items() if m.get(c) == half for j in range(len(i)-1)]
    if not rows: print('Pantheon names not found in split'); break
    M = np.zeros((len(rows), len(p)));
    for t, (i, j) in enumerate(rows): M[t, i], M[t, j] = 1, -1
    y = M@p.MU_SH0ES.values; W = M@C@M.T; c2 = y@np.linalg.solve(W, y); print(f'Pantheon+ repeats {half}: chi2 {c2:.1f} for {len(y)}, lower-tail p {stats.chi2.cdf(c2, len(y)):.2g}')
