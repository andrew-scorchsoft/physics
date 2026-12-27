"""Load release 7, release 18, MaNGA and DESI, and match them. Set DATA as in fetch.sh."""
import os, sys, glob, numpy as np, pandas as pd
from scipy.spatial import cKDTree
D = os.environ['DATA']; C = 299792.458; HERE = os.path.dirname(os.path.abspath(__file__)); OUT = HERE+'/../results/'
sys.path.insert(0, HERE+'/../../data-anomalies/matches/old-sloan-redshifts/scripts')
import load                                     # our earlier DESI reader and cuts, unchanged
KEY = ['plate', 'mjd', 'fiberid']
def rd(pat, skip): return pd.concat([pd.read_csv(f, skiprows=skip) for f in sorted(glob.glob(f'{D}/{pat}'))], ignore_index=True)
def pairs():
    """The same Sloan spectrum in both releases."""
    p = f'{D}/pairs.pkl'
    if os.path.exists(p): return pd.read_pickle(p)
    a = rd('d7/s*.csv', 0).drop_duplicates(KEY); b = rd('d18/s*.csv', 1).drop_duplicates(KEY)
    m = a.merge(b, on=KEY); print('release 7 galaxies', len(a), ' release 18', len(b), ' same spectrum', len(m)); m.to_pickle(p); return m
def cuts(m, main=True, lo=.02, hi=.2):
    k = (m.zw == 0) & (m.z >= lo) & (m.z <= hi) & (m.d4000_n > .8) & (m.d4000_n < 2.5) & (m.d4000_n_err > 0)
    if main: k &= ((m.tgt.astype('int64') & 64) > 0) & ((m.primTarget.astype('int64') & 64) > 0)
    return m[k].reset_index(drop=True)
def unit(a, d): return load.unit(np.asarray(a, float), np.asarray(d, float))
def manga():
    g = pd.read_csv(D+'/d18/manga.csv', skiprows=1)
    g = g[(g.dapqual < 2**30) & (g.drp3qual < 2**30) & (g.stellar_z > 0) & (g.snr_med_r > 5)].drop_duplicates('mangaid')
    return g.rename(columns=dict(objra='ra', objdec='dec', stellar_z='zref'))[['ra', 'dec', 'zref', 'ha_z']].reset_index(drop=True)
def desi():
    d, _ = load.desi(('sv3b',)); return pd.DataFrame(dict(ra=d['TARGET_RA'], dec=d['TARGET_DEC'], zref=d['Z'], area=d['HEALPIX']//64))
def join(s, r, rad):
    """Mutual nearest pairs within rad arcseconds."""
    u, v = unit(r.ra, r.dec), unit(s.ra, s.dec); q, i = cKDTree(v).query(u); _, j = cKDTree(u).query(v); k = (q < np.radians(rad/3600)) & (j[i] == np.arange(len(u)))
    return pd.concat([s.iloc[i[k]].reset_index(drop=True), r[k].drop(columns=['ra', 'dec']).reset_index(drop=True)], axis=1)
def mean(y):
    y = np.asarray(y); y = y[np.isfinite(y)]; return load.cut(y).mean()             # drop over 200 km/s, clip once at 4 sigma
def median(y): y = np.asarray(y); return np.median(y[abs(y) < 200])
def boot(f, T, by='plate', n=500, seed=1):
    """Whole plates (or sky areas) drawn with replacement. f(table) returns numbers."""
    rng = np.random.default_rng(seed); order = np.argsort(T[by].values, kind='stable'); T = T.iloc[order]; _, st, ct = np.unique(T[by].values, return_index=True, return_counts=True); R = []
    for _ in range(n):
        q = rng.integers(0, len(st), len(st)); R.append(f(T.iloc[np.concatenate([np.arange(st[i], st[i]+ct[i]) for i in q])]))
    return np.std(R, axis=0, ddof=1)
