"""Loading, matching and resampling for the P16 and P17 tests. Set DATA to the folder with the downloads."""
import os, glob, gzip, numpy as np, pandas as pd
from scipy.spatial import cKDTree
D = os.environ['DATA']; C = 299792.458; KEY = ['plate', 'mjd', 'fiberid']; W = dict(A='S', J='>i4', E='>f4', D='>f8', I='>i2', K='>i8')
def unit(ra, dec):
    a, d = np.radians(np.asarray(ra, float)), np.radians(np.asarray(dec, float)); return np.c_[np.cos(d)*np.cos(a), np.cos(d)*np.sin(a), np.sin(d)]
def mutual(u, v, arcsec):
    """Rows (i of u, j of v) that are each other's nearest, within arcsec."""
    r, j = cKDTree(v).query(u); _, i = cKDTree(u).query(v); k = np.flatnonzero((r < np.radians(arcsec/3600)) & (i[j] == np.arange(len(u)))); return k, j[k]
def desi(name, dchi):
    a = np.load(f'{D}/{name}.npy'); n0 = len(a)
    a = a[(a['ZWARN'] == 0) & (np.char.strip(a['SPECTYPE']) == b'GALAXY') & (a['DELTACHI2'] > dchi) & (a['COADD_FIBERSTATUS'] == 0)]; n1 = len(a)
    a = a[np.argsort(-a['DELTACHI2'], kind='stable')]; _, i = np.unique(a['TARGETID'], return_index=True); print(f'{name}: {n0} rows kept from the stream, {n1} good, {len(i)} different targets'); return a[i]
def sloan7():
    a = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(D+'/d7/s*.csv'))], ignore_index=True).drop_duplicates(KEY).reset_index(drop=True)
    b = pd.concat([pd.read_csv(f, skiprows=1) for f in sorted(glob.glob(D+'/d18/a*.csv'))], ignore_index=True).drop_duplicates(KEY); b = b.rename(columns=dict(ra='ra18', dec='dec18'))
    return a.merge(b, on=KEY, how='left'), b
def clusters():
    r = [l.rstrip('\n').split('\t') for l in open(D+'/gmbcg.tsv') if l[:1] not in '#\n'][3:]
    def f(x):
        try: return float(x)
        except ValueError: return np.nan
    return pd.DataFrame([[f(x[i]) for i in (3, 4, 5, 7, 23, 24)] for x in r], columns='ra dec zph zsp ng ngw'.split())
def distance(z):
    """Angular-diameter distance in Mpc for H0 = 70, matter 0.3, flat."""
    g = np.linspace(0, 1, 5001); y = 1/np.sqrt(.3*(1+g)**3+.7); return C/70*np.interp(z, g, np.r_[0, np.cumsum((y[1:]+y[:-1])/2*np.diff(g))])/(1+np.asarray(z))
def cmass():
    o = []
    for cap, k in enumerate(('North', 'South')):
        b = gzip.open(f'{D}/cmass_{k}.fits.gz').read(); p = 0
        for _ in range(2):
            h = {}; end = False
            while not end:
                for i in range(0, 2880, 80):
                    c = b[p+i:p+i+80].decode('ascii')
                    if c[:8].strip() == 'END': end = True; break
                    if c[8:10] == '= ': h[c[:8].strip()] = c[10:].split('/')[0].strip().strip("'").strip()
                p += 2880
        t = []
        for i in range(1, int(h['TFIELDS'])+1):
            q, n0 = h[f'TFORM{i}'], h[f'TTYPE{i}']; n = int(q[:-1] or 1); t.append((n0, f'S{n}') if q[-1] == 'A' else (n0, W[q[-1]]) if n == 1 else (n0, W[q[-1]], (n,)))
        t = np.dtype(t); assert t.itemsize == int(h['NAXIS1']); a = np.frombuffer(b, t, int(h['NAXIS2']), p); f = {c: a[c].astype(t[c].newbyteorder('=').base) for c in 'RA DEC Z IMATCH PLATE MJD FIBERID WEIGHT_CP WEIGHT_NOZ WEIGHT_SYSTOT'.split()}
        cm = a['FRACPSF']*a['DEVFLUX']+(1-a['FRACPSF'])*a['EXPFLUX']
        with np.errstate(all='ignore'):
            for j, x in enumerate('ugriz'): f['cm_'+x] = 22.5-2.5*np.log10(cm[:, j])-a['EXTINCTION'][:, j]; f['mo_'+x] = 22.5-2.5*np.log10(a['MODELFLUX'][:, j])-a['EXTINCTION'][:, j]
        f['cap'] = np.full(len(a), cap); o.append(pd.DataFrame(f))
    return pd.concat(o, ignore_index=True)
def resample(num, den, group, n=1000, seed=1):
    """Error on sum(num)/sum(den) when whole groups are drawn with replacement. num and den may have several columns."""
    _, g = np.unique(group, return_inverse=True); m = g.max()+1; f = lambda x: np.stack([np.bincount(g, c, m) for c in np.atleast_2d(np.asarray(x, float).T)]); A, B = f(num), f(den); rng = np.random.default_rng(seed); o = []
    for _ in range(n):
        w = np.bincount(rng.integers(0, m, m), minlength=m); o.append((A@w)/(B@w))
    return np.array(o)
