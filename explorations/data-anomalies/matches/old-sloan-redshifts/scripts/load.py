"""Read the DESI file and the Sloan tables, cut and match them as PREDICTION.md says. Set DATA as in fetch.sh."""
import os, glob, numpy as np
from scipy.spatial import cKDTree
C = 299792.458
BINS = [(1.0, 1.4), (1.4, 1.6), (1.6, 1.8), (1.8, 1.9), (1.9, 2.1)]
W = dict(L='S1', B='u1', I='>i2', J='>i4', K='>i8', E='>f4', D='>f8')

def fits(path, want):
    """Small reader for the one binary table in a DESI file (astropy isn't needed)."""
    off = 0; f = open(path, 'rb')
    for _ in range(2):
        h = {}; f.seek(off); end = False
        while not end:
            b = f.read(2880).decode('ascii'); off += 2880
            for i in range(0, 2880, 80):
                c = b[i:i+80]
                if c[:8].strip() == 'END': end = True; break
                if c[8:10] == '= ': h[c[:8].strip()] = c[10:].split('/')[0].strip().strip("'").strip()
    t = []
    for i in range(1, int(h['TFIELDS'])+1):
        q = h[f'TFORM{i}']; n = int(q[:-1] or 1); n0 = h[f'TTYPE{i}']
        t.append((n0, f'S{n}') if q[-1] == 'A' else (n0, W[q[-1]]) if n == 1 else (n0, W[q[-1]], (n,)))
    t = np.dtype(t); assert t.itemsize == int(h['NAXIS1'])
    m = np.memmap(path, t, 'r', off, int(h['NAXIS2']))
    return {k: np.array(m[k]).astype(m[k].dtype.newbyteorder('=')) for k in want}

def unit(ra, dec):
    a, d = np.radians(ra), np.radians(dec); return np.c_[np.cos(d)*np.cos(a), np.cos(d)*np.sin(a), np.sin(d)]

def desi(files=('sv3b',)):
    want = 'TARGETID HEALPIX Z ZERR ZWARN SPECTYPE DELTACHI2 COADD_FIBERSTATUS TARGET_RA TARGET_DEC ZCAT_PRIMARY FIBERFLUX_R FLUX_G FLUX_R FLUX_Z EBV COEFF TSNR2_BGS'.split()
    p = [fits(f"{os.environ['DATA']}/desi/{f}.fits", want) for f in files]
    d = {k: np.concatenate([q[k] for q in p]) for k in want}
    good = (d['ZWARN'] == 0) & (np.char.strip(d['SPECTYPE']) == b'GALAXY') & (d['DELTACHI2'] > 40) & (d['COADD_FIBERSTATUS'] == 0) & (d['ZCAT_PRIMARY'] == b'T')
    d = {k: v[good] for k, v in d.items()}
    _, i = np.unique(d['TARGETID'], return_index=True)      # one row per target, also across files
    return {k: v[i] for k, v in d.items()}, len(good)

def sloan():
    a = []
    for f in sorted(glob.glob(os.environ['DATA']+'/sloan/s*.csv')):
        n = open(f).readlines()[1].strip().split(',')
        a.append(np.genfromtxt(f, delimiter=',', skip_header=2, usecols=[i for i, k in enumerate(n) if k != 'instrument']))
    a = np.vstack(a); n = [k for k in n if k != 'instrument']; s = dict(zip(n, a.T))
    _, i = np.unique(s['plate']*1e10+s['mjd']*1e4+s['fiberid'], return_index=True); s = {k: v[i] for k, v in s.items()}
    assert s['plate'].max() <= 3100 and s['z'].min() >= .02 and s['z'].max() <= .15
    return s

def matched(files=('sv3b',), shift=0.):
    """Mutual nearest pairs within 1 arcsecond. shift (degrees) moves DESI in declination, to count chance matches."""
    d, nraw = desi(files); s = sloan()
    u, v = unit(d['TARGET_RA'], d['TARGET_DEC']+shift), unit(s['ra'], s['dec'])
    r, i = cKDTree(v).query(u); _, j = cKDTree(u).query(v)
    k = (r < np.radians(1/3600)) & (j[i] == np.arange(len(u)))
    m = {**{q: x[k] for q, x in d.items()}, **{q: x[i[k]] for q, x in s.items()}}
    m['sep'] = np.degrees(r[k])*3600; m['patch'] = m['HEALPIX']//64   # HEALPIX is nside 64, nested; //64 gives nside 8
    return m, (nraw, len(d['Z']), len(s['z']))

def gap(zd, zs): return C*(zd-zs)/(1+zs)
def cut(y):
    """Drop over 200 km/s, then clip once at 4 times the scatter. Call it on one bin at a time."""
    y = y[abs(y) < 200]; m = np.median(y); return y[abs(y-m) < 4*1.4826*np.median(abs(y-m))]
def inbin(q, b): return (q >= b[0]) & (q < b[1])
def stat(y, q, old=BINS[-1], young=BINS[0]): return cut(y[inbin(q, old)]).mean()-cut(y[inbin(q, young)]).mean()
def boot(f, patch, n=1000, seed=1):
    """Spread of f(rows) when whole sky patches are drawn with replacement."""
    rng = np.random.default_rng(seed); g = [np.flatnonzero(patch == p) for p in np.unique(patch)]
    return np.std([f(np.concatenate([g[i] for i in rng.integers(0, len(g), len(g))])) for _ in range(n)], axis=0, ddof=1)
