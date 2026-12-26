"""Shared code: read the catalogues and the motion maps, and compute the slope defined in PREDICTION.md."""
import os, numpy as np
D = os.environ['FLOWDATA']; C = 299792.458; OM, H0 = 0.31, 75.
_z = np.linspace(0, .25, 20001); _i = 1/np.sqrt(OM*(1+_z)**3+1-OM); _d = np.r_[0, np.cumsum((_i[1:]+_i[:-1])/2*np.diff(_z))]*C/H0  # comoving distance, Mpc
dist = lambda z: np.interp(z, _z, _d)
modulus = lambda z: 5*np.log10(dist(z)*(1+z))+25
def num(s):
    try: return float(s)
    except ValueError: return np.nan
def tsv(name):
    L = [l.rstrip('\n').split('\t') for l in open(f'{D}/cat/{name}') if l.strip() and l[0] != '#']; h = L[0]
    return {n: np.array([num(r[i]) for r in L[3:]]) for i, n in enumerate(h) if n not in ('6dFGS', 'SimbadName')}
def howlett():
    f = open(f'{D}/cat/SDSS_PV_public.dat'); h = f.readline().strip('# \n').split(); R = [l.split() for l in f]
    return {n: np.array([num(r[h.index(n)]) for r in R]) for n in ('PGC', 'zcmb', 'zcmb_group', 'NgroupT17', 'logdist', 'logdist_corr', 'logdist_corr_err')}
def unit(lon, lat): a, b = np.radians(lon), np.radians(lat); return np.c_[np.cos(b)*np.cos(a), np.cos(b)*np.sin(a), np.sin(b)]
def grid(name):
    """Map as an array [x, y, z, (line-of-sight, vx, vy, vz)], with the cell order checked against the file's own coordinates."""
    p = f'{D}/maps/{name}.npy'
    if not os.path.exists(p):
        a = np.loadtxt(f'{D}/maps/{name}.txt', delimiter=',', skiprows=1); q = np.arange(129)*312.5-20000
        assert all(np.array_equal(a[:, i], g.ravel()) for i, g in enumerate(np.meshgrid(q, q, q, indexing='ij')))
        np.save(p, a[:, 3:].astype('f4').reshape(129, 129, 129, 4))
    return np.load(p, mmap_mode='r')
def look(g, sgl, sgb, v):
    """Line-of-sight speed in the nearest cell to redshift position v, NaN outside the map."""
    i = np.rint((unit(sgl, sgb)*v[:, None]+20000)/312.5).astype(int); ok = ((i >= 0) & (i < 129)).all(1); o = np.full(len(v), np.nan); o[ok] = g[tuple(i[ok].T)+(0,)]; return o
def predicted(v, vm): z = v/C; return np.log10(dist(z)/dist((1+z)/(1+vm/C)-1))
def cells(ra, dec):
    """Sky cells about 10 degrees on a side."""
    b = np.clip(np.floor((dec+90)/10), 0, 17); n = np.maximum(np.rint(36*np.cos(np.radians(b*10-85))), 1); return np.unique(b*100+np.floor(ra % 360/360*n), return_inverse=True)[1]
def design(x, z, extra=None): z = z-.04; A = np.c_[np.ones_like(x), x, z, z*z]; return A if extra is None else np.c_[A, extra]
def fit(y, e, A): w = 1/e; return np.linalg.lstsq(A*w[:, None], y*w, rcond=None)[0]
def slope(y, e, A, cell, n=1000, seed=1):
    """Weighted slope, and its error from resampling whole sky cells."""
    w = e**-2; k = cell.max()+1; m = A.shape[1]
    N = np.array([[np.bincount(cell, w*A[:, i]*A[:, j], k) for j in range(m)] for i in range(m)]).transpose(2, 0, 1); V = np.array([np.bincount(cell, w*A[:, i]*y, k) for i in range(m)]).T
    r = np.random.default_rng(seed).multinomial(k, np.ones(k)/k, n); B = np.linalg.solve(np.tensordot(r, N, 1), (r@V)[..., None])[:, 1, 0]
    return fit(y, e, A)[1], B.std(ddof=1), B
def samples():
    """Sloan and 6dF galaxies exactly as PREDICTION.md defines them, before the map is applied."""
    from scipy.spatial import cKDTree
    c = tsv('cf4.tsv'); s = tsv('sixdf.tsv'); fp = np.isfinite(c['DMfp']) & np.isfinite(c['e_DMfp']) & (c['Vcmb'] >= 3000) & (c['Vcmb'] <= 19900)
    d = cKDTree(unit(s['RAJ2000'], s['DEJ2000'])).query(unit(c['RAJ2000'], c['DEJ2000']))[0]
    return c, {'Sloan': fp & np.isin(c['PGC'], howlett()['PGC']), '6dF': fp & (d < 2*np.sin(np.radians(5/3600)/2))}
def ready(c, k, g, dm='DMfp', clip=True):
    """x, y, error, redshift and sky cell for one sample, after the prediction's cuts."""
    q = {n: v[k] for n, v in c.items()}; vm = look(g, q['SGL'], q['SGB'], q['Vcmb']); z = q['Vcmb']/C; y = (modulus(z)-q[dm])/5; x = predicted(q['Vcmb'], vm); j = np.isfinite(x)
    if clip: j &= abs(y-np.median(y[j])) <= .5
    q = {n: v[j] for n, v in q.items()}; return x[j], y[j], q['e_'+dm]/5, z[j], cells(q['RAJ2000'], q['DEJ2000']), q
