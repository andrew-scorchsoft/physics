"""Referee's own version of the motion test: Cosmicflows-4 against motions predicted from the 2M++ map.
Differences from the tester's code: smooth (trilinear) map lookup, slope fitted by jackknife over sky cells, listed and source values side by side,
own and group redshifts. After-the-fact, so it can't change the locked verdict. usage: FLOWDATA=folder python3 -I flow_own.py"""
import os, numpy as np, pandas as pd
from scipy.ndimage import map_coordinates
D = os.environ['FLOWDATA']; c = 299792.458
def load(f):
    L = [l.rstrip('\n') for l in open(f) if l.strip() and l[0] != '#']; h = L[0].split('\t')
    return pd.DataFrame([l.split('\t') for l in L[3:]], columns=h).apply(pd.to_numeric, errors='coerce')
cf = load(D+'/cat/cf4.tsv'); six = load(D+'/cat/sixdf.tsv')
h = open(D+'/cat/SDSS_PV_public.dat').readline().strip('# \n').split(); pv = pd.read_csv(D+'/cat/SDSS_PV_public.dat', sep=r'\s+', comment='#', names=h, header=None)
z = np.linspace(0, .2, 4001); f = 1/np.sqrt(.31*(1+z)**3+.69); R = np.r_[0, np.cumsum((f[1:]+f[:-1])/2*np.diff(z))]*c/75
r_of = lambda q: np.interp(q, z, R); mod = lambda q: 5*np.log10(r_of(q)*(1+q))+25
def xyz(a, d): a, d = np.radians(a), np.radians(d); return np.c_[np.cos(d)*np.cos(a), np.cos(d)*np.sin(a), np.sin(d)]
def vmap(name):
    p = np.load(D+f'/maps/{name}.npy', mmap_mode='r'); return np.array(p[..., 0], float)
def look(G, sgl, sgb, cz):
    p = (xyz(sgl, sgb)*np.asarray(cz)[:, None]+20000)/312.5; bad = ~np.isfinite(G); a = map_coordinates(np.where(bad, 0, G), p.T, order=1, cval=0); w = map_coordinates((~bad).astype(float), p.T, order=1, cval=0); return np.where(w > .5, a/np.maximum(w, .5), np.nan)
def slope(x, y, e, zz, cell):
    A = np.c_[x, np.ones(len(x)), zz, zz**2]/e[:, None]; b = lambda k: np.linalg.lstsq(A[k], (y/e)[k], rcond=None)[0][0]; s = b(np.ones(len(x), bool)); u = np.unique(cell)
    j = np.array([b(cell != q) for q in u]); return s, np.sqrt((len(u)-1)/len(u)*((j-j.mean())**2).sum())
def cell(ra, dec): b = np.floor((np.asarray(dec)+90)/10).astype(int); n = np.maximum(1, np.round(36*np.cos(np.radians(b*10-85)))); return b*100+np.floor((np.asarray(ra) % 360)/360*n)
m = cf.merge(pv[['PGC', 'zcmb', 'zcmb_group', 'logdist_corr', 'logdist_corr_err', 'NgroupT17']], on='PGC'); m = m[np.isfinite(m.DMfp)]
from scipy.spatial import cKDTree
fp = cf[np.isfinite(cf.DMfp)]; d, i = cKDTree(xyz(six.RAJ2000, six.DEJ2000)).query(xyz(fp.RAJ2000, fp.DEJ2000)); s = fp[d < np.radians(5/3600)].copy(); q = six.iloc[i[d < np.radians(5/3600)]]
s['zcmb'] = q.czgal.values/c; s['zcmb_group'] = q.czgr.fillna(q.czgal).values/c; s['logdist_corr'] = q['log(Dz/DH)'].values
for mp in ('2MPP_redshift', '2MRS_redshift'):
    G = vmap(mp)
    if mp.startswith('2MRS'): G = np.where(abs(G) > 2000, np.nan, G)
    for nm, t in (('Sloan', m), ('6dF', s)):
        for zn in ('zcmb', 'zcmb_group'):
            zz = t[zn].values; v = look(G, t.SGL, t.SGB, zz*c); x = np.log10(r_of(zz)/r_of((1+zz)/(1+v/c)-1)); e = t.e_DMfp.values/5
            for yn, y in (('as listed in CF4', (mod(zz)-t.DMfp.values)/5), ('source ratio', t.logdist_corr.values)):
                k = np.isfinite(x+y+e) & (zz*c > 3000) & (zz*c < 19900); k &= abs(y-np.median(y[k])) < .5
                b, eb = slope(x[k], y[k], e[k], zz[k], cell(t.RAJ2000, t.DEJ2000)[k]); print(f'{mp[:4]} {nm:5s} {"own  " if zn == "zcmb" else "group"} redshift, {yn:16s}: slope {b:+.3f} +- {eb:.3f}  n={k.sum()}')
