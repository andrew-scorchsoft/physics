"""Referee's own check of the claimed reversed sign of the Sloan distances in Cosmicflows-4.
Shares no code with the galaxies team. usage: GALDATA=folder python3 -I cf4_sign.py"""
import os, numpy as np, pandas as pd
from scipy.integrate import quad
from scipy.interpolate import interp1d
from scipy.spatial import cKDTree
D = os.environ['GALDATA']; c = 299792.458; rng = np.random.default_rng(2)
def load(f):
    L = [l.rstrip('\n') for l in open(f) if l.strip() and l[0] != '#']; h = L[0].split('\t')
    return pd.DataFrame([l.split('\t') for l in L[3:]], columns=h).apply(pd.to_numeric, errors='coerce')
cf = load(D+'/other/cf4.tsv'); six = load(D+'/other/sixdf.tsv')
h = open(D+'/howlett/SDSS_PV_public.dat').readline().strip('# \n').split()
pv = pd.read_csv(D+'/howlett/SDSS_PV_public.dat', sep=r'\s+', comment='#', names=h, header=None)
g = np.linspace(0, .3, 301); q = np.array([quad(lambda x: 1/np.sqrt(.31*(1+x)**3+.69), 0, z)[0] for z in g])
DM = interp1d(g, q, kind='cubic'); mod = lambda z: 5*np.log10(DM(z)*c/75*(1+z))+25
xyz = lambda a, d: np.c_[np.cos(np.radians(d))*np.cos(np.radians(a)), np.cos(np.radians(d))*np.sin(np.radians(a)), np.sin(np.radians(d))]
def fit(y, *X):
    A = np.c_[tuple([np.ones(len(y))]+[np.asarray(x) for x in X])]; b = np.linalg.lstsq(A, y, rcond=None)[0]; r = y-A@b
    e = np.sqrt(np.diag(np.linalg.inv(A.T@A))*r.var(ddof=A.shape[1])); return b, e, r
m = cf.merge(pv, on='PGC'); m = m[np.isfinite(m.DMfp)]
off = m.DMfp-mod(m.zcmb); k = abs(off) < 2; m, off = m[k], off[k]
print('A. Sloan galaxies matched by PGC number:', len(m))
for lab, y in (('listed modulus minus modulus from redshift', off),):
    b, e, r = fit(y, m['logdist_corr']); print(f'   {lab} on source ratio: {b[1]:+.4f} +- {e[1]:.4f}, scatter {r.std():.4f}')
print('   correlation', round(np.corrcoef(off, m.logdist_corr)[0, 1], 5), '| only DMfp present, listed DM equals DMfp:', round(np.mean(abs(m.DM-m.DMfp) < .002), 3))
# B. Is the SOURCE itself the right way round? eta = log d(z)/d(true): bigger than the plane predicts -> nearer -> eta up with size r at fixed s, i
b, e, r = fit(m.logdist, m.r, m.s, m.i); print(f'B. source ratio on (log size, log star speed, log brightness): {b[1:].round(3)}')
b, e, r = fit(off, m.r, m.s, m.i); print(f'   listed CF4 offset on the same: {b[1:].round(3)}  (a true distance must FALL with size: about -5 x the line above)')
# C. same galaxies measured by both surveys: the two sources should agree in sign, and so should their CF4 entries
d, i = cKDTree(xyz(six.RAJ2000, six.DEJ2000)).query(xyz(m.RA, m.Dec)); j = d < np.radians(5/3600); e6 = six['log(Dz/DH)'].values[i[j]]; mm = m[j]
print(f'C. galaxies in both Sloan and 6dF source lists: {j.sum()}; source ratios correlate {np.corrcoef(mm.logdist_corr, e6)[0,1]:+.3f}; listed CF4 offset v 6dF ratio {np.corrcoef(off[j], e6)[0,1]:+.3f}')
# D. an outside judge: other distance methods in the SAME Cosmicflows group (never used the Sloan plane)
other = {}
for col in ('DMsnIa', 'DMtf', 'DMsbf'):
    o = cf[np.isfinite(cf[col]) & (cf.Vcmb > 3000)].copy(); gv = cf.groupby('1PGC').Vcmb.median(); o['x'] = o[col]-mod(o['1PGC'].map(gv)/c); o = o[abs(o.x) < 1.5]; o['x'] -= o.x.median(); other[col] = o.groupby('1PGC').x.agg(['mean', 'count'])
s = m.assign(off=off-off.median(), eta=-5*(m.logdist_corr-m.logdist_corr.median())); 
for nm, sel in (('SDSS', s),):
    a = sel.groupby('1PGC').agg(listed=('off', 'mean'), flipped=('eta', 'mean'), n=('off', 'count'))
    for col, o in other.items():
        t = a.join(o, how='inner'); w = np.sqrt(t.n*t['count']); 
        for v in ('listed', 'flipped'):
            f = lambda u: np.average((u[v]-np.average(u[v], weights=np.sqrt(u.n*u['count'])))*(u['mean']), weights=np.sqrt(u.n*u['count'])); o0 = f(t); bs = np.std([f(t.iloc[rng.integers(0, len(t), len(t))]) for _ in range(500)])
            print(f'D. {nm} {v:8s} v {col:7s}: groups {len(t):4d}, covariance {o0:+.4f} +- {bs:.4f} mag^2 ({o0/bs:+.1f} sigma; a real distance gives +)')
x = six.copy(); d, i = cKDTree(xyz(cf.RAJ2000, cf.DEJ2000)).query(xyz(x.RAJ2000, x.DEJ2000)); x = x[d < np.radians(5/3600)]; y = cf.iloc[i[d < np.radians(5/3600)]]; vv = x.czgr.fillna(x.czgal).values/c
u = y.DMfp.values-mod(vv); k = np.isfinite(u) & (abs(u) < 2) & np.isfinite(x['log(Dz/DH)'].values); b, e, r = fit(u[k], x['log(Dz/DH)'].values[k]); print(f'E. 6dF: listed offset on source ratio {b[1]:+.3f} +- {e[1]:.3f}, n={k.sum()}, robust scatter {1.4826*np.median(abs(r)):.4f}')
t = pd.DataFrame({'g': y['1PGC'].values[k], 'off': u[k]}).groupby('g').off.agg(['mean', 'count']); t.columns = ['listed', 'n']
for col, o in other.items():
    q_ = t.join(o, how='inner')
    if len(q_) < 20: continue
    f = lambda u: np.average((u.listed-np.average(u.listed, weights=np.sqrt(u.n*u['count'])))*u['mean'], weights=np.sqrt(u.n*u['count'])); o0 = f(q_); bs = np.std([f(q_.iloc[rng.integers(0, len(q_), len(q_))]) for _ in range(500)]); print(f'F. 6dF listed v {col}: groups {len(q_)}, covariance {o0:+.4f} +- {bs:.4f} ({o0/bs:+.1f} sigma)')
