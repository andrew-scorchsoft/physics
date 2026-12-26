"""Ordinary explanations for the claims that survived. All data; nothing here is a new claim test."""
import csv, numpy as np
from scipy.spatial import cKDTree
import common, manga, sdss, tables, sparc
from common import *
np.seterr(all='ignore'); rows = []
def out(claim, check, res): rows.append([claim, check, res]); print(f'{claim}: {check}: {res}', flush=True)
def ms(v): v = v[np.isfinite(v)]; v = v[clip(v)]; return f'{v.mean():+.1f}+-{v.std()/len(v)**.5:.1f} (n={len(v)})'

# 1-3: the type-dependent redshift offset
m, p3, P, hi, H = manga.load('all'); d = sdss.load('all'); z = m['nsa_z']; ds, i = cKDTree(unit(d['ra'], d['dec'])).query(unit(m['objra'], m['objdec']))
y = C*(m['stellar_z']-d['z'][i])/(1+z); k = (ds < np.radians(3/3600)) & (abs(C*(z-d['z'][i])) < 200) & (abs(y) < 200) & (m['snr_med_r'] > 5); D4, s, ew = m['dn4000'], m['stellar_sigma_1re'], m['ewha']
for a, b in [(1, 1.4), (1.4, 1.6), (1.6, 1.8), (1.8, 1.9), (1.9, 2.1)]: out('1-3', f'new minus old redshift (km/s), old-star index D4000 {a}-{b}', ms(y[k & (D4 >= a) & (D4 < b)]))
q = k & (ew < 1)
for a, b in [(50, 100), (100, 150), (150, 200), (200, 250), (250, 400)]: out('1-3', f'same, galaxies without gas glow, star speed {a}-{b} km/s', ms(y[q & (s >= a) & (s < b)]))
for a, b in [(.02, .04), (.04, .06), (.06, .08), (.08, .15)]: out('1-3', f'same, no gas glow, star speed 150-250, redshift {a}-{b}', ms(y[q & (s > 150) & (s < 250) & (z >= a) & (z < b)]))
for a, b in [(0, 52000), (52000, 52700), (52700, 53400), (53400, 60000)]: out('1-3', f'same, no gas glow, old spectrum taken on days {a}-{b}', ms(y[q & (d['mjd'][i] >= a) & (d['mjd'][i] < b)]))
out('1-3', 'typical quoted error of the old redshift (km/s)', f'{np.median(d["zErr"][i][q])*C:.1f}')
j = np.where(H >= 0)[0]; h = hi[H[j]]; w = (h['snr'] > 6) & (h['wf50'] > 40) & (h['confprob'] < .1); j, h = j[w], h[w]
for nm, c in [('young stars, D4000 < 1.4', D4[j] < 1.4), ('middle, 1.4-1.7', (D4[j] >= 1.4) & (D4[j] < 1.7)), ('old stars, over 1.7', D4[j] >= 1.7)]:
    out('1-3', f'radio referee, {nm}: radio minus old / radio minus new', ms((h['vhi']-C*z[j])[c & (abs(h['vhi']-C*z[j]) < 150)])+' / '+ms((h['vhi']-C*m['stellar_z'][j])[c & (abs(h['vhi']-C*m['stellar_z'][j]) < 150)]))

# 4: how were the SDSS and 6dF ratios turned into Cosmicflows-4 distances?  ratio = log10(d from redshift / true d), so the
# source papers' own formula (Howlett+ 2022, eq. 6) is: distance modulus = modulus(redshift) - 5 x ratio.
zz = np.linspace(0, .25, 5001); E = np.sqrt(.31*(1+zz)**3+.69); dc = np.r_[0, np.cumsum(.5*(1/E[1:]+1/E[:-1])*np.diff(zz))]*C/75
dm = lambda v: 5*np.log10(np.interp(v, zz, dc)*(1+v)*1e5); mad = lambda v: 1.4826*np.median(abs(v-np.median(v)))
def ols(y, X): A = np.c_[np.ones(len(y)), X]; b = np.linalg.lstsq(A, y, rcond=None)[0]; return b, y-A@b
c = tables.read('cf4.tsv'); N_ = open(f'{DATA}/howlett/SDSS_PV_public.dat').readline().strip('# \n').split(); T = np.genfromtxt(f'{DATA}/howlett/SDSS_PV_public.dat', dtype=str); f = lambda n: T[:, N_.index(n)].astype(float)
ix = {int(a): r for r, a in enumerate(c['PGC'])}; r = np.array([ix.get(int(float(a)), -1) for a in T[:, 0]]); ok = (r >= 0) & np.isfinite(c['DMfp'][r]); y = c['DMfp'][r][ok]
for nm, v in [('own redshift', f('zcmb')), ('group redshift', f('zcmb_group'))]:
    b, e = ols(y-dm(v[ok]), f('logdist_corr')[ok][:, None]); out('4', f'SDSS galaxies: coefficient of the source ratio in the Cosmicflows-4 modulus, using {nm} (formula says -5)', f'{b[1]:+.3f}, leftover scatter {mad(e):.4f} mag (n={ok.sum()})')
b, e = ols(y, np.c_[dm(f('zcmb')[ok])-dm(f('zcmb_group')[ok]), dm(f('zcmb_group')[ok]), f('logdist_corr')[ok]]); out('4', 'SDSS galaxies: weight on own rather than group redshift (0 = group, 1 = own)', f'{b[1]:.2f}')
L = [l.rstrip('\n').split('\t') for l in open(f'{DATA}/other/sixdf.tsv') if l.strip()]; num = lambda x: float(x) if x.strip() else np.nan
R = np.array([[num(x) for x in l] for l in L[3:] if len(l) == 6]); fp = np.where(np.isfinite(c['DMfp']))[0]
dd, i6 = cKDTree(unit(c['RAJ2000'][fp], c['DEJ2000'][fp])).query(unit(R[:, 0], R[:, 1])); q = dd < np.radians(5/3600); i6 = fp[i6[q]]; R = R[q]
for nm, v in [('own redshift', R[:, 2]), ('group redshift', np.where(np.isfinite(R[:, 3]), R[:, 3], R[:, 2]))]:
    y6 = c['DMfp'][i6]-dm(v/C); g6 = np.isfinite(y6+R[:, 4]) & (abs(y6) < 2); b, e = ols(y6[g6], R[g6, 4][:, None]); out('4', f'6dF galaxies: the same coefficient, using {nm}', f'{b[1]:+.3f}, leftover scatter {mad(e):.4f} mag (n={g6.sum()})')
# the published group table built from those distances
G = {}
for l in open(f'{DATA}/other/cf4g.tsv'):
    q = l.rstrip('\n').split('\t')
    if q[0].strip().isdigit(): G[int(q[0])] = (int(q[1]), num(q[2]))
o1 = np.array([G.get(int(float(a)), (0, np.nan)) for a in T[:, 0]]); q = (o1[:, 0] == 1); y1 = o1[:, 1]-dm(f('zcmb')); q &= np.isfinite(y1) & (abs(y1) < 2); b, e = ols(y1[q], f('logdist_corr')[q][:, None])
out('4', 'group table, groups holding one SDSS galaxy: the same coefficient', f'{b[1]:+.3f}, leftover scatter {mad(e):.4f} mag (n={q.sum()})')
# the same check without the source catalogue: at a fixed redshift, star speed and surface brightness a bigger-looking galaxy must be nearer
et = np.where((d['velDisp'] > 70) & (d['velDisp'] < 420))[0]; w = np.where(np.isfinite(c['DMfp']) & (c['Vcmb'] > 6000))[0]
dd, i = cKDTree(unit(d['ra'][et], d['dec'][et])).query(unit(c['RAJ2000'][w], c['DEJ2000'][w])); q = dd < np.radians(3/3600); w = w[q]; i = et[i[q]]; zc = c['Vcmb'][w]/C
th = np.log10(d['rdv'][i]*np.sqrt(d['abdv'][i])); mu = d['mdv'][i]-d['er'][i]+5*th; y = c['DMfp'][w]-dm(zc); q = np.isfinite(y+th+mu) & (abs(y) < 2); b, e = ols(y[q], np.c_[th, np.log10(d['velDisp'][i]), mu, zc][q])
out('4', 'raw SDSS photometry: change of Cosmicflows-4 modulus with log apparent size and log star speed (must be about -5 and +6)', f'{b[1]:+.2f} and {b[2]:+.2f} (n={q.sum()})')
# an outside referee: spiral galaxies nearby in space, whose distances come from another method
z = c['Vcmb']/C; pos = unit(c['RAJ2000'], c['DEJ2000'])*np.interp(np.clip(z, 0, .2), zz, dc)[:, None]; hub = dm(np.clip(z, .001, .2)); north = c['DEJ2000'] > -3.7; rng = np.random.default_rng(1)
def lo(col):
    y = c[col]-hub; k = np.isfinite(y) & (c['Vcmb'] > 2500) & (abs(y) < 2.5); v = np.clip(z, 0, .12); y = y.copy(); y[k] = ols(y[k], np.c_[v, v**2][k])[1]; return y, k
(ya, ka_), (yb, kb_) = lo('DMtf'), lo('DMfp')
for nm, me in [('north (SDSS)', north), ('south (6dF)', ~north)]:
    ka, kb = np.where(ka_ & me)[0], np.where(kb_ & me)[0]; nb = [[q for q in l if kb[q] != i] for l, i in zip(cKDTree(pos[kb]).query_ball_point(pos[ka], 20), ka)]
    j = [i for i, l in enumerate(nb) if len(l) > 2]; mm = np.array([yb[kb[nb[i]]].mean() for i in j]); u = ya[ka[j]]; ww = np.minimum(np.sqrt([len(nb[i]) for i in j]), 5); g = np.unique(cell(c['RAJ2000'][ka[j]], c['DEJ2000'][ka[j]], 15), return_inverse=True)[1]
    A, B = np.bincount(g, ww*u*mm), np.bincount(g, ww*mm*mm); s_ = rng.integers(0, len(A), (3000, len(A))); out('4', f'spiral distances against the elliptical distances around them within 20 Mpc, {nm} (should be positive)', f'slope {A.sum()/B.sum():+.2f} +- {(A[s_].sum(1)/B[s_].sum(1)).std():.2f} (n={len(j)})')

# 5: wiggles
L0 = sparc.load
def s15(nm, fn):
    def load(h):
        o = {}
        for a, b in L0('all').items():
            b = fn(dict(b))
            if b is not None: o[a] = b
        return o
    sparc.load = load; common.ONLY = {'S15'}; common.LOG.clear(); sparc.NSIM = 300; sparc.main('all halves'); out('5', nm, common.LOG[0][4]+f', p={common.LOG[0][5]}, n={common.LOG[0][3]}')
def cut(fr):
    def f(b): rc = b['rc']; b['rc'] = rc[:, rc[0] > fr*b['Rd']]; return b if b['rc'].shape[1] >= 5 else None
    return f
s15('wiggle strength, everything', lambda b: b); s15('dropping the inner 1 disc length', cut(1)); s15('dropping the inner 2 disc lengths', cut(2)); s15('no bulge', lambda b: b if b['rc'][5].max() == 0 else None); s15('with bulge', lambda b: b if b['rc'][5].max() > 0 else None); s15('best data only (Q=1)', lambda b: b if b['Q'] == 1 else None)
sparc.load = L0; nu, de = [], []
for g in L0('all').values():
    if g['Q'] == 3 or g['inc'] < 30 or g['rc'].shape[1] < 12: continue
    t, res, gb, sig, _ = sparc.fit(g); x = np.log(g['rc'][0]); sm = lambda q: np.polyval(np.polyfit(x, q, 3), x); pr = np.log10(sparc.rar(gb)); go = 10**(pr+sm(res)); halo = 10**sm(np.log10(np.clip(go-gb, .02*go, None))); lo_ = np.log10(gb+halo); w = pr-sm(pr); nu.append((lo_-sm(lo_))@w); de.append(w@w)
nu, de = np.array(nu), np.array(de); cc = np.minimum(1, np.median(de)*3/de); out('5', 'strength expected if the unseen part is perfectly smooth (a plain dark halo)', f'{(cc*nu).sum()/(cc*de).sum():.2f}')
# 7: neighbours sharing line width: is it just crowded places and shared distances?
a = tables.read('alfalfa.tsv'); a = tables.sub(a, (a['HI'] == 1) & (a['Dist'] > 15) & (a['W50'] > 30) & np.isfinite(a['logMHI'])); X = unit(a['_RAJ2000'], a['_DEJ2000'])*a['Dist'][:, None]; e = binresid(np.log10(a['W50']), np.c_[np.log10(a['Dist']), a['logMHI'], np.log10(a['rms'])]); t = cKDTree(X); nb = np.array([len(l)-1 for l in t.query_ball_point(X, 1.5)])
for lo_, hi_ in [(0, 1), (1, 3), (3, 8), (8, 20), (20, 999)]: k = (nb >= lo_) & (nb < hi_); out('7', f'line-width leftover for galaxies with {lo_}-{hi_-1} hydrogen neighbours within 1.5 Mpc', f'{e[k].mean():+.4f} +- {e[k].std()/k.sum()**.5:.4f} dex (n={k.sum()})')
p = t.query_pairs(1.5, output_type='ndarray'); u, v = p[(nb[p] < 8).all(1)].T; pp = e[u]*e[v]/e.var(); out('7', 'pair correlation away from crowded places (fewer than 8 neighbours)', f'{pp.mean():+.3f} +- {pp.std()/len(pp)**.5:.3f} (n={len(pp)})')
# 8: sky dipole of early-type star speeds: does it need the colours?
xx = sdss.load; common.ONLY = {'G8c'}; common.LOG.clear(); sdss.main('all'); out('8', 'dipole with colour used, all data', common.LOG[0][4]+f', p={common.LOG[0][5]}')
def nocol(h): q = dict(xx(h)); q['dg'] = q['dr']+.8+1e-3*np.random.default_rng(1).normal(size=len(q['dr'])); return q
sdss.load = nocol; common.LOG.clear(); sdss.main('all'); out('8', 'same without using colour', common.LOG[0][4]+f', p={common.LOG[0][5]}'); sdss.load = xx
with open(f'{HERE}/results/attack.csv', 'w', newline='') as fh: w = csv.writer(fh); w.writerow(['claim', 'check', 'result']); w.writerows(rows)
