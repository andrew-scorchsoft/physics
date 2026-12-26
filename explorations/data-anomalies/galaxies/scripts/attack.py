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

# 4: was each galaxy's own redshift used where the group's should have been?
H_ = open(f'{DATA}/howlett/SDSS_PV_public.dat').readline().strip('# \n').split(); T = np.genfromtxt(f'{DATA}/howlett/SDSS_PV_public.dat', dtype=str); g = lambda n: T[:, H_.index(n)]; f = lambda n: g(n).astype(float)
c = tables.read('cf4.tsv'); ix = {int(a): r for r, a in enumerate(c['PGC'])}; r = np.array([ix.get(int(float(a)), -1) for a in g('PGC')]); ok = (r >= 0) & np.isfinite(c['DMfp'][r])
zc, zg, eta = f('zcmb'), f('zcmb_group'), f('logdist_corr'); zz = np.linspace(0, .2, 4001); E = np.sqrt(.31*(1+zz)**3+.69); dc = np.r_[0, np.cumsum(.5*(1/E[1:]+1/E[:-1])*np.diff(zz))]*C/75
dm = lambda zz_: 5*np.log10(np.interp(zz_, zz, dc)*(1+zz_)*1e5); u = f('NgroupT17') >= 10
for nm, zu in [('own redshift', zc), ('group redshift', zg)]:
    e = c['DMfp'][r]-(dm(zu)-5*eta); q = ok & u; v = e[q]; mad = 1.4826*np.median(abs(v-np.median(v))); out('4', f'Cosmicflows-4 distance minus (source catalogue ratio applied to {nm}), groups of 10+', f'typical scatter {mad:.4f} mag, share within 0.02 mag {np.mean(abs(v-np.median(v)) < .02):.2f} (n={q.sum()})')
x = c['DMfp'][r]-(dm(zg)-5*eta); yv = dm(zc)-dm(zg); q = ok & u & (abs(yv) > .02); out('4', 'slope of that leftover on (own minus group distance): 1 = own redshift used throughout', f'{np.polyfit(yv[q], x[q], 1)[0]:.3f}')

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
s15('wiggle strength, everything', lambda b: b); s15('dropping the inner 1 disc length', cut(1)); s15('dropping the inner 2 disc lengths', cut(2)); s15('no bulge', lambda b: b if b['rc'][5].max() == 0 else None); s15('with bulge', lambda b: b if b['rc'][5].max() > 0 else None); s15('best data only (Q=1)', lambda b: b if b['Q'] == 1 else None); sparc.load = L0
with open(f'{HERE}/results/attack.csv', 'w', newline='') as fh: w = csv.writer(fh); w.writerow(['claim', 'check', 'result']); w.writerows(rows)
