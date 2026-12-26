"""Looking for ordinary causes. Everything here was chosen AFTER seeing the main result, so it can't change the verdict.
Needs GALDATA (see ../../galaxies/SOURCES.md) for the hydrogen survey (ALFALFA) and MaNGA."""
import os, sys, numpy as np, load as L
from scipy.spatial import cKDTree
np.seterr(all='ignore'); OLD, YOUNG = L.BINS[-1], L.BINS[0]; rows = ['question,group,mean_kms,error_kms,n']
m, _ = L.matched(); q, sv, p = m['d4000_n'], m['velDisp'], m['patch']; y = L.gap(m['Z'], m['z'])
def out(a, b, v, e, n=''): print(f'{a} | {b}: {v:+.2f} +- {e:.2f} n={n}'); rows.append(f'{a},{b},{v:.2f},{e:.2f},{n}')
def mean(a, b, v):
    c = L.cut(v[np.isfinite(v)]) if len(v) else v
    if len(c) > 9: out(a, b, c.mean(), c.std()/len(c)**.5, len(c))
def diff(a, b, k, f=L.stat): out(a, b, f(y[k], q[k]), L.boot(lambda i: f(y[k][i], q[k][i]), p[k], 400), f'{(k & L.inbin(q, OLD)).sum()} old {(k & L.inbin(q, YOUNG)).sum()} young')

print('--- 1. does the gap hold up in different slices?'); al = np.ones(len(q), bool)
def med(v, w): return np.median(v[L.inbin(w, OLD) & (abs(v) < 200)])-np.median(v[L.inbin(w, YOUNG) & (abs(v) < 200)])
diff('old minus young', 'medians instead of means', al, med)
for n, x in dict(redshift=m['z'], Sloan_signal_to_noise=m['sn'], DESI_fibre_flux=m['FIBERFLUX_R'], plate=m['plate'], sky_patch=(p*7919) % 101, separation=m['sep']).items():
    c = np.median(x[L.inbin(q, OLD)]); diff('old minus young', f'{n} below {c:.3g}', x < c); diff('old minus young', f'{n} above {c:.3g}', x >= c)
def paired(v, w, X):
    """Old minus young with straight-line and squared terms in the other properties taken out."""
    o, u = L.inbin(w, OLD), L.inbin(w, YOUNG); k = (o | u) & (abs(v) < 200); k[k] &= abs(v[k]-np.median(v[k])) < 80
    A = np.c_[np.ones(k.sum()), o[k], X[k], X[k]**2]; return np.linalg.lstsq(A, v[k], rcond=None)[0][1]
X = np.c_[m['z'], np.log(m['sn']), np.log(np.maximum(m['FIBERFLUX_R'], 1)), m['EBV'], np.log(np.maximum(m['TSNR2_BGS'], 1))]; X = (X-X.mean(0))/X.std(0)
out('old minus young', 'allowing for redshift; signal; brightness; dust; exposure', paired(y, q, X), L.boot(lambda i: paired(y[i], q[i], X[i]), p, 400), len(q))
pt = np.unique(p); j = np.array([L.stat(y[p != a], q[p != a]) for a in pt]); print(f'leaving out one sky patch at a time: {j.min():.2f} to {j.max():.2f}, jackknife error {np.sqrt((len(pt)-1)*j.var()):.2f}')

print('--- 2. referee A: glowing gas in the same Sloan spectrum (speed of the Balmer lines minus the catalogue redshift)')
em = (m['haew'] < -1) & (m['haew']/m['haewe'] < -5) & (m['vbale'] > 0) & (m['vbale'] < 15) & (abs(m['vbal']) < 200)
for n, b in [('D4000 1.0-1.4', (1, 1.4)), ('D4000 1.6-2.1', (1.6, 2.1))]:      # if both see Sloan's own error, they should rise together
    k = em & (abs(y-np.median(y[L.inbin(q, b)])) < 60) & (abs(m['vbal']) < 60) & L.inbin(q, b); rr = np.corrcoef(y[k], m['vbal'][k])[0, 1]; out('sign check: correlation of gas offset with DESI minus Sloan', n, rr, k.sum()**-.5, k.sum())
for b in L.BINS:
    g = em & L.inbin(q, b); mean('gas minus Sloan', f'D4000 {b[0]}-{b[1]}', m['vbal'][g]); mean('DESI minus Sloan same galaxies', f'D4000 {b[0]}-{b[1]}', y[g]); mean('DESI minus gas', f'D4000 {b[0]}-{b[1]}', (y-m['vbal'])[g])
s = L.sloan(); es = (s['haew'] < -1) & (s['haew']/s['haewe'] < -5) & (s['vbale'] > 0) & (s['vbale'] < 15) & (abs(s['vbal']) < 200)
for b in L.BINS: mean('gas minus Sloan all Sloan', f'D4000 {b[0]}-{b[1]}', s['vbal'][es & L.inbin(s['d4000_n'], b)])
SB = [(70, 150), (150, 200), (200, 250), (250, 400)]
for b in SB: mean('gas minus Sloan all Sloan D4000>1.8', f'star speed {b[0]}-{b[1]}', s['vbal'][es & (s['d4000_n'] > 1.8) & L.inbin(s['velDisp'], b)])

print('--- 3. referee B: hydrogen radio speeds (ALFALFA)'); G = os.environ['GALDATA']; A = []
for l in open(G+'/other/alfalfa.tsv').read().split('\n')[3:]:
    c = l.split('\t')
    try:
        r, d = [[float(t) for t in c[i].split()] for i in (14, 15)]
        if len(r) == 3 and c[13].strip() == '1': A.append((15*(r[0]+r[1]/60+r[2]/3600), (-1 if '-' in c[15] else 1)*(abs(d[0])+d[1]/60+d[2]/3600), float(c[3])))
    except (ValueError, IndexError): pass
A = np.array(A); r, i = cKDTree(L.unit(A[:, 0], A[:, 1])).query(L.unit(m['TARGET_RA'], m['TARGET_DEC'])); h = r < np.radians(5/3600); vh = A[i, 2]/L.C
for n, b in [('D4000 1.0-1.4', (1, 1.4)), ('D4000 1.4-1.8', (1.4, 1.8)), ('D4000 1.8-2.1', (1.8, 2.1))]:
    g = h & L.inbin(q, b); mean('radio minus Sloan', n, L.gap(vh, m['z'])[g]); mean('radio minus DESI', n, L.gap(vh, m['Z'])[g])

print('--- 4. MaNGA, Sloan and DESI on the very same galaxies')
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', 'galaxies', 'scripts')); import manga
a, *_ = manga.load('all'); r, i = cKDTree(L.unit(a['objra'], a['objdec'])).query(L.unit(m['TARGET_RA'], m['TARGET_DEC'])); h = (r < np.radians(3/3600)) & (a['snr_med_r'][i] > 5); zm = a['stellar_z'][i]; print('shared galaxies', h.sum())
r, j = cKDTree(L.unit(s['ra'], s['dec'])).query(L.unit(a['objra'], a['objdec'])); w = (r < np.radians(3/3600)) & es[j] & (a['snr_med_r'] > 5) & (a['ewha'] > 2)
gm = L.gap(a['ha_z'], s['z'][j]); vb = s['vbal'][j]; w &= (abs(gm) < 60) & (abs(vb) < 60) & (s['d4000_n'][j] > 1.6)
rr = np.corrcoef(gm[w], vb[w])[0, 1]; out('sign check on MaNGA: MaNGA gas minus Sloan against Sloan gas offset', 'D4000 over 1.6', rr, w.sum()**-.5, w.sum())
for n, g in [('D4000 1.0-1.4', L.inbin(q, (1, 1.4))), ('D4000 1.8-2.1', L.inbin(q, (1.8, 2.1))), ('D4000>1.8 star speed 70-200', (q > 1.8) & L.inbin(sv, (70, 200))), ('D4000>1.8 star speed 200-400', (q > 1.8) & L.inbin(sv, (200, 400)))]:
    g = g & h; mean('MaNGA minus Sloan', n, L.gap(zm, m['z'])[g]); mean('MaNGA minus DESI', n, L.gap(zm, m['Z'])[g]); mean('DESI minus Sloan', n, y[g])

print('--- 5. star speed again, D4000 over 1.8, with other properties taken out')
k = (q > 1.8) & (sv >= 70) & (sv < 400) & (abs(y-10) < 80); B = np.c_[sv/100, q*10, X, X**2]
def sl(i): i = i[k[i]]; return np.linalg.lstsq(np.c_[np.ones(len(i)), B[i]], y[i], rcond=None)[0][1]
out('km/s per 100 km/s of star speed', 'DESI minus Sloan', sl(np.arange(len(q))), L.boot(sl, p, 400), k.sum())
print('star speed of old group: DESI matches median', np.median(sv[L.inbin(q, OLD)]))
open('../results/ordinary.csv', 'w').write('\n'.join(rows)+'\n')
