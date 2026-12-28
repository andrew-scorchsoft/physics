"""P16 checks 2: are the galaxies DESI observed typical, and does star age alone explain the shift? Also tiles, plates and repeats. Run after p16.py."""
from sample16 import *
s, P = pd.read_pickle(D+'/s16.pkl'), pd.read_pickle(D+'/P16.pkl'); L = []
def put(name, a, m='', e='', n=''): L.append([name, a, m, e, n]); print(f'{name:66s} {a:10s} '+(f'{m:+7.2f}' if m != '' else '')+(f' +/- {e:.2f}' if e != '' else '')+f'  {n}', flush=True)
E4, EZ = [.8, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 2.6], [0, .05, .08, .11, .14, .18, .23, .3, .7]; NZ = len(EZ)-1
def cell(t): d = t.d4.values; return np.where((d > .8) & (d < 2.6), np.clip(np.digitize(d, E4)-1, 0, 8)*NZ+np.clip(np.digitize(t.z7.values, EZ)-1, 0, NZ-1), -1)
b = cell(s); inpair = np.zeros(len(s), bool); p7 = P[(s.x7.abs().values[P.c] < 300) & (s.x7.abs().values[P.o] < 300)]; inpair[p7.c] = inpair[p7.o] = True
def table(col):
    """Mean DESI minus Sloan by D4000 and redshift from matched galaxies that are in no pair of the test. Thin cells take the nearest redshift with 100 galaxies."""
    x = s[col].values; k = (abs(x) < 300) & ~inpair & (b >= 0); n = np.bincount(b[k], minlength=9*NZ).reshape(9, NZ); m = np.bincount(b[k], x[k], 9*NZ).reshape(9, NZ)/np.maximum(n, 1); r = pd.DataFrame(np.where(n >= 100, m, np.nan)).ffill(axis=1).bfill(axis=1).values; print(col, 'mean DESI minus Sloan; rows D4000 from', E4[:-1], 'columns redshift from', EZ[:-1]); print(r.round(1)); print('galaxies per cell'); print(n); return np.r_[r.ravel(), np.nan]
T = {c: table(c) for c in ('x7', 'x18')}; d4 = s.d4.where((s.d4 > .8) & (s.d4 < 2.6)).values; fr = lambda v: np.round(np.histogram(np.clip(d4[v][np.isfinite(d4[v])], 1, 2.59), [1, 1.4, 1.6, 1.8, 1.9, 2.6])[0]/np.isfinite(d4[v]).sum(), 3)
print('\nshare of galaxies with D4000 1.0-1.4, 1.4-1.6, 1.6-1.8, 1.8-1.9, over 1.9 (weighted by pairs)')
for nm, Q in (('tested pairs', p7), ('all pairs', P)): print(f'  {nm:14s} centres', fr(Q.c.values), 'mean D4000', np.nanmean(d4[Q.c]).round(3), ' others', fr(Q.o.values), np.nanmean(d4[Q.o]).round(3), ' centre redshift', s.z7.values[Q.c].mean().round(3), ' clusters', Q.cl.nunique(), 'pairs', len(Q))
def pred(col, Q):
    f = T[col][b]; y = f[Q.o]-f[Q.c]; k = np.isfinite(y); return y, k
for col, r in (('x7', 'release 7'), ('x18', 'release 18')):
    p, y = values(s, p7, col); f, k = pred(col, p); put('measured, tested pairs with a D4000', r, y[k].mean(), max(errors(y[k], s, p[k], 400)), k.sum()); put('expected from star age and redshift, same pairs', r, f[k].mean(), max(errors(f[k], s, p[k], 400)), k.sum()); put('measured less expected', r, (y-f)[k].mean(), max(errors((y-f)[k], s, p[k], 400)), k.sum())
    f, k = pred(col, P); Q = P[k]; w = np.ones(k.sum()); put('expected from star age and redshift, every GMBCG pair', r, f[k].mean(), resample(f[k], w, Q.cl.values, 400).std(), k.sum())
    n = Q.groupby('cl').cl.transform('size').values; put('  the same, clusters with four or more others', r, f[k][n >= 4].mean(), '', (n >= 4).sum()); put('  the same, centre redshift above 0.2', r, f[k][s.z7.values[Q.c] > .2].mean(), '', (s.z7.values[Q.c] > .2).sum())
# If the 2011 paper's other galaxies came from the MPA-JHU list (same fault as release 18) but its centres from release 7
k = (s.x7.abs().values[p7.c] < 300) & (s.x18.abs().values[p7.o] < 300); p = p7[k]; y = s.x18.values[p.o]-s.x7.values[p.c]; put('mixed: centres from release 7, others from release 18', 'mixed', y.mean(), max(errors(y, s, p, 400)), len(p))
# Sloan plates, DESI tiles
p, y = values(s, P, 'x7'); same = s.plate.values[p.c] == s.plate.values[p.o]; put('both on the same Sloan plate', 'release 7', y[same].mean(), max(errors(y[same], s, p[same], 400)), same.sum()); put('on different Sloan plates', 'release 7', y[~same].mean(), max(errors(y[~same], s, p[~same], 400)), (~same).sum())
t = np.load(D+'/tileb.npy'); t = t[(t['ZWARN'] == 0) & (np.char.strip(t['SPECTYPE']) == b'GALAXY') & (t['DELTACHI2'] > 40) & (t['COADD_FIBERSTATUS'] == 0)]; t = pd.DataFrame({c: t[c] for c in ('TARGETID', 'TILEID', 'PETAL_LOC', 'Z', 'ZERR')}).drop_duplicates(['TARGETID', 'TILEID']); n = t.groupby('TARGETID').Z.transform('size'); print('good single-tile redshifts', len(t), ' targets on more than one tile', t.TARGETID[n > 1].nunique())
g = t[n > 1].sort_values(['TARGETID', 'TILEID']).groupby('TARGETID').Z.agg(['first', 'last']); v = C*(g['last']-g['first'])/(1+g['first']); v = v[v.abs() < 300]; print('DESI repeats on two tiles: mean difference %.2f, scatter of one redshift %.1f km/s (robust %.1f), pairs %d' % (v.mean(), v.std()/2**.5, 1.4826*(v-v.median()).abs().median()/2**.5, len(v)))
one = t[n == 1].set_index('TARGETID'); s['tile'] = one.TILEID.reindex(s.tid).values; s['petal'] = one.PETAL_LOC.reindex(s.tid).values
for col, r in (('x7', 'release 7'), ('x18', 'release 18')):
    p, y = values(s, p7, col); a = (s.tile.values[p.c] == s.tile.values[p.o]); q = a & (s.petal.values[p.c] == s.petal.values[p.o])
    for nm, k in (('both on the same DESI tile', a), ('both on the same tile and petal (spectrograph)', q), ('on different tiles, or on several', ~a)): put(nm, r, y[k].mean(), max(errors(y[k], s, p[k], 400)), k.sum())
k = (s.x18.abs() < 300) & s.tile.notna() & (b >= 0); u = s[k]; e = u.x18.values-T['x18'][b[k]]
for nm, g in (('DESI tile', u.tile.values), ('DESI tile and petal', u.tile.values*10+u.petal.values), ('Sloan plate', u.plate.values)):
    q = pd.Series(e).groupby(g).agg(['mean', 'var', 'size']); q = q[q['size'] >= 10]; w = q['size']; mu = np.average(q['mean'], weights=w); s2 = e.var(); ex = (np.sum(w*(q['mean']-mu)**2)/(len(q)-1)-s2)/w.mean(); print(f'{nm}: {len(q)} groups of 10 or more, real spread in their mean offsets {np.sign(ex)*abs(ex)**.5:.2f} km/s after removing star age (noise expected {np.sqrt(s2/w.mean()):.1f})'); L.append([f'real spread between groups: {nm}', 'release 18', np.sign(ex)*abs(ex)**.5, '', len(q)])
# Sloan repeats
_, a = sloan7(); a = a[(a.zw18 == 0)].reset_index(drop=True); U = unit(a.ra18, a.dec18); q = cKDTree(U).query_pairs(np.radians(1.5/3600), output_type='ndarray'); q = q[a.plate.values[q[:, 0]]*1e5+a.mjd.values[q[:, 0]] != a.plate.values[q[:, 1]]*1e5+a.mjd.values[q[:, 1]]]; v = C*(a.z18.values[q[:, 0]]-a.z18.values[q[:, 1]])/(1+a.z18.values[q[:, 0]]); v = v[abs(v) < 300]; print('Sloan release 18 repeats: scatter of one redshift %.1f km/s (robust %.1f), pairs %d' % (v.std()/2**.5, 1.4826*np.median(abs(v-np.median(v)))/2**.5, len(v)))
# single Sloan spectrum or repeated
rep = np.zeros(len(a), bool); rep[np.unique(q)] = True; dd, jj = cKDTree(U[rep]).query(unit(s.ra, s.dec)); s['rep'] = dd < np.radians(1.5/3600); p, y = values(s, P, 'x7'); k = ~s.rep.values[p.c] & ~s.rep.values[p.o]; put('both with only one Sloan spectrum', 'release 7', y[k].mean(), max(errors(y[k], s, p[k], 400)), k.sum())
put('at least one with repeat Sloan spectra', 'release 7', y[~k].mean(), max(errors(y[~k], s, p[~k], 400)), (~k).sum())
pd.DataFrame(L, columns='check release km_s err pairs_or_groups'.split()).to_csv('../results/ages16.csv', index=False, float_format='%.3f')
