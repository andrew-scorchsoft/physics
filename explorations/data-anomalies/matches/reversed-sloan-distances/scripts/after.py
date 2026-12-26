"""Checks made AFTER the one real run. They explain the result and can't change the verdict. usage: after.py"""
import numpy as np
from flow import *
from run import save
g = grid('2MPP_redshift'); c, S = samples(); H = howlett(); G = tsv('groups.tsv'); T = []
def lookup(ids, keys, vals): o = np.argsort(keys); i = np.clip(np.searchsorted(keys[o], ids), 0, len(keys)-1); return np.where(keys[o][i] == ids, vals[o][i], np.nan)
c['ng'] = lookup(c['1PGC'], G['1PGC'], G['Ngal']); c['vg'] = lookup(c['1PGC'], G['1PGC'], G['Vcmb'])
for n, k in (('eta', 'logdist_corr'), ('hz', 'zcmb'), ('hzg', 'zcmb_group'), ('hng', 'NgroupT17')): c[n] = lookup(c['PGC'], H['PGC'], H[k])
def add(what, x, y, e, z, ce, extra=None, note=''):
    b, s, _ = slope(y, e, design(x, z, extra), ce); T.append([what, len(x), f'{b:+.3f}', f'{s:.3f}', f'{b/s:+.1f}', note])
R = {n: ready(c, k, g) for n, k in S.items()}
for n, (x, y, e, z, ce, q) in R.items():
    add(f'{n}: as locked', x, y, e, z, ce)
    k = q['ng'] == 1; add(f'{n}: galaxies alone in their group', x[k], y[k], e[k], z[k], ce[k], note='removes random speeds inside clusters')
    k = q['ng'] > 1; add(f'{n}: galaxies in groups', x[k], y[k], e[k], z[k], ce[k])
    # group redshift for the map position and for the measured value
    vg = np.nan_to_num(q['vg']); vm = look(g, q['SGL'], q['SGB'], vg); xg = predicted(vg, vm); yg = (modulus(vg/C)-q['DMfp'])/5; k = np.isfinite(xg+yg) & (vg >= 3000) & (abs(yg-np.median(yg[np.isfinite(yg)])) <= .5)
    add(f'{n}: group redshift used throughout', xg[k], yg[k], e[k], vg[k]/C, ce[k], note='same purpose, keeps the clusters')
    k = np.isfinite(xg); add(f'{n}: group redshift for the map only', xg[k], y[k], e[k], z[k], ce[k])
    add(f'{n}: sky-wide tilt also fitted', x, y, e, z, ce, unit(q['RAJ2000'], q['DEJ2000']), 'allows for a one-directional calibration drift, but also absorbs real bulk flow')
    m = 10000/C; add(f'{n}: nearer than 10,000 km/s', x[z < m], y[z < m], e[z < m], z[z < m], ce[z < m]); add(f'{n}: farther than 10,000 km/s', x[z >= m], y[z >= m], e[z >= m], z[z >= m], ce[z >= m])
    B = [slope(y[ce != i], e[ce != i], design(x[ce != i], z[ce != i]), np.unique(ce[ce != i], return_inverse=True)[1], 2)[0] for i in np.unique(ce)]; T.append([f'{n}: leave out one sky cell at a time', len(np.unique(ce)), f'{min(B):+.3f} to {max(B):+.3f}', '', '', 'range of slopes'])
x, y, e, z, ce, q = R['Sloan']; k = np.isfinite(q['eta']); d = y+q['eta']; T.append(['Sloan: spread of listed value + source ratio', int(k.sum()), f'{np.nanstd(d):.4f}', '', '', f'spread of source ratio itself {np.nanstd(q["eta"]):.4f}; near zero means a reversed copy'])
T.append(['Sloan: same, catalogue redshift equals source own / group redshift', int(k.sum()), f'{np.nanstd(z-q["hz"])*C:.0f} / {np.nanstd(z-q["hzg"])*C:.0f} km/s', '', '', 'spread of the differences'])
add('Sloan: source ratio itself, before Cosmicflows-4', x, q['eta'], e, z, ce, note='same galaxies, arithmetic mirror, not extra evidence')
add('Sloan: only the listed value + source ratio', x, d, e, z, ce, note='what is left once the reversed copy is taken out')
k = q['ng'] == 1; add('Sloan: source ratio, galaxies alone', x[k], q['eta'][k], e[k], z[k], ce[k])
# Spiral galaxies give another control on the same patch of sky, with a different kind of distance
A = cells(c['RAJ2000'], c['DEJ2000']); foot = np.isin(A, A[S['Sloan']]); tf = np.isfinite(c['DMtf']) & (c['Vcmb'] >= 3000) & (c['Vcmb'] <= 19900)
for n, k in (('spirals (Tully-Fisher), Sloan sky cells', tf & foot), ('spirals (Tully-Fisher), rest of sky', tf & ~foot)): add(n, *ready(c, k, g, 'DMtf')[:5], note='different distance method, same map')
# The published group velocities other papers used
# (a group is placed at its first member with a distance, because the group table has no positions)
u, first = np.unique(c['1PGC'], return_index=True); m = np.isin(c['PGC'], H['PGC']) & np.isfinite(c['DMfp']); count = np.bincount(np.searchsorted(u, c['1PGC'][m]), minlength=len(u)); fs = np.nan_to_num(lookup(G['1PGC'], u, count.astype(float)))
for n in ('SGL', 'SGB', 'RAJ2000', 'DEJ2000'): G[n] = lookup(G['1PGC'], u, c[n][first])
w = np.isfinite(G['SGL']) & (G['Vcmb'] >= 3000) & (G['Vcmb'] <= 19900) & (G['DMav'] > 0); vm = np.where(w, look(g, np.nan_to_num(G['SGL']), np.nan_to_num(G['SGB']), np.nan_to_num(G['Vcmb'])), np.nan)
for n, k in (('mostly Sloan', fs > G['Ngal']/2), ('no Sloan', fs == 0), ('all', fs >= 0)):
    k = k & np.isfinite(vm); zz = G['Vcmb'][k]/C; xx = predicted(G['Vcmb'][k], vm[k]); yy = (modulus(zz)-G['DMav'][k])/5; ee = G['e_DMav'][k]/5; j = abs(yy-np.median(yy)) <= .5
    add(f'groups, {n}: average distance', xx[j], yy[j], ee[j], zz[j], cells(G['RAJ2000'][k], G['DEJ2000'][k])[j]); v = G['Vpds'][k]; j &= abs(v) < 1e5
    add(f'groups, {n}: published velocity (Vpds) in km/s', vm[k][j], v[j], (ee*G['Vcmb'][k])[j], zz[j], cells(G['RAJ2000'][k], G['DEJ2000'][k])[j])
save('after.csv', ['check', 'number', 'slope', 'error', 'slope_over_error', 'note'], T)
