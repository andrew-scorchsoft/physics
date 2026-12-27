"""What the release 7 fault would do to the 2011 cluster result. Forecast only: it uses which kinds of galaxy sit in clusters,
and never averages or prints a velocity of a cluster galaxy, so idea 1 can still be tested blind. Same clusters and cuts as ../../look-sideways/real-world/scripts/cluster_size.py."""
from common import *
P = pairs(); m = P[(P.zw == 0) & (P.d4000_n > .8) & (P.d4000_n < 2.6)].reset_index(drop=True); m['x'] = C*(m.z7-m.z)/(1+m.z)
Q = [l.rstrip('\n').split('\t') for l in open(D+'/gmbcg.tsv') if l[:1] not in '#\n']; h = [c.strip() for c in Q[0]]; print('cluster table columns', h)
def num(x):
    try: return float(x)
    except ValueError: return np.nan
B = np.array([[num(r[3]), num(r[4]), num(r[7])] for r in Q[3:]]); B = B[(B[:, 2] > .1) & (B[:, 2] < .4)]
X = unit(m.ra, m.dec); T = cKDTree(X); XB = unit(B[:, 0], B[:, 1]); d, i = T.query(XB, distance_upper_bound=np.radians(2/3600)); k = np.isfinite(d); B, XB, i = B[k], XB[k], i[k]
k = abs(m.z.values[i]-B[:, 2]) < .01; B, XB, i = B[k], XB[k], i[k]
print('central galaxies matched', len(i)); d7, d18 = abs(B[:, 2]-m.z7.values[i]), abs(B[:, 2]-m.z.values[i])
print('  redshift in the cluster catalogue equals release 7 to its 5 decimals', (d7 < 6e-6).mean().round(3), '; equals release 18', (d18 < 6e-6).mean().round(3))
ed = np.array([1, 1.4, 1.6, 1.8, 1.9, 2.1]); b = np.clip(np.digitize(m.d4000_n, ed)-1, 0, 4)
R = pd.read_csv(OUT+'checks.csv'); cor = lambda who, r: R[(R.check == f'A {who} minus release {r}') & R.case.str.startswith('d4000_n')].km_s.values
ZB = [.02, .05, .1, .15, .2, .25, .3, .45]; zb = np.clip(np.digitize(m.z, ZB)-1, 0, 6); J = np.array([[mean(m.x[(b == a) & (zb == c)]) if ((b == a) & (zb == c)).sum() > 100 else np.nan for c in range(7)] for a in range(5)])
print('release 7 minus 18 by D4000 (rows) and redshift (columns)', ZB); print(J.round(1)); J = pd.DataFrame(J).ffill(axis=1).bfill(axis=1).values
zz = np.linspace(0, .5, 2001); DA = np.r_[0, np.cumsum(C/70/np.sqrt(.3*(1+(zz[1:]+zz[:-1])/2)**3+.7)*np.diff(zz))]/(1+zz); da = np.interp(B[:, 2], zz, DA); o = []
for q, a, j in zip(XB, da, i):
    n = np.array(T.query_ball_point(q, 6/a)); n = n[n != j]
    if len(n) == 0: continue
    n = n[abs(C*(m.z.values[n]-m.z.values[j])/(1+m.z.values[j])) < 1500]
    if len(n) >= 4: o.append((j, n))
z, big = m.z.values, sum(len(n) for _, n in o); print('clusters', len(o), 'pairs', big, 'mean cluster redshift', np.mean([z[j] for j, _ in o]).round(3)); rows = []
for lab, v in [(f'{w}, release {r}', cor(w, r)[b]) for w in ('MaNGA', 'DESI') for r in (18, 7)]+[(f'{w}, release 7, also by redshift', cor(w, 18)[b]-J[b, zb]) for w in ('MaNGA', 'DESI')]:
    s = np.array([(v[n]-v[j]).sum() for j, n in o]).sum()/big; rows.append([lab, round(s, 1), round(-7.7+s, 1)]); print(f'  correction from {lab:42s} others minus centre moves {s:+.1f} km/s: -7.7 becomes {-7.7+s:+.1f}')
far = [2*np.arcsin(np.linalg.norm(X[n]-X[j], axis=1)/2)*np.interp(z[j], zz, DA) for j, n in o]; J2 = cor('DESI', 7)[b]; M2 = cor('MaNGA', 7)[b]
for lo, hi in ((0, 1.1), (1.1, 2.1), (2.1, 4.4), (4.4, 6)):
    r = [np.concatenate([(v[n]-v[j])[(f >= lo) & (f < hi)] for (j, n), f in zip(o, far)]).mean() for v in (M2, J2)]; print(f'  release 7 correction {lo}-{hi} Mpc from the centre: MaNGA {r[0]:+.1f}, DESI {r[1]:+.1f}'); rows.append([f'release 7, {lo}-{hi} Mpc (MaNGA; DESI)', f'{r[0]:.1f}; {r[1]:.1f}', ''])
pd.DataFrame(rows, columns=['correction', 'change_km_s', 'published_minus_7.7_becomes']).to_csv(OUT+'cluster_meaning.csv', index=False)
print('gas check: MaNGA H-alpha redshift minus Sloan, same galaxies'); G = join(cuts(P), manga(), 1.5); G = G[(G.ha_z > 0) & (G.haew < -1) & (G.haewe > 0) & (-G.haew/G.haewe > 5)]
gas = []
for a, c in zip(ed[:-1], ed[1:]):
    q = G[(G.d4000_n >= a) & (G.d4000_n < c)]; r = [f(C*(q.ha_z-q[k])/(1+q.z)) for k in ('z7', 'z') for f in (mean,)]; e = boot(lambda t: [mean(C*(t.ha_z-t[k])/(1+t.z)) for k in ('z7', 'z')], q, n=200); print(f'  D4000 {a}-{c}: release 7 {r[0]:+.1f} ± {e[0]:.1f}, release 18 {r[1]:+.1f} ± {e[1]:.1f}, n={len(q)}'); gas.append([a, c, round(r[0], 2), round(e[0], 2), round(r[1], 2), round(e[1], 2), len(q)])
pd.DataFrame(gas, columns='d4000_from d4000_to release7 err7 release18 err18 n'.split()).to_csv(OUT+'gas.csv', index=False)
