"""MaNGA galaxies (SDSS DR17 tables through the SDSS SQL service). usage: python3 manga.py open|all"""
import sys, csv, numpy as np
from common import *
class Table:
    """Small column table: numbers where every entry is a number, text otherwise."""
    def __init__(t, d): t.d = d
    def __getitem__(t, k): return t.d[k] if isinstance(k, str) else Table({n: v[k] for n, v in t.d.items()})
    def __len__(t): return len(next(iter(t.d.values())))
def read(f):
    rows = list(csv.reader(open(f'{DATA}/sdss/{f}')))[1:]; d = {}
    for n, c in zip(rows[0], zip(*rows[1:])):
        try: d[n] = np.array([float(x) if x not in ('', 'null') else np.nan for x in c])
        except ValueError: d[n] = np.array(c)
    return Table(d)
def load(half):
    m, p, h = read('manga.csv'), read('p3d.csv'), read('hi.csv')
    ip = {k: i for i, k in enumerate(p['plateifu'])}; ih = {k: i for i, k in enumerate(h['plateifu'])}
    _, first = np.unique(m['mangaid'], return_index=True); u = np.zeros(len(m), bool); u[first] = True
    
    # split by plate, so galaxies observed together stay in the same half
    k = u & (m['drp3qual'] < 2**30) & (m['dapqual'] < 2**30) & (m['nsa_z'] > .01) & (m['nsa_elpetro_th50_r'] > .5) & (m['rcov90'] > 0) & (abs(m['ag']-m['ar']) < 2) & (m['nsa_elpetro_mass'] > 0) & pick(m['plate'].astype(int), half)
    m = m[k]; P = np.array([ip.get(x, -1) for x in m['plateifu']]); H = np.array([ih.get(x, -1) for x in m['plateifu']])
    return m, p, P, h, H
def main(half):
    m, p3, P, hi, H = load(half); pl = m['plate']; ra, dec = m['objra'], m['objdec']; U = unit(ra, dec)
    ba = np.clip(m['nsa_elpetro_ba'], .16, 1); ci = np.sqrt((ba**2-.0225)/(1-.0225)); inc = np.degrees(np.arccos(np.clip(ci, 0, 1)))
    lm = np.log10(m['nsa_elpetro_mass']); z = m['nsa_z']; mu = m['ar']
    sv = (m['stellar_vel_hi_clip']-m['stellar_vel_lo_clip'])/2; gv = (m['ha_gvel_hi_clip']-m['ha_gvel_lo_clip'])/2
    off = C*(m['ha_z']-m['stellar_z'])/(1+z); good = (abs(off) < 150) & (m['ewha'] > 3) & (m['snr_med_r'] > 3) & (sv > 20) & (sv < 500) & (gv > 20) & (gv < 500)
    good[good] &= clip(off[good], 5); o = off[good]; g = good
    print('good', g.sum(), 'gas-star offset mean', o.mean(), 'sd', o.std())
    d, p, nul = perm_dipole(o, U[g], pl[g]); log('M1', 'MaNGA', 'Gas speed minus star speed of the whole galaxy: sky dipole', g.sum(), f'dipole {np.linalg.norm(d):.2f} km/s, shuffled {nul:.2f}', p)
    r, p, s = perm_corr(o, m['mjdmed'][g], pl[g]); log('M2', 'MaNGA', 'Gas minus star speed against observing date', g.sum(), f'r={r:+.3f}', p)
    X = np.c_[lm, z, m['nsa_elpetro_th50_r'], np.log(m['ewha'].clip(.1))]
    r, p, s = perm_corr(binresid(o, X[g]), inc[g]); log('M3', 'MaNGA', 'Gas minus star speed against tilt (gas flowing in or out would show here)', g.sum(), f'r={r:+.4f}', p)
    r, p, s = perm_corr(binresid(o, X[g][:, 1:]), lm[g]); log('M4', 'MaNGA', 'Gas minus star speed against galaxy mass', g.sum(), f'r={r:+.4f}', p)
    # lopsidedness: receding side against approaching side
    a = (m['ha_gvel_hi_clip']+m['ha_gvel_lo_clip'])/2-C*(m['ha_z']-z)/(1+z); b = (m['stellar_vel_hi_clip']+m['stellar_vel_lo_clip'])/2-C*(m['stellar_z']-z)/(1+z)
    rng = np.random.default_rng(3)
    for id, q, nm in [('M5', a, 'gas'), ('M6', b, 'stars')]:
        k = g.copy(); k[k] &= clip(q[k]); x = q[k]; t = abs(np.array([(x*rng.choice([-1, 1], len(x))).mean() for _ in range(4000)]))
        log(id, 'MaNGA', f'Is the receding side faster than the approaching side ({nm})?', k.sum(), f'mean {x.mean():+.2f} km/s', pval(abs(x.mean()), t))
        r, p, s = perm_corr(x, inc[k]); log(id+'b', 'MaNGA', f'Receding minus approaching side ({nm}) against tilt', k.sum(), f'r={r:+.4f}', p)
    # Tully-Fisher type residual, gas speeds
    k = g & (inc > 35) & (inc < 80); si = np.sin(np.radians(inc)); y = np.zeros(len(m)); y[k] = np.log10(gv[k]/si[k])
    cont = np.c_[lm, z, inc, m['rcov90'], np.log(m['nsa_elpetro_th50_r']), m['ifudesign']//100, m['ag']-m['ar']]
    t = binresid(y[k], cont[k]); c = clip(t); k[k] &= c; t = t[c]
    pa = m['nsa_elpetro_phi'][k]; rng = np.random.default_rng(4)
    def vec(pa, t, h=2): return abs(np.mean((t-t.mean())*np.exp(1j*h*np.radians(pa))))
    v0 = vec(pa, t); q = [vec(rng.permutation(pa), t) for _ in range(3000)]
    log('M7', 'MaNGA', 'Rotation speed at fixed mass and size: does it depend on which way the galaxy points on the sky?', k.sum(), f'amplitude {2*v0:.4f} dex, shuffled {2*np.median(q):.4f}', pval(v0, q))
    d, p, nul = perm_dipole(t, U[k], pl[k]); log('M8', 'MaNGA', 'Rotation speed at fixed mass and size: sky dipole', k.sum(), f'dipole {np.linalg.norm(d):.4f} dex, shuffled {nul:.4f}', p)
    r, p, s = perm_corr(t, m['ebvgal'][k], pl[k]); log('M9', 'MaNGA', 'Rotation speed at fixed mass and size against Milky Way dust', k.sum(), f'r={r:+.3f}', p)
    lst = (np.floor(m['mjdmed'])*.985647) % 360; r, p, s = perm_corr(t, m['airmsmed'][k], pl[k]); log('M10', 'MaNGA', 'Rotation speed at fixed mass and size against air mass (telescope height)', k.sum(), f'r={r:+.3f}', p)
    # two pipelines on the same data
    s1 = np.array(m['stellar_sigma_1re'], float); q = np.where(P >= 0, p3['vel_disp_ssp_1Re'][P], np.nan).astype(float)
    k = (s1 > 60) & (s1 < 400) & (q > 60) & (q < 400) & (m['snr_med_r'] > 5); lr = np.zeros(len(m)); lr[k] = np.log10(q[k]/s1[k]); k[k] &= clip(lr[k])
    base = np.c_[np.log(s1.clip(1)), m['snr_med_r'], z, lm]
    e = binresid(lr[k], base[k]); r, p, s = perm_corr(e, m['mjdmed'][k], pl[k]); log('M11', 'MaNGA', 'Two pipelines disagreeing on star speeds: against observing date', k.sum(), f'median ratio {10**np.median(lr[k]):.3f}, r={r:+.3f}', p)
    r, p, s = perm_corr(e, inc[k]); log('M12', 'MaNGA', 'Two pipelines disagreeing on star speeds: against tilt', k.sum(), f'r={r:+.3f}', p)
    # gas versus star random speed
    k = g & (m['ha_gsigma_1re'] > 5) & (m['ha_gsigma_1re'] < 300) & (s1 > 40) & (s1 < 400); e = binresid(np.log10(m['ha_gsigma_1re'][k]), np.c_[np.log(s1), lm, inc, np.log(m['ewha'].clip(.1)), m['nsa_elpetro_th50_r'], m['snr_med_r'], np.log(gv.clip(1))][k])
    r, p, s = perm_corr(e, z[k]); log('M13', 'MaNGA', 'Gas churning at fixed star speed, mass and tilt: against redshift', k.sum(), f'r={r:+.3f}', p)
    # radio versus optical
    j = np.where(H >= 0)[0]; h = hi[H[j]]; w = (h['snr'] > 6) & (h['wf50'] > 40) & (h['confprob'] < .1) & (abs(C*z[j]-h['vhi']) < 400); j, h = j[w], h[w]
    dv = h['vhi']-C*m['ha_z'][j]; c = clip(dv); j, h, dv = j[c], h[c], dv[c]
    x = dv; t = abs(np.array([(x*rng.choice([-1, 1], len(x))).mean() for _ in range(4000)])); log('M14', 'MaNGA+HI', 'Radio hydrogen speed minus optical gas speed: is the mean zero?', len(x), f'mean {x.mean():+.2f} km/s, sd {x.std():.1f}', pval(abs(x.mean()), t))
    r, p, s = perm_corr(dv, z[j]); log('M15', 'MaNGA+HI', 'Radio minus optical speed against redshift', len(x), f'r={r:+.3f}', p)
    r, p, s = perm_corr(dv, lm[j]); log('M16', 'MaNGA+HI', 'Radio minus optical speed against galaxy mass', len(x), f'r={r:+.3f}', p)
    # which optical redshift does the radio agree with, the old single-fibre one or the new one?
    j = np.where(H >= 0)[0]; h = hi[H[j]]; w = (h['snr'] > 6) & (h['wf50'] > 40) & (h['confprob'] < .1); j, h = j[w], h[w]; col = m['ag']-m['ar']
    for id, nm, opt in [('M19', 'old single-fibre', z), ('M20', 'new MaNGA star', m['stellar_z'])]:
        x = h['vhi']-C*opt[j]; k = np.isfinite(x) & (abs(x) < 150); k[k] &= clip(x[k]); x, c = x[k], col[j][k]; Q = np.quantile(c, [1/3, 2/3]); u, v = x[c < Q[0]], x[c > Q[1]]
        r, p, s = perm_corr(x, c); log(id, 'MaNGA+HI', f'Radio speed minus {nm} redshift, against colour', len(x), f'r={r:+.3f}, bluest third {u.mean():+.1f}+-{u.std()/len(u)**.5:.1f}, reddest third {v.mean():+.1f}+-{v.std()/len(v)**.5:.1f} km/s', p)
    # optical redshift: MaNGA against the older single-fibre value
    dz = C*(m['stellar_z']-z)/(1+z); k = clip(dz) & (m['snr_med_r'] > 5); r, p, s = perm_corr(dz[k], lm[k]); log('M17', 'MaNGA', 'New minus old redshift of the same galaxy against its mass', k.sum(), f'mean {dz[k].mean():+.2f} km/s r={r:+.3f}', p)
    d, p, nul = perm_dipole(dz[k], U[k], pl[k]); log('M18', 'MaNGA', 'New minus old redshift of the same galaxy: sky dipole', k.sum(), f'dipole {np.linalg.norm(d):.2f} km/s, shuffled {nul:.2f}', p)
if __name__ == '__main__':
    main(sys.argv[1]); save(f'manga_{sys.argv[1]}.csv')
