"""Wide pairs of stars, Gaia EDR3 (El-Badry et al. 2021). usage: python3 gaia.py open|all"""
import sys, numpy as np
from common import *
MG = [-1, 1, 2, 3, 4, 4.7, 5.5, 6.5, 7.5, 8.5, 9.5, 10.5, 11.5, 12.5, 13.5, 15, 17]
MS = [2.5, 2.1, 1.75, 1.45, 1.18, 1.0, .87, .76, .67, .59, .50, .36, .25, .18, .13, .10, .085]
def basis(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    e = np.c_[-np.sin(a), np.cos(a), 0*a]; n = np.c_[-np.sin(d)*np.cos(a), -np.sin(d)*np.sin(a), np.cos(d)]
    return unit(ra, dec), e, n
def load(half):
    w = np.load(f'{DATA}/gaia/wb.npy')
    for c in w.dtype.names:                               # the catalogue writes 1e20 where a value is missing
        if w[c].dtype.kind == 'f': w[c][w[c] > 9e19] = np.nan
    w = w[pick(cell(w['ra1'], w['dec1']), half)]          # split by 10-degree sky cell
    k = (w['parallax1'] > 5) & (w['R_chance_align'] < .01) & (w['binary_type'] == b'MSMS') & (w['ruwe1'] < 1.4) & (w['ruwe2'] < 1.4) & (w['sep_AU'] > 300) & (w['sep_AU'] < 30000)
    k &= (w['phot_g_mean_mag2'] < 18) & (w['ipd_frac_multi_peak1'] < 5) & (w['ipd_frac_multi_peak2'] < 5)
    w = w[k]; w = w[w['parallax_error2']/w['parallax2'] < .05]; return derive(w)
def derive(w):
    """Star 1 is the brighter one. Remove the part of the motion difference that is only perspective."""
    r1, e1, n1 = basis(w['ra1'], w['dec1']); r2, e2, n2 = basis(w['ra2'], w['dec2']); d = 1000/w['parallax1']
    k = 4.74047*d/1000; v = (e1*w['pmra1'][:, None]+n1*w['pmdec1'][:, None])*k[:, None]
    rv = np.nan_to_num(w['dr2_radial_velocity1']); v3 = v+r1*rv[:, None]
    dx = np.einsum('ij,ij->i', r2-r1, e1); dy = np.einsum('ij,ij->i', r2-r1, n1); th = np.hypot(dx, dy)
    ue = k*w['pmra2']-np.einsum('ij,ij->i', v3, e2); un = k*w['pmdec2']-np.einsum('ij,ij->i', v3, n2)
    err = k*np.sqrt((w['pmra_error1']**2+w['pmra_error2']**2+w['pmdec_error1']**2+w['pmdec_error2']**2)/2)
    g = lambda s: w['phot_g_mean_mag'+s]+5*np.log10(w['parallax1']/100)
    m = np.interp(g('1'), MG, MS)+np.interp(g('2'), MG, MS); vc = 29.785*np.sqrt(m/w['sep_AU'])
    o = dict(w=w, d=d, sx=dx/th, sy=dy/th, s=w['sep_AU'], ue=ue, un=un, err=err, m=m, vc=vc, vt=np.hypot(ue, un)/vc, U=r1, e=e1, n=n1, vsys=v,
             l=w['l1'], b=w['b1'], el=w['ecl_lat1'], hasrv=np.isfinite(w['dr2_radial_velocity1']))
    o['rad'] = ue*o['sx']+un*o['sy']; o['tan'] = o['sx']*un-o['sy']*ue; o['cell'] = cell(w['ra1'], w['dec1']); return o
def signp(x, rng, groups=None, n=4000):
    s = np.sign(x); g = np.arange(len(s)) if groups is None else np.unique(groups, return_inverse=True)[1]; G = np.bincount(g, s)
    q = np.array([(G*rng.choice([-1, 1], len(G))).sum() for _ in range(n)])/len(s); return s.mean(), pval(abs(s.mean()), abs(q)), q.std()
def main(half):
    o = load(half); rng = np.random.default_rng(6); w = o['w']; N = len(w); print(N, 'pairs;', o['hasrv'].sum(), 'with radial velocity')
    b = (o['err'] < .1) & (o['vt'] < 2.5) & (o['err']/o['vc'] < .25); T = lambda k: o[k][b]; print('bound-looking, precise', b.sum())
    r, p, s = signp(T('tan'), rng, T('cell')); log('W1', 'Gaia pairs', 'Do pairs circle one way on the sky more than the other?', b.sum(), f'excess {100*r:+.2f}% (anticlockwise-minus-clockwise), sd {100*s:.2f}%', p)
    v, p, nul = perm_dipole(np.sign(T('tan')), T('U'), T('cell'), n=1000); log('W2', 'Gaia pairs', 'Direction of circling: sky dipole', b.sum(), f'dipole {np.linalg.norm(v):.4f}, shuffled {nul:.4f}', p)
    r, p, s = signp(T('tan')*np.sign(T('b')), rng, T('cell')); log('W3', 'Gaia pairs', 'Do pairs circle with or against the turning of the Milky Way?', b.sum(), f'excess {100*r:+.2f}%, sd {100*s:.2f}%', p)
    k = o['hasrv'][b]; r, p, s = signp(T('rad')[k], rng, T('cell')[k]); log('W4', 'Gaia pairs', 'Are more pairs moving apart than together?', k.sum(), f'excess {100*r:+.2f}%, sd {100*s:.2f}%', p)
    r, p, s = perm_corr(np.sign(T('rad'))[k], np.log(T('s'))[k]); log('W5', 'Gaia pairs', 'Moving apart or together: against separation', k.sum(), f'r={r:+.4f}, sd {s:.4f}', p)
    # orientation relative to the Galactic plane and to the ecliptic
    def tang(pole):   # unit vector on the sky toward that pole
        p = np.array(pole); x = o['e']@p; y = o['n']@p; h = np.hypot(x, y); return x/h, y/h
    for id, nm, pole in [('W6', 'the Milky Way plane', GAL[2]), ('W7', 'the Solar System plane', [0, -np.sin(np.radians(23.4392911)), np.cos(np.radians(23.4392911))])]:
        px, py = tang(pole); c = (o['sx']*px+o['sy']*py); sn = (o['sx']*py-o['sy']*px); a = 2*c**2-1; k = o['s'] > 1000
        _, g = np.unique(o['cell'][k], return_inverse=True); Z = np.bincount(g, a[k]); q = np.array([(Z*rng.choice([-1, 1], len(Z))).sum() for _ in range(4000)])/k.sum()
        log(id, 'Gaia pairs', f'Are the lines joining pairs tilted toward or away from {nm}?', k.sum(), f'mean cos2 = {a[k].mean():+.4f}, sd {q.std():.4f} (+ = across the plane)', pval(abs(a[k].mean()), abs(q)))
    px, py = tang(GAL[2]); vv = np.hypot(T('ue'), T('un')); c = (T('ue')*px[b]+T('un')*py[b])/vv; a = 2*c**2-1; _, g = np.unique(T('cell'), return_inverse=True); Z = np.bincount(g, a); q = np.array([(Z*rng.choice([-1, 1], len(Z))).sum() for _ in range(4000)])/b.sum()
    log('W8', 'Gaia pairs', 'Is the relative motion of pairs tilted relative to the Milky Way plane?', b.sum(), f'mean cos2 = {a.mean():+.4f}, sd {q.std():.4f}', pval(abs(a.mean()), abs(q)))
    # scaled speed: constant with separation under ordinary gravity
    c = np.c_[np.log(T('m')), T('d'), T('err'), w['phot_g_mean_mag2'][b]]; k = T('s') > 1000; y = np.log(np.clip(T('vt'), .02, None)); e = binresid(y[k], np.c_[c, (T('err')/T('vc'))][k])
    r, p, s = perm_corr(e, np.log(T('s'))[k]); med = [np.median(T('vt')[(T('s') > A) & (T('s') < B)]) for A, B in [(500, 1000), (1000, 2000), (2000, 5000), (5000, 10000), (10000, 30000)]]
    log('W9', 'Gaia pairs', 'Orbital speed over the ordinary-gravity value: does it drift with separation?', k.sum(), f'r={r:+.4f}, medians by separation {np.round(med, 3).tolist()}', p)
    X = np.c_[c, np.log(T('s')), T('err')/T('vc')]; e = binresid(y, X); vsys = np.linalg.norm(T('vsys'), axis=1)
    r, p, s = perm_corr(e, abs(T('b')), T('cell')); log('W10', 'Gaia pairs', 'Scaled orbital speed against height on the sky from the Milky Way plane', b.sum(), f'r={r:+.4f}', p)
    r, p, s = perm_corr(e, abs(T('el')), T('cell')); log('W11', 'Gaia pairs', 'Scaled orbital speed against height from the Solar System plane (how Gaia scans)', b.sum(), f'r={r:+.4f}', p)
    r, p, s = perm_corr(e, vsys); log('W12', 'Gaia pairs', 'Scaled orbital speed against the speed of the pair through the Galaxy', b.sum(), f'r={r:+.4f}, sd {s:.4f}', p)
    v, p, nul = perm_dipole(e, T('U'), T('cell'), n=1000); log('W13', 'Gaia pairs', 'Scaled orbital speed: sky dipole', b.sum(), f'dipole {np.linalg.norm(v):.4f} in ln v, shuffled {nul:.4f}', p)
    # is the brighter star ahead of or behind the fainter one along the pair's motion?
    ve, vn = np.einsum('ij,ij->i', o['vsys'], o['e']), np.einsum('ij,ij->i', o['vsys'], o['n']); lead = -(o['sx']*ve+o['sy']*vn); k = (w['phot_g_mean_mag2']-w['phot_g_mean_mag1'] > .5)
    r, p, s = signp(lead[k], rng, o['cell'][k]); log('W14', 'Gaia pairs', 'Does the brighter star lead the fainter one along their shared motion?', k.sum(), f'excess {100*r:+.2f}%, sd {100*s:.2f}%', p)
    k &= o['s'] > 3000; r, p, s = signp(lead[k], rng, o['cell'][k]); log('W15', 'Gaia pairs', 'Same, pairs wider than 3,000 AU', k.sum(), f'excess {100*r:+.2f}%, sd {100*s:.2f}%', p)
    # disagreement between Gaia's second and third releases, in relative motion
    t = (w['dr2_pmra2']-w['dr2_pmra1'])-(w['pmra2']-w['pmra1']); u = (w['dr2_pmdec2']-w['dr2_pmdec1'])-(w['pmdec2']-w['pmdec1']); k = np.isfinite(t+u) & (np.hypot(t, u) < 1) & b
    # component along the pair line: positive = second release saw them separating faster
    x = (t*o['sx']+u*o['sy'])[k]; r, p, s = signp(x, rng, o['cell'][k]); log('W16', 'Gaia pairs', 'Second minus third Gaia release: do pairs separate faster in one of them?', k.sum(), f'excess {100*r:+.2f}%, sd {100*s:.2f}%, mean {1000*x.mean():+.2f} micro-arcsec/yr', p)
    # apparent speed difference along the line of sight, brighter minus fainter (includes known gravitational redshift)
    k = o['hasrv'] & np.isfinite(w['dr2_radial_velocity2']) & (w['dr2_radial_velocity_error1'] < 1.5) & (w['dr2_radial_velocity_error2'] < 1.5); x = (w['dr2_radial_velocity1']-w['dr2_radial_velocity2'])[k]; c = abs(x) < 5; x = x[c]
    q = np.array([(x*rng.choice([-1, 1], len(x))).mean() for _ in range(4000)]); log('W17', 'Gaia pairs', 'Line-of-sight speed, brighter minus fainter star', len(x), f'mean {x.mean():+.3f} km/s, sd {q.std():.3f}', pval(abs(x.mean()), abs(q)))
if __name__ == '__main__':
    main(sys.argv[1]); save(f'gaia_{sys.argv[1]}.csv')
