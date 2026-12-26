"""SDSS main galaxy sample. usage: python3 sdss.py open|all"""
import sys, numpy as np
from scipy.spatial import cKDTree
from common import *
def load(half):
    f = f'{DATA}/sdss/all.npy'
    if not os.path.exists(f):
        P = [np.genfromtxt(f'{DATA}/sdss/g{i}.csv', delimiter=',', skip_header=2) for i in (1, 2, 3, 4)]
        np.save(f, np.vstack(P))
    names = open(f'{DATA}/sdss/g1.csv').readlines()[1].strip().split(','); a = np.load(f)
    a = a[pick(a[:, 0].astype(int), half)]; return dict(zip(names, a.T))
def main(half):
    d = load(half); pl = d['plate']; z = d['z']; U = unit(d['ra'], d['dec']); print(len(z), 'galaxies', len(np.unique(pl)), 'plates')
    zz = np.linspace(0, .25, 2001); E = np.sqrt(.3*(1+zz)**3+.7); dc = np.r_[0, np.cumsum(.5*(1/E[1:]+1/E[:-1])*np.diff(zz))]*C/70; DC = np.interp(z, zz, dc)
    kpc = DC/(1+z)*1000/206265; M = d['dr']-5*np.log10(DC*(1+z)*1e5); gr = d['dg']-d['dr']; con = d['r90']/d['r50']
    et = (d['fdv'] > .9) & (con > 2.6) & (abs(gr) < 3) & (d['velDisp'] > 100) & (d['velDisp'] < 380) & (d['velDispErr'] > 0) & (d['velDispErr'] < .15*d['velDisp']) & (d['sn'] > 10) & (d['rdv'] > .8) & (z > .04) & (z < .18) & (d['abdv'] > .1)
    re = np.log10(np.where(et, d['rdv']*np.sqrt(np.clip(d['abdv'], .05, 1))*kpc, 1)); ls = np.log10(np.where(et, d['velDisp'], 1)); X = np.c_[re, M, gr, z, d['abdv']]
    e = binresid(ls[et], X[et]); k = clip(e); et[et] &= k; e = binresid(ls[et], np.c_[X, d['sn'], d['r50']][et]); g = pl[et]
    print('early types', et.sum(), 'scatter in log speed', e.std())
    n = et.sum(); W = lambda k: d[k][et]
    rad = np.hypot(W('xFocal'), W('yFocal'))
    t = [('G1', 'against distance from the plate centre', rad, None), ('G2', 'against fibre number (which spectrograph)', W('fiberid'), None), ('G3', 'against observing date', W('mjd'), g),
         ('G4', 'against Milky Way dust', W('er'), g), ('G5', 'against height above the Solar System plane', ecl_lat(W('ra'), W('dec')), g), ('G6', 'against camera column', W('camcol'), None), ('G7', 'against position on the camera chip', W('colc_r'), None)]
    for id, q, x, gr_ in t:
        r, p, s = perm_corr(e, x, gr_, n=1000); log(id, 'SDSS', 'Random star speed of early-type galaxies at fixed light, size and colour: '+q, n, f'r={r:+.4f}, shuffled sd {s:.4f}', p)
    v, p, nul = perm_dipole(e, U[et], g); log('G8', 'SDSS', 'Same leftover: sky dipole', n, f'dipole {np.linalg.norm(v):.4f} dex, shuffled {nul:.4f}', p)
    rng = np.random.default_rng(2); m = W('abdv') < .75; w = e[m]-e[m].mean(); ph = np.exp(2j*np.radians(W('phidv')[m])); f = lambda w: 2*abs((w*ph).mean()); q = [f(rng.permutation(w)) for _ in range(2000)]
    log('G9', 'SDSS', 'Same leftover: against which way the galaxy points on the sky', m.sum(), f'amplitude {f(w):.5f} dex, shuffled {np.median(q):.5f}', pval(f(w), q))
    # orientation of all discs: should be uniform
    s = (d['fdv'] < .5) & (d['abex'] < .7) & (d['rex'] > 2); ph = np.exp(2j*np.radians(d['phiex'][s])); _, gi = np.unique(pl[s], return_inverse=True)
    vec = np.bincount(gi, ph.real)+1j*np.bincount(gi, ph.imag); o = abs(vec.sum())/s.sum(); q = [abs((vec*np.exp(1j*rng.uniform(0, 2*np.pi, len(vec)))).sum())/s.sum() for _ in range(3000)]
    log('G10', 'SDSS', 'Do disc galaxies prefer a direction on the sky?', s.sum(), f'alignment {o:.5f} at {np.degrees(np.angle(vec.sum()))/2:.0f} deg east of north, shuffled {np.median(q):.5f}', pval(o, q))
    # pairs
    T = cKDTree(U); theta = 1.0/np.maximum(DC, 50)*(1+z)   # 1 Mpc proper
    pr = []
    for lo, hi in [(.02, .05), (.05, .08), (.08, .11), (.11, .15), (.15, .2)]:
        i = np.where((z >= lo) & (z < hi))[0]; t = cKDTree(U[i]); p = t.query_pairs(theta[i].max(), output_type='ndarray'); a, b = i[p[:, 0]], i[p[:, 1]]
        sep = np.linalg.norm(U[a]-U[b], axis=1)*(DC[a]+DC[b])/2/(1+z[a]); dv = C*(z[a]-z[b])/(1+z[a]); k = (sep < 1) & (sep > .02) & (abs(dv) < 1500); pr.append(np.c_[a, b, sep, dv][k])
    pr = np.vstack(pr); a, b = pr[:, 0].astype(int), pr[:, 1].astype(int); dv = pr[:, 3]; sep = pr[:, 2]; print(len(pr), 'close pairs')
    def sg(x, id, q, sel=None):
        s = np.sign(x[a]-x[b])*dv; k = np.isfinite(s) & (s != 0) if sel is None else sel & np.isfinite(s) & (s != 0); s = s[k]
        _, gi = np.unique(pl[a][k], return_inverse=True); G = np.bincount(gi, s); o = s.mean(); q_ = np.array([(G*rng.choice([-1, 1], len(G))).sum()/len(s) for _ in range(4000)])
        log(id, 'SDSS pairs', q, len(s), f'mean {o:+.2f} km/s, shuffled sd {q_.std():.2f}', pval(abs(o), abs(q_)))
    sg(M, 'G11', 'Close pairs: does the fainter galaxy have a higher redshift than the brighter one?')
    sg(M, 'G12', 'Same, brighter one at least 2 magnitudes brighter', abs(M[a]-M[b]) > 2)
    dM = abs(M[a]-M[b]) < .5; sg(gr, 'G13', 'Close pairs of equal brightness: does the redder one have a higher redshift?', dM)
    sg(d['abex'], 'G14', 'Close pairs of equal brightness: does the rounder-looking one have a higher redshift?', dM)
    sg(d['fiberid'], 'G15', 'Close pairs: does redshift difference follow fibre number?')
    # G11-G14 as first written are biased: brightness and colour were worked out from the redshift itself.
    # Corrected versions: judge both galaxies as if at one distance (apparent light), colour corrected for
    # its drift with redshift, and only galaxies bright enough to be seen at both redshifts.
    lim = 17.5; cr = np.polyfit(z[et], gr[et], 1)[0]; grc = gr-cr*z; dm = d['dr'][a]-d['dr'][b]
    ok = np.maximum(d['dr'][a], d['dr'][b]) < lim; near = abs(dv) < 1000
    sg(d['dr'], 'G11c', 'Corrected: does the fainter galaxy of a close pair have a higher redshift?', ok & near)
    sg(grc, 'G13c', 'Corrected: does the redder galaxy of an equal pair have a higher redshift?', ok & near & (abs(dm) < .5))
    blue = np.sign(grc[a]-grc[b])*(abs(grc[a]-grc[b]) > .2)
    sg(grc, 'G13d', 'Corrected, colours differing by over 0.2 mag', ok & near & (abs(dm) < .5) & (blue != 0))
    sg(con, 'G18', 'Equal pairs: does the more centrally concentrated galaxy have a higher redshift?', ok & near & (abs(dm) < .5))
    v, p, nul = perm_dipole(binresid(e, W('er')), U[et], g); log('G8c', 'SDSS', 'Early-type leftover after also allowing for dust-map errors: sky dipole', n, f'dipole {np.linalg.norm(v):.4f} dex, shuffled {nul:.4f}, toward RA {np.degrees(np.arctan2(v[1], v[0])) % 360:.0f} Dec {np.degrees(np.arcsin(v[2]/np.linalg.norm(v))):.0f}', p)
    # hydrogen radio speeds as a referee for the optical redshift
    import tables
    A = tables.read('alfalfa.tsv'); hr = lambda s, m: np.array([np.nan if len(x.split()) != 3 else (abs(float(x.split()[0]))+float(x.split()[1])/60+float(x.split()[2])/3600)*m*(-1 if x[0] == '-' else 1) for x in s])
    ra, dec = hr(A['RAO'], 15), hr(A['DEO'], 1); k = np.isfinite(ra+dec) & (A['HI'] == 1) & (A['Vhel'] > 6000); A = {q: v[k] for q, v in A.items()}
    D, i = T.query(unit(ra[k], dec[k])); j = (D < np.radians(4/3600)); dv2 = A['Vhel']-C*z[i]; j &= (abs(dv2) < 300) & (A['SNR'] > 8); j[j] &= clip(dv2[j]); x = dv2[j]; i = i[j]
    r, p, s = perm_corr(x, grc[i]); q3 = np.quantile(grc[i], [.2, .8]); lo, hi_ = x[grc[i] < q3[0]], x[grc[i] > q3[1]]
    log('H1', 'ALFALFA x SDSS', 'Radio minus optical redshift of the same galaxy: against colour', len(x), f'r={r:+.4f}; mean {x.mean():+.2f}; bluest fifth {lo.mean():+.2f}+-{lo.std()/len(lo)**.5:.2f}, reddest fifth {hi_.mean():+.2f}+-{hi_.std()/len(hi_)**.5:.2f} km/s', p)
    r, p, s = perm_corr(x, z[i]); log('H2', 'ALFALFA x SDSS', 'Radio minus optical redshift: against redshift', len(x), f'r={r:+.4f}', p)
    v, p, nul = perm_dipole(x, U[i], pl[i]); log('H3', 'ALFALFA x SDSS', 'Radio minus optical redshift: sky dipole', len(x), f'dipole {np.linalg.norm(v):.2f} km/s, shuffled {nul:.2f}', p)
    r, p, s = perm_corr(x, d['mjd'][i], pl[i]); log('H4', 'ALFALFA x SDSS', 'Radio minus optical redshift: against date of the optical spectrum', len(x), f'r={r:+.4f}', p)
    # preferred redshift spacings (old claims of steps near 37.5 and 72.5 km/s)
    k = (abs(dv) < 600) & (np.maximum(d['zErr'][a], d['zErr'][b])*C < 12); x = abs(dv[k]); per = np.linspace(30, 150, 241)
    H = np.histogram(x, 600, (0, 600))[0]; sm = np.convolve(np.r_[H[80:0:-1], H, np.full(80, H[-80:].mean())], np.hanning(161)/np.hanning(161).sum(), 'same')[80:-80]; c = np.arange(600)+.5
    pw = lambda H: abs((H-sm)@np.exp(2j*np.pi*c[:, None]/per))**2/sm.sum(); o = pw(H); q = [pw(rng.poisson(sm)).max() for _ in range(1000)]
    log('G16', 'SDSS pairs', 'Are redshift differences of close pairs bunched at regular steps (30-150 km/s)?', k.sum(), f'peak power {o.max():.1f} at {per[o.argmax()]:.1f} km/s, simulated median {np.median(q):.1f}', pval(o.max(), q))
    # do neighbours share the leftover?  same place on the sky, different distance = instrument; same distance = environment
    idx = np.where(et)[0]; ev = np.zeros(len(z)); ev[idx] = e; t = cKDTree(U[idx]); p = t.query_pairs(np.radians(.3), output_type='ndarray'); A, B = idx[p[:, 0]], idx[p[:, 1]]
    far = abs(z[A]-z[B]) > .02; o = np.mean(ev[A][far]*ev[B][far])/e.var(); _, gi = np.unique(g, return_inverse=True); q = []
    pos = np.full(len(z), -1); pos[idx] = np.arange(len(idx)); ia, ib = pos[A][far], pos[B][far]
    for _ in range(300): r = rng.permutation(e); q.append(np.mean(r[ia]*r[ib])/e.var())
    log('G17', 'SDSS', 'Do unrelated galaxies near each other on the sky share the same leftover?', far.sum(), f'correlation {o:+.4f}, shuffled sd {np.std(q):.4f}', pval(abs(o), np.abs(q)))
if __name__ == '__main__':
    main(sys.argv[1]); save(f'sdss_{sys.argv[1]}.csv')
