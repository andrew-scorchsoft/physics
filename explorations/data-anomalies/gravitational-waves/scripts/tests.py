"""The 40 tests. Each returns one or more rows: id, question, statistic, value expected, value
seen, p-value and how the p-value was made.  Nothing here knows which half it is given."""
import numpy as np
from scipy import stats
from common import *

LN = np.log


def norm_spin(a, t):
    """A gentle model of the known spins: small, partly lined up with the orbit."""
    c = np.cos(t)
    return stats.beta.pdf(np.clip(a, 1e-4, .9999), 1.6, 5) * (0.5 * 0.5 + 0.5 * np.exp(-(1 - c) ** 2 / 2) / 0.8556)


class Population:
    """Mass function tuned so that simulated detections have the same chirp masses as the events."""
    def __init__(self, inj, mc_events):
        self.inj = inj
        m1, q, z = inj['m1'], inj['m2'] / inj['m1'], inj['z']
        self.mc = (inj['m1'] * inj['m2']) ** .6 / (inj['m1'] + inj['m2']) ** .2
        dvdz = inj['dl'] ** 2 / (1 + z) ** 2 * 3e5 / (67.9 * np.sqrt(.3065 * (1 + z) ** 3 + .6935))
        self.spin = norm_spin(inj['a1'], inj['t1']) * norm_spin(inj['a2'], inj['t2']) * np.sin(inj['t1']) * np.sin(inj['t2']) / (4 * np.pi ** 2)
        self.grid = np.linspace(LN(2.5), LN(90), 200)
        self.corr = np.zeros(200)
        kde = lambda x, w=None: np.maximum(stats.gaussian_kde(LN(x), .18, weights=w)(self.grid), 1e-3)
        target = kde(mc_events)
        keep = np.random.default_rng(1).choice(len(m1), min(20000, len(m1)), replace=False)
        for _ in range(8):
            w = self.mass(m1, q, self.mc) * dvdz * (1 + z) ** 2 * self.spin * np.exp(-inj['lnp']) * inj['w']
            self.corr += LN(target / kde(self.mc[keep], w[keep]))
        w = self.mass(m1, q, self.mc) * dvdz * (1 + z) ** 2 * self.spin * np.exp(-inj['lnp']) * inj['w']
        self.w = w / w.sum()

    def mass(self, m1, q, mc):
        return m1 ** -2.3 * q / m1 * np.exp(np.interp(LN(mc), self.grid, self.corr))

    def pe_weights(self, S):
        """Turn the released samples (flat priors) into samples under this population."""
        q = S['mass_ratio']
        w = self.mass(S['mass_1_source'], q, S['chirp_mass_source']) * (1 + S['redshift'])
        w = w * norm_spin(S['a_1'], np.arccos(np.clip(S['cos_tilt_1'], -1, 1))) * norm_spin(S['a_2'], np.arccos(np.clip(S['cos_tilt_2'], -1, 1)))
        w = np.where(np.isfinite(w), w, 0)
        return w / w.sum(1, keepdims=True)

    def draw(self, rng, runs, size=1):
        """Simulated detections, one per event, from the same observing run."""
        out = np.empty((size, len(runs)), int)
        for r in np.unique(runs):
            i = np.flatnonzero(self.inj['run'] == max(r, 2))
            out[:, runs == r] = rng.choice(i, (size, (runs == r).sum()), p=self.w[i] / self.w[i].sum())
        return out


def psi_expect(rng, n=400000):
    """Average cos4psi and sin4psi of detected signals for the two LIGO sites (small simulation)."""
    def tensor(lat, lon, ax, ay):
        lat, lon = np.radians([lat, lon])
        n_ = np.array([-np.sin(lat) * np.cos(lon), -np.sin(lat) * np.sin(lon), np.cos(lat)])
        e = np.array([-np.sin(lon), np.cos(lon), 0])
        u = lambda a: np.cos(np.radians(a)) * e + np.sin(np.radians(a)) * n_       # degrees north of east
        return .5 * (np.outer(u(ax), u(ax)) - np.outer(u(ay), u(ay)))
    T = [tensor(46.455, -119.408, 125.9994, 215.9994), tensor(30.563, -90.774, 197.7165, 287.7165)]
    ra, sd, psi, ci = rng.uniform(0, 2 * np.pi, n), rng.uniform(-1, 1, n), rng.uniform(0, np.pi, n), rng.uniform(-1, 1, n)
    th = np.arccos(sd)
    m = np.stack([np.sin(ra) * np.cos(psi) - np.cos(ra) * np.cos(th) * np.sin(psi),
                  -np.cos(ra) * np.cos(psi) - np.sin(ra) * np.cos(th) * np.sin(psi), np.sin(th) * np.sin(psi)], -1)
    k = np.stack([-np.sin(ra) * np.sin(psi) - np.cos(ra) * np.cos(th) * np.cos(psi),
                  np.cos(ra) * np.sin(psi) - np.sin(ra) * np.cos(th) * np.cos(psi), np.sin(th) * np.cos(psi)], -1)
    r2 = 0
    for t in T:
        fp = np.einsum('ni,ij,nj->n', m, t, m) - np.einsum('ni,ij,nj->n', k, t, k)
        fx = np.einsum('ni,ij,nj->n', m, t, k) + np.einsum('ni,ij,nj->n', k, t, m)
        r2 = r2 + (fp * (1 + ci ** 2) / 2) ** 2 + (fx * ci) ** 2
    w = r2 ** 1.25
    return np.sum(w * np.cos(4 * psi)) / w.sum(), np.sum(w * np.sin(4 * psi)) / w.sum()


def strata(run, x, k=3):
    s = np.zeros(len(x), int)
    for r in np.unique(run):
        i = np.flatnonzero(run == r)
        s[i] = r * 10 + (np.argsort(np.argsort(x[i])) * k // max(len(i), 1))
    return s


def shuffle_in(rng, s):
    p = np.arange(len(s))
    for v in np.unique(s):
        i = np.flatnonzero(s == v)
        p[i] = rng.permutation(i)
    return p


def repeating(lm, rng, n=1000):
    """Strongest repeat in log mass, against smoothed redraws with the same mean and spread."""
    fr = np.linspace(1.2, 4, 90)                     # cycles per unit of ln(mass)
    pwr = lambda x: abs(np.exp(2j * np.pi * fr[:, None] * x).mean(1)) ** 2 * len(x)
    m, s, h = lm.mean(), lm.std(), .3
    y = [m + (rng.choice(lm, len(lm)) - m + h * s * rng.normal(size=len(lm))) / np.sqrt(1 + h * h) for _ in range(n)]
    o = pwr(lm)
    return o.max(), np.exp(1 / fr[np.argmax(o)]), [pwr(x).max() for x in y]


# Nine near-duplicates cut before looking at any result, to keep the list to 40.
CUT = {'S07', 'S11', 'O06', 'T07', 'T08', 'T12', 'P08', 'P10', 'D07'}


def run_all(C, S, W, pop, seed=0, nperm=2000, cal=None):
    """C: catalogue rows (all good events); S, W: samples and weights for black hole pairs, rows C['bbh']."""
    rng = np.random.default_rng(seed)
    R = []

    def add(i, q, stat, exp, seen, p, how, n):
        if i not in CUT:
            R.append(dict(id=i, question=q, statistic=stat, expected=exp, seen=seen, p=p, how=how, n=n))

    b = np.flatnonzero(C['bbh'])
    run, gps = C['run'][b], C['gps'][b]
    E = lambda f: np.sum(W * np.where(np.isfinite(f), f, 0), 1) + np.where(np.isfinite(f).any(1), 0, np.nan)
    inj, pw = pop.inj, pop.w
    # simulated detections weighted to the same mix of runs
    iw = np.zeros(len(pw))
    for r in range(2, 7):
        i = inj['run'] == r
        iw[i] = pw[i] / pw[i].sum() * np.sum(np.maximum(run, 2) == r) / len(run)
    I = lambda f: np.sum(iw * f)
    ise = 1 / np.sqrt(1 / np.sum(iw ** 2))              # relative size of simulation noise
    how_z = 'event-to-event scatter against simulated detections'

    def ztest(i, q, stat, f, g, scale=1.0):
        mu = I(g) if g is not None else 0.0
        sg = np.sqrt(max(I(g ** 2) - mu ** 2, 0)) * ise if g is not None else 0
        m, t, p, n = z_test(E(f), mu, sg)
        add(i, q, stat, mu, m, p, how_z, n)

    ra, dec, ct = S['ra'], S['dec'], np.cos(S['theta_jn'])
    V, Vi = vec(ra, dec), vec(inj['ra'], inj['dec'])
    ici = np.cos(inj['inc'])
    # ---- sky
    ztest('S01', 'More events in the north or south?', 'mean sin(declination)', np.sin(dec), Vi[:, 2])
    ztest('S02', 'More events near the celestial poles or equator?', 'mean sin^2(declination)', np.sin(dec) ** 2, Vi[:, 2] ** 2)
    ztest('S03', 'Do events avoid or favour the plane of our Galaxy?', 'mean |sin(galactic latitude)|', abs(V @ GAL), abs(Vi @ GAL))
    ztest('S04', 'Do events favour the plane of the Solar System?', 'mean |sin(ecliptic latitude)|', abs(V @ ECL), abs(Vi @ ECL))
    ztest('S05', 'More events along our motion through the cosmic background?', 'mean cosine to CMB dipole', V @ CMB, Vi @ CMB)
    # sidereal shuffle: keep each event fixed to the Earth, swap the times it could have happened
    mv = np.sum(W[..., None] * V, 1)
    cxy = mv[:, 0] + 1j * mv[:, 1]
    c2 = np.sum(W * np.cos(dec) ** 2 * np.exp(2j * ra), 1)
    g0 = gmst(gps)
    draws = pop.draw(rng, run, nperm)
    dg = gmst(inj['gps'][draws]) - g0
    null1 = abs(np.mean(cxy * np.exp(1j * dg), 1))
    null2 = abs(np.mean(c2 * np.exp(2j * dg), 1))
    how_s = 'events held fixed to the Earth, clock times redrawn from simulated detections'
    add('S06', 'Is one side of the sky (in right ascension) busier?', 'length of mean equatorial direction', null1.mean(), abs(cxy.mean()), mc_p(abs(cxy.mean()), null1), how_s, len(b))
    add('S07', 'Is there a two-sided pattern in right ascension?', 'second harmonic of right ascension', null2.mean(), abs(c2.mean()), mc_p(abs(c2.mean()), null2), how_s, len(b))
    # clustering on the sky: overlap of positions between pairs
    def pairs(m):
        d = m @ m.T
        i = np.triu_indices(len(m), 1)
        return np.sum(d[i] ** 3)
    nl = []
    for k in range(min(400, nperm)):
        e = np.exp(1j * dg[k]) * cxy
        nl.append(pairs(np.stack([e.real, e.imag, mv[:, 2]], 1)))
    o = pairs(mv)
    add('S08', 'Do events clump together on the sky?', 'sum of cubed cosines between average positions', np.mean(nl), o, mc_p(o, nl), how_s, len(b))
    # masses, spins and distances by direction
    mcs, chi, lz = E(LN(S['chirp_mass_source'])), E(S['chi_eff']), E(LN(S['redshift']))
    st = strata(run, E(LN(S['network_optimal_snr'])) if np.isfinite(S['network_optimal_snr']).any() else mcs)
    def dip(x):
        x = x - np.array([x[st == s].mean() for s in st])
        return np.linalg.norm(np.mean(x[:, None] * mv, 0))
    perms = [shuffle_in(rng, st) for _ in range(nperm)]
    how_p = 'shuffled between events of the same run and similar loudness'
    for i, q, x in (('S09', 'Are heavy pairs on one side of the sky?', mcs), ('S10', 'Are spins different on one side of the sky?', chi),
                    ('S11', 'Are distances different on one side of the sky?', lz)):
        nl = [dip(x[p]) for p in perms]
        add(i, q, 'length of dipole (property times direction)', np.mean(nl), dip(x), mc_p(dip(x), nl), how_p, len(b))

    # ---- orientation
    ztest('O01', 'Right number of face-on and edge-on orbits?', 'mean |cos(viewing angle)|', abs(ct), abs(ici))
    ztest('O02', 'Do orbits turn clockwise as often as anticlockwise?', 'mean sign of cos(viewing angle)', np.sign(ct), None)
    ztest('O03', 'Does the turning sense differ between north and south?', 'mean sign(cos angle) x sin(declination)', np.sign(ct) * V[..., 2], None)
    tw = E(np.sign(ct))
    cx = np.sum(W * np.sign(ct) * np.cos(dec) * np.exp(1j * ra), 1)
    nl = abs(np.mean(cx * np.sign(rng.uniform(-1, 1, (nperm, len(b)))), 1))
    add('O04', 'Is there a direction towards which orbits turn one way?', 'dipole of turning sense in right ascension', nl.mean(), abs(cx.mean()), mc_p(abs(cx.mean()), nl), 'turning sense flipped at random', len(b))
    if np.isfinite(S['psi']).any():
        ec, es = psi_expect(np.random.default_rng(5))
        for i, q, f, mu in (('O05', 'Are orbits tilted a preferred way on the sky (1)?', np.cos(4 * S['psi']), ec), ('O06', 'Are orbits tilted a preferred way on the sky (2)?', np.sin(4 * S['psi']), es)):
            m, t, p, n = z_test(E(f), mu)
            add(i, q, 'mean ' + ('cos' if i == 'O05' else 'sin') + '(4 x polarisation angle)', mu, m, p, 'event scatter against a two-detector simulation', n)
        # The part of the axis lying on the sky is only known up to a reversal, so only the part
        # along our line of sight counts.
        J = np.sum(W[..., None] * -ct[..., None] * V, 1)
        nl = [np.linalg.norm(np.mean(J * rng.choice([-1, 1], len(b))[:, None], 0)) for _ in range(nperm)]
        o = np.linalg.norm(J.mean(0))
        add('O07', 'Do the spin axes of all the pairs point the same way in space?', 'length of mean spin-axis vector (line-of-sight part)', np.mean(nl), o, mc_p(o, nl), 'axis reversed at random', len(b))
    # ---- time
    ab = np.arange(len(C['gps']))
    big = C['run'] >= 2
    aw = inj['run']
    dr = pop.draw(rng, C['run'][big], 1000)
    tg = C['gps'][big]
    how_t = 'compared with times of simulated detections in the same run'
    for i, q, f in (('T01', 'Do events favour a time of day?', lambda t: utc_hour(t) / 24), ('T02', 'Do events favour a time of the star clock?', lambda t: gmst(t) / 2 / np.pi),
                    ('T03', 'Do events favour a day of the week?', lambda t: (jd_ut(t) / 7) % 1), ('T04', 'Do events follow the Moon?', moon_phase), ('T05', 'Do events follow the seasons?', year_phase)):
        ref = np.sort(f(inj['gps'][dr[:400].ravel()]))
        o = kuiper(f(tg), ref)
        nl = [kuiper(f(inj['gps'][d]), ref) for d in dr[400:]]
        add(i, q, "Kuiper distance", np.mean(nl), o, mc_p(o, nl), how_t, big.sum())
    def gaps(t):
        d = np.diff(np.sort(t))
        return np.array([np.sum(d < 6 * 3600), np.std(LN(np.maximum(d, 1)))])
    nl = np.array([gaps(inj['gps'][d]) for d in dr])
    o = gaps(tg)
    add('T06', 'Do events come in quick bursts?', 'number of gaps under six hours', nl[:, 0].mean(), o[0], mc_p(o[0], nl[:, 0], 'both'), how_t, big.sum())
    add('T07', 'Are the gaps between events too regular or too ragged?', 'spread of log gaps', nl[:, 1].mean(), o[1], mc_p(o[1], nl[:, 1], 'both'), how_t, big.sum())
    tref = np.sort(inj['gps'][dr[:200].ravel()])
    tref = {k: tref[run_of(tref) == k] for k in range(2, 7)}
    def drift(t):
        r = run_of(t)
        return max(max(ecdf_gaps(t[r == k], tref[k])) * np.sqrt((r == k).sum()) for k in range(2, 7))
    nl = [drift(inj['gps'][d]) for d in dr[200:600]]
    o = drift(tg)
    add('T08', 'Does the event rate change during a run?', 'largest scaled KS distance over runs', np.mean(nl), o, mc_p(o, nl), how_t, big.sum())
    mcd = E(LN(S['chirp_mass']))
    prm = [shuffle_in(rng, run) for _ in range(nperm)]
    for i, q, x in (('T09', 'Are neighbours in time alike in mass?', mcd), ('T10', 'Are neighbours in time alike in spin?', chi)):
        f = lambda x: np.mean(abs(np.diff(x)))
        nl = [f(x[p]) for p in prm]
        add(i, q, 'mean difference between consecutive events', np.mean(nl), f(x), mc_p(f(x), nl, 'both'), 'order shuffled within each run', len(b))
    for i, q, x in (('T11', 'Do masses drift with date?', mcs), ('T12', 'Do spins drift with date?', chi)):
        def f(x):
            return sum(np.sum((stats.rankdata(x[run == r]) - (np.sum(run == r) + 1) / 2) * (np.arange(np.sum(run == r)))) / max(np.sum(run == r), 1) ** 2 for r in np.unique(run))
        nl = [f(x[p]) for p in prm]
        add(i, q, 'rank trend within runs', np.mean(nl), f(x), mc_p(f(x), nl, 'both'), 'order shuffled within each run', len(b))
    # ---- instruments
    if np.isfinite(S['H1_matched_filter_snr_abs']).any():
        res = {d: E(S[f'{d}1_matched_filter_snr_abs'] - S[f'{d}1_optimal_snr']) for d in 'HLV'}
        both = np.isfinite(res['H'] + res['L'])
        def paired(i, q, stat, x, mu=0.0):
            m, t, p, n = z_test(x, mu)
            add(i, q, stat, mu, m, p, 'event-to-event scatter', n)
        paired('D01', 'Do the two LIGO sites match the predicted signal equally well?', 'mean (H residual - L residual), signal-to-noise units', res['H'] - res['L'])
        ang = {d: np.sum(W * np.sin(S[f'{d}1_matched_filter_snr_angle']) * S[f'{d}1_matched_filter_snr_abs'], 1) for d in 'HLV'}
        paired('D02', 'Is the signal phase shifted at Hanford relative to Livingston?', 'mean out-of-phase part (H - L)', ang['H'] - ang['L'])
        # The size of a noisy signal is always biased upwards, so test the out-of-phase part, whose average should be zero.
        paired('D03', 'Is the signal phase shifted at Virgo?', 'mean out-of-phase part, signal-to-noise units', ang['V'])
        x = (res['H'] - res['L'])[both]
        h = utc_hour(gps[both]) / 24
        f = lambda x: abs(np.mean((x - x.mean()) * np.exp(2j * np.pi * h)))
        nl = [f(rng.permutation(x)) for _ in range(nperm)]
        add('D04', 'Does the disagreement between sites follow the time of day?', 'daily harmonic of (H - L) residual', np.mean(nl), f(x), mc_p(f(x), nl), 'residuals shuffled', len(x))
        r_ = LN(E(S['H1_optimal_snr']) / E(S['L1_optimal_snr']))
        ok = np.isfinite(r_) & (run >= 2)
        good = (inj['h'] > 0) & (inj['l'] > 0)
        dd = dr = pop.draw(rng, run[ok], 1000)
        lr = np.where(good, LN(np.maximum(inj['h'], 1e-3) / np.maximum(inj['l'], 1e-3)), np.nan)
        nl = [np.nanstd(lr[d]) for d in dd]
        add('D05', 'Is the split of signal between sites more uneven than expected?', 'spread of log(H/L) signal strength', np.mean(nl), np.nanstd(r_[ok]), mc_p(np.nanstd(r_[ok]), nl, 'both'), 'simulated detections in the same run', ok.sum())
    if cal:
        # pull = (average after seeing the event - value assumed beforehand) / assumed uncertainty
        names = [n for n in cal if len([k for k in cal[n] if 'V1' not in k]) == 40]
        ks = [k for k in cal[names[0]] if 'amplitude' in k and 'V1' not in k]
        A = np.array([[cal[n][k] for k in ks] for n in names])
        t = lambda B: np.max(abs(B.mean(0) / (B.std(0) / np.sqrt(len(B)))))
        nl = [t(A * rng.choice([-1, 1], len(A))[:, None]) for _ in range(nperm)]
        kk = ks[int(np.argmax(abs(A.mean(0) / A.std(0))))][8:]
        add('D06', 'Do the events pull the amplitude calibration away from its measured value?', f'largest average pull over 20 points, in sigma ({kk})', np.mean(nl), t(A), mc_p(t(A), nl), 'sign of each event flipped', len(A))
    # ---- shapes and links between properties
    if np.isfinite(S['network_optimal_snr']).any():
        so = E(S['network_optimal_snr'])
        d = pop.draw(rng, run, 1000)
        thr = 12
        ref = inj['net'][d[:300].ravel()]
        ref = ref[ref > thr]
        x = so[so > thr]
        mu = np.mean(LN(ref / thr))
        nl = [np.mean(LN(s[s > thr] / thr)) for s in inj['net'][d[300:]]]
        o = np.mean(LN(x / thr))
        add('P01', 'Right number of very loud events?', 'mean log(loudness/12) above 12', mu, o, mc_p(o, nl, 'both'), 'simulated detections in the same run', len(x))
    # repeating pattern in log chirp mass
    o, ratio, nl = repeating(mcs, rng)
    add('P02', 'Do masses repeat at a fixed ratio?', f'strongest periodicity in ln(chirp mass) (ratio {ratio:.2f})', np.mean(nl), o, mc_p(o, nl), 'drawn from a smoothed version of the same masses', len(b))
    # ringdown pitch and the 60 Hz mains line
    fin = LN(32000 / (np.exp(E(LN(S['chirp_mass'] * (1 + S['mass_ratio']) ** 1.2 / S['mass_ratio'] ** .6))) * .95) * .53)
    nd = pop.draw(rng, run, 1000)
    mt = (inj['m1'] + inj['m2']) * (1 + inj['z'])
    fi = LN(32000 / (mt * .95) * .53)
    near = lambda x: np.mean([np.sum(abs(x - LN(l)) < .06) for l in (60, 120, 180)])
    nl = [near(fi[i]) for i in nd]
    add('P03', 'Do final pitches avoid the mains-power hum (60, 120, 180 Hz)?', 'events within 6% of a line, average per line', np.mean(nl), near(fin), mc_p(near(fin), nl, 'both'), 'simulated detections in the same run', len(b))
    how_r = 'shuffled between events of the same run and similar mass'
    sm = strata(run, mcs)
    pm = [shuffle_in(rng, sm) for _ in range(nperm)]
    def link(i, q, x, y, stat):
        def res(v):                       # ranks with each group's average removed
            v = stats.rankdata(v)
            return v - np.array([v[sm == s].mean() for s in sm])
        rx, ry = res(x), res(y)
        nl = [np.corrcoef(rx[p], ry)[0, 1] for p in pm]
        o = np.corrcoef(rx, ry)[0, 1]
        add(i, q, stat, np.mean(nl), o, mc_p(o, nl, 'both'), how_r, len(x))
    lq = E(S['mass_ratio'])
    link('P04', 'Is spin linked to how unequal the pair is?', chi, lq, 'rank correlation of aligned spin and mass ratio')
    # Helpful spins make a merger louder, so it is seen further away, and measurement errors in spin and
    # distance go together. Shuffling ignores both. Use simulated detections plus borrowed measurement errors.
    q5 = rng.integers(0, S['chi_eff'].shape[1], (nperm, len(b)))
    dc, dz = S['chi_eff'] - np.nanmean(S['chi_eff'], 1, keepdims=True), LN(S['redshift']) - np.nanmean(LN(S['redshift']), 1, keepdims=True)
    ichi = (inj['m1'] * inj['a1'] * np.cos(inj['t1']) + inj['m2'] * inj['a2'] * np.cos(inj['t2'])) / (inj['m1'] + inj['m2'])
    def rho(c, z, m, r):
        g = strata(r, m)
        c, z = [v - np.array([v[g == s].mean() for s in g]) for v in (stats.rankdata(c), stats.rankdata(z))]
        return np.corrcoef(c, z)[0, 1]
    nl = []
    for d, u in zip(pop.draw(rng, run, nperm), q5):
        e = np.argsort(mcs)[np.argsort(np.argsort(pop.mc[d]))]      # borrow errors from an event of like mass
        nl.append(rho(ichi[d] + dc[e, u], LN(inj['z'][d]) + dz[e, u], LN(pop.mc[d]), run))
    o = rho(chi, lz, mcs, run)
    add('P05', 'Is spin linked to distance?', 'rank correlation of aligned spin and redshift', np.mean(nl), o, mc_p(o, nl, 'both'), 'simulated detections with measurement errors added', len(b))
    link('P06', 'Is the size of the spin (either way) linked to distance?', abs(chi - np.median(chi)), lz, 'rank correlation of |spin offset| and redshift')
    link('P07', 'Is spin linked to viewing angle?', chi, E(abs(ct)), 'rank correlation of aligned spin and |cos angle|')
    link('P08', 'Is mass ratio linked to viewing angle?', lq, E(abs(ct)), 'rank correlation of mass ratio and |cos angle|')
    if np.isfinite(S['chi_p']).any():
        link('P09', 'Is wobble (precession) linked to turning sense?', E(S['chi_p']), tw, 'rank correlation of chi_p and turning sense')
        link('P10', 'Is aligned spin linked to turning sense?', chi, tw, 'rank correlation of aligned spin and turning sense')
        for i, q, x in (('P11', 'Do the two spins favour an angle to each other?', S['phi_12']), ('P12', 'Do spins favour one part of their wobble?', S['phi_jl'])):
            z = np.sum(W * np.exp(1j * x), 1)
            nl = abs(np.mean(z * np.exp(2j * np.pi * rng.uniform(size=(nperm, len(z)))), 1))
            add(i, q, 'length of mean angle vector', nl.mean(), abs(z.mean()), mc_p(abs(z.mean()), nl), 'angles rotated at random (flat prior)', len(z))
    return R
