import os, glob, numpy as np
from common import *
from tests import Population


def load(D, split, half):
    """Events in one half with false alarm rate below 1/yr; black hole pairs flagged and sampled."""
    C = catalogue(D, split, half)
    have = np.array([bool(glob.glob(f'{D}/pe/{n}*.npz')) for n in C['name']])
    keep = C['good']
    C = {k: v[keep] for k, v in C.items()}
    C['bbh'] = have[keep] & (C['m2'] > 3)
    S, cal = samples(D, C['name'][C['bbh']])
    inj = dict(np.load(D + '/found.npz'))
    pop = Population(inj, np.exp(np.median(np.log(S['chirp_mass_source']), 1)))
    p = D + '/calibration_priors.json'
    prior = json.load(open(p)) if os.path.exists(p) else {}
    pull = {n: {k: (c[k].mean() - prior[n][k][0]) / prior[n][k][1] for k in c if k in prior[n]}
            for n, c in cal.items() if prior.get(n)}
    return C, S, pop.pe_weights(S), pop, pull


def fake(pop, runs, rng, n=1):
    """A made-up catalogue of simulated detections, one per event, with exact values."""
    i = pop.draw(rng, runs)[0]
    j = pop.inj
    order = np.lexsort((j['gps'][i], runs))
    i = i[order]
    c = lambda x: x[i][:, None]
    m1, m2, z = c(j['m1']), c(j['m2']), c(j['z'])
    mc = (m1 * m2) ** .6 / (m1 + m2) ** .2
    s1, s2 = c(j['a1'] * np.cos(j['t1'])), c(j['a2'] * np.cos(j['t2']))
    nan = np.full(m1.shape, np.nan)
    S = {k: nan for k in COLS}
    S.update(ra=c(j['ra']), dec=c(j['dec']), theta_jn=c(j['inc']), chirp_mass_source=mc, chirp_mass=mc * (1 + z),
             mass_1_source=m1, mass_2_source=m2, mass_ratio=m2 / m1, redshift=z, luminosity_distance=c(j['dl']),
             chi_eff=(m1 * s1 + m2 * s2) / (m1 + m2), a_1=c(j['a1']), a_2=c(j['a2']),
             network_optimal_snr=c(j['net']))
    C = dict(gps=j['gps'][i], run=runs[order], bbh=np.ones(len(i), bool))
    return C, S, np.ones(m1.shape)
