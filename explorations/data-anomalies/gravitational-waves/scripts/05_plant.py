"""Can the tests find a planted signal, and do they stay quiet on scrambled data?
Made-up catalogues are drawn from the simulated detections, so selection is built in.
Usage: python -I 05_plant.py DATA_DIR SPLIT.csv OUT.csv N"""
import sys, os, csv
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from load import *
from tests import run_all, repeating
D, split, out, N = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
C0, S0, W0, pop, _ = load(D, split, 'open')
runs = np.sort(C0['run'][C0['bbh']])
runs = np.maximum(runs, 2)
rng = np.random.default_rng(99)


def thin(C, S, W, keep):
    return {k: v[keep] for k, v in C.items()}, {k: v[keep] for k, v in S.items()}, W[keep]


def catalogue_with(kind):
    """kind None: nothing planted. Otherwise make three times too many and keep by rule, or edit."""
    if kind is None:
        return fake(pop, runs, rng)
    C, S, W = fake(pop, np.repeat(runs, 3), rng)
    n = len(C['gps'])
    u = rng.uniform(size=n)
    pr = np.ones(n)
    if kind == 'one side of the sky 60% busier than the other':
        pr = 1 + .23 * 2 * np.cos(S['ra'][:, 0] - 1.0) * np.cos(S['dec'][:, 0])
    if kind == '65% of orbits anticlockwise':
        pr = np.where(np.cos(S['theta_jn'][:, 0]) > 0, .65, .35)
    if kind == 'events twice as likely in one half of the day':
        pr = np.where(utc_hour(C['gps']) < 12, 1., .5)
    if kind == 'northern events 1.5 times as likely':
        pr = np.where(S['dec'][:, 0] > 0, 1.5, 1.)
    q = u / (pr / pr.max())
    keep = np.sort(np.concatenate([np.flatnonzero(C['run'] == r)[np.argsort(q[C['run'] == r])[:np.sum(runs == r)]] for r in np.unique(runs)]))
    C, S, W = thin(C, S, W, keep)
    if kind == 'spin shifts by 0.05 for each doubling of distance':
        S['chi_eff'] = S['chi_eff'] + .05 * np.log2(S['redshift'] / np.median(S['redshift']))
    return C, S, W


kinds = [None, 'one side of the sky 60% busier than the other', '65% of orbits anticlockwise',
         'events twice as likely in one half of the day', 'northern events 1.5 times as likely',
         'spin shifts by 0.05 for each doubling of distance', 'a third of masses stacked at a repeating ratio of 1.9']
target = {1: 'S06', 2: 'O02', 3: 'T01', 4: 'S01', 5: 'P05', 6: 'P02'}
rows = []
for j, kind in enumerate(kinds):
    P = {}
    if target.get(j) == 'P02' or j == 0:
        # The simulated detections copy the real mass peaks, so this test gets its own two-lump masses.
        nt = N if j == 0 else max(N // 3, 10)
        for t in range(nt):
            i = rng.uniform(size=len(runs)) < .3
            l = np.where(i, rng.normal(np.log(9), .3, len(runs)), rng.normal(np.log(27), .4, len(runs)))
            if j:
                k = rng.uniform(size=len(runs)) < .33
                l = np.where(k, np.round((l - 2.1) / np.log(1.9)) * np.log(1.9) + 2.1, l)
            o, _, nl = repeating(l, rng, 300)
            P.setdefault('P02', []).append(mc_p(o, nl))
    for t in range(N if j == 0 else max(N // 3, 10)):
        if target.get(j) == 'P02':
            break
        for r in run_all(*catalogue_with(kind), pop, seed=1000 * j + t, nperm=300):
            if r['id'] != 'P02':
                P.setdefault(r['id'], []).append(r['p'])
    if j == 0:
        a = np.array(list(P.values()))
        for i, p in P.items():
            rows.append(['scrambled', i, len(p), round(np.mean(np.array(p) < .05), 3), round(float(np.median(p)), 3)])
        print('scrambled: share of p<0.05', np.nanmean(a < .05), 'p<0.01', np.nanmean(a < .01))
    else:
        p = P[target[j]]
        rows.append([kind, target[j], len(p), round(np.mean(np.array(p) < .05), 3), round(float(np.median(p)), 3)])
        print(rows[-1], flush=True)
with open(out, 'w') as f:
    w = csv.writer(f, lineterminator='\n')
    w.writerow(['data', 'test', 'trials', 'share_with_p_below_0.05', 'median_p'])
    w.writerows(rows)
