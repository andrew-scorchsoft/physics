"""Referee's own look at the black hole mass pattern on the hidden half: is a repeating ratio needed, and does the choice of 1.84 and 8.0 matter?
usage: GW=folder SPLIT=SPLIT.csv python3 -I gw_own.py"""
import os, csv, glob, numpy as np
from scipy.stats import norm
D = os.environ['GW']; half = {r['event']: r['half'] for r in csv.DictReader(open(os.environ['SPLIT']))}; rng = np.random.default_rng(9)
import json
ev = json.load(open(D+'/gwtc.json'))['events'].values(); m = {'open': [], 'hidden': []}
for v in ev:
    n = v['commonName']; f = glob.glob(f'{D}/pe/{n}*.npz')
    if not f or v['mass_2_source'] is None or v['mass_2_source'] <= 3 or not (v['far'] is not None and v['far'] < 1 or v['GPS'] < 1238166018): continue
    m[half[n]].append(np.log(np.median(np.load(f[0])['chirp_mass_source'])))
o, h = (np.sort(np.array(m[k])) for k in ('open', 'hidden')); H = lambda l, r=1.84, a=8.: np.cos(2*np.pi*(l-np.log(a))/np.log(r)).mean(-1); print('events', len(o), len(h), 'score open', round(H(o), 3), 'hidden', round(H(h), 3))
def em(l, k, n=300, tries=20):
    best = (-np.inf,)
    for _ in range(tries):
        mu, s, w = rng.choice(l, k), np.full(k, l.std()/2), np.full(k, 1/k)
        for _ in range(n):
            p = w*norm.pdf(l[:, None], mu, s); q = p/p.sum(1, keepdims=True); N = q.sum(0)+1e-9; w = N/len(l); mu = (q*l[:, None]).sum(0)/N; s = np.sqrt((q*(l[:, None]-mu)**2).sum(0)/N).clip(.05)
        L = np.log((w*norm.pdf(l[:, None], mu, s)).sum(1)).sum()
        if L > best[0]: best = (L, w, mu, s)
    return best
# Null learned ONLY from the open half, then applied to the hidden half: nothing about the hidden half is used to build it
for k in (2, 3, 4):
    L, w, mu, s = em(o, k); c = rng.choice(k, (40000, len(h)), p=w/w.sum()); sim = H(mu[c]+s[c]*rng.normal(size=c.shape)); Lh = np.log((w*norm.pdf(h[:, None], mu, s)).sum(1)).sum()
    i = np.argsort(mu); print(f'{k} bumps from open half at {np.exp(mu[i]).round(1)}, widths {s[i].round(2)}, shares {w[i].round(2)}: hidden log-likelihood {Lh:.1f}; score such bumps give {sim.mean():.3f} +- {sim.std():.3f}, seen {H(h):.3f}, p {np.mean(sim >= H(h)):.3f}')
# scan ratio and start on the hidden half: is 1.84 special?
R = np.exp(np.linspace(np.log(1.4), np.log(3.6), 300)); amp = np.array([abs(np.exp(2j*np.pi*h/np.log(r)).mean()) for r in R]); print('hidden half: five strongest ratios', [(round(R[j], 2), round(amp[j], 2)) for j in np.argsort(-amp) if amp[j] == amp[max(0, j-8):j+9].max()][:5], 'strength at 1.84', round(abs(np.exp(2j*np.pi*h/np.log(1.84)).mean()), 3))
