"""Run before the real test. Counts, scrambled data and a planted gap. It never prints the real answer."""
import numpy as np, load as L
m, n = L.matched(); q = m['d4000_n']; big = abs(L.gap(m['Z'], m['z'])) >= 200
print('DESI rows, good DESI galaxies, Sloan rows:', n, '| matches', len(q), '| sky patches', len(np.unique(m['patch'])), '| over 200 km/s apart', big.sum())
print('matches per D4000 bin:', [int((L.inbin(q, b) & ~big).sum()) for b in L.BINS])
print('chance matches with DESI moved 1 arcminute:', len(L.matched(shift=1/60)[0]['Z']))
rng = np.random.default_rng(7); o = np.argsort(m['z']); blk = np.empty(len(q), int); blk[o] = np.arange(len(q))//50   # groups of 50 at similar redshift
def shuffle():
    p = np.lexsort((rng.random(len(q)), blk)); r = np.lexsort((np.arange(len(q)), blk)); w = q.copy(); w[r] = q[p]; return w
S = []; P = []; E = []
for t in range(300):
    w = shuffle(); S.append(L.stat(L.gap(m['Z'], m['z']), w))
    zs = m['z']-np.where(L.inbin(w, L.BINS[-1]), 15*(1+m['z'])/L.C, 0)     # plant: lower Sloan's redshift for "old" galaxies by 15 km/s
    y = L.gap(m['Z'], zs); P.append(L.stat(y, w))
    if t < 5: E.append(L.boot(lambda i: L.stat(y[i], w[i]), m['patch'], 300))
print(f'scrambled: mean {np.mean(S):+.2f}, spread {np.std(S):.2f} km/s, largest {np.max(np.abs(S)):.2f} (300 shuffles)')
print(f'planted +15: mean {np.mean(P):+.2f}, spread {np.std(P):.2f} km/s; bootstrap errors in 5 of them {np.round(E, 2)}')
