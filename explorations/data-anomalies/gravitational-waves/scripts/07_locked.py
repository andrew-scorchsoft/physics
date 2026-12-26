"""The four locked claims. Usage: python -I 07_locked.py DATA_DIR SPLIT.csv open|hidden"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from load import *
from ladder import *
D, split, half = sys.argv[1:4]
C, S, W, pop, cal = load(D, split, half)
l = np.log(np.nanmedian(S['chirp_mass_source'], 1))
rng = np.random.default_rng(777)
print(half, 'events', len(C['gps']), 'black hole pairs', len(l))
R = smooth_redraws(l, rng, 20000)

h = harmonic(l, 1.84, 8.0)
n = np.array([harmonic(x, 1.84, 8.0) for x in R])
print(f'L1 repeat: seen {h:.3f}, smooth masses give {n.mean():.3f} +/- {n.std():.3f}, p = {mc_p(h, n):.5f}')

c = half_rungs(l, (10.2, 19.4, 37.0))
n = np.array([half_rungs(x, (10.2, 19.4, 37.0)) for x in R])
print(f'L2 half-way gaps: seen {c}, smooth masses give {n.mean():.1f} +/- {n.std():.1f}, p = {mc_p(c, n, "low"):.5f}')

a, b = middle_rung(l, 9.8, (12.8, 16.5), 21.5), middle_rung(l, 33.5, (40, 52), 60)
p = stats.combine_pvalues([a[3], b[3]])[1]
print(f'L3 extra rungs: third {a[0]} of {a[0]+a[1]} (at most {a[2]:.2f} expected, p {a[3]:.3f}), fourth {b[0]} of {b[0]+b[1]} (at most {b[2]:.2f}, p {b[3]:.3f}), together p = {p:.4f}')

big = C['run'] >= 2
weekend = lambda t: np.mean(np.floor(jd_ut(t) + .5).astype(int) % 7 >= 5, -1)      # Saturday and Sunday, UTC
d = pop.draw(rng, C['run'][big], 5000)
n = weekend(pop.inj['gps'][d])
o = weekend(C['gps'][big])
print(f'L4 weekends: seen {o:.3f} of {big.sum()}, simulated detections give {n.mean():.3f} +/- {n.std():.3f}, p = {mc_p(o, n):.4f}')
