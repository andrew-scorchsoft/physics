"""How small a planted timing signal would we have caught 95% of the time? Open half, scrambled first, 100 tries per size.
The plant goes into the finished residuals, so it ignores whatever the timing fit would have soaked up."""
import runpy, sys, numpy as np, pulsar_tests as P
from common import *
src = open(HERE + '/checks.py').read().split('hits = {')[0]; exec(src)
day = np.floor(base.mjd * 2).astype(int); u, di = np.unique(day, return_inverse=True)
for name, make, sizes in (
    ('P04', lambda s, a: a * r.standard_normal(len(u))[di], (.01, .02, .03)),
    ('P06', lambda s, a: a * np.sum(r.standard_normal((len(u), 3))[di] * s.v[s.psr], 1), (.05, .07, .1)),
    ('P10', lambda s, a: a * np.sum(P.moon(s.mjd)[0] * s.v[s.psr], 1), (.002, .005, .01)),
    ('P12', lambda s, a: a * np.cos(3 * P.sunlon(s.mjd)), (.005, .01, .02)),
    ('P07', lambda s, a: a * ((np.floor(s.mjd).astype(int) + 2) % 7 == 0), (.02, .035, .05))):
    for a in sizes:
        h = sum(P.TESTS[name](rebuild(t, t.us + make(t, a)))[1] < .05 for t in (scramble(base) for _ in range(100))); print(name, f'{a*1000:.0f} ns found {h}/100', flush=True)
