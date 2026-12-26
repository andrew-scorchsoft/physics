"""A cruder second look at anyshape.py: blurs of the form R = exp(-(k l)^p), each pushed to its own force limit with the full
(not linearised) fit. The least energy found must sit above the any-shape bound, and not far above. Needs THESIS and LEE_SRC."""
import sys
import numpy as np
import force as Fo, blur as B
for p in [float(x) for x in sys.argv[1:]] or (2, 3, 4, 6):
    f = lambda x, p=p: np.where(x > 60**(1/p), 0, np.exp(-np.minimum(x**p, 60))); Fo.SHAPES["test"] = (f, 10., None)
    ls = np.linspace(.018, .042, 13); c = np.array([Fo.chi("test", l) for l in ls])
    for rise in (6.17, 9.):
        l = np.interp(rise, np.maximum.accumulate(c), ls)
        R = f(B.k*l*1e-3); q = [B.least_q(t, R, False) for t in ("pathfinder", "sodium")]
        print("p = %4.1f: limit %.1f um at rise %.2f. Least q %.2g from Pathfinder (10^%.1f over), %.2g from sodium (10^%.1f over)" %
              (p, l*1e3, rise, q[0], np.log10(q[0]/B.QB), q[1], np.log10(q[1]/B.QB)), flush=True)
