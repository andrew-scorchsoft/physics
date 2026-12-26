"""Is there a positive blur wider than 0.1 mm that the 2020 torsion balance allows (T05-22's kill test)? Try a point that keeps
a share 1 - e of the mass, with a faint wide Gaussian tail holding the rest. Second method: the thesis's own limits for a wide,
weak Yukawa force (Table 11.4), since R is close to 1 - 2e(1 - tail). Needs THESIS and LEE_SRC."""
import numpy as np
import force as Fo
for e, w in ((.003, 2.), (.003, 3.), (.003, 5.), (.005, 3.), (.02, 3.)):       # share in the tail, its width along one axis in mm
    R = lambda q: ((1 - e) + e*np.exp(-np.minimum(q*q*w*w/2, 700)))**2
    c = Fo.F.solve(Fo.change(R, 1e9))[0] - Fo.C0
    print("share %.3f in a tail %.0f mm wide: spread %.3f mm along one axis, %.3f mm in all. Chi-squared change %+.2f (limit 6.17)" % (e, w, w*e**.5, w*(3*e)**.5, c), flush=True)
print("thesis, 95%: a -alpha force at 2 mm may be up to 0.0144 of gravity, at 5 mm 0.0121. A share of 0.003 needs about 0.006.")
