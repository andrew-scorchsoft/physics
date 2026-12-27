"""Section 4(d)'s 20 micrometres and 1.4 mm by my dual bound (a true lower bound; the referee's is a minimisation on a grid, so it should sit a little above)."""
import numpy as np, floor as F
one = lambda g: 1/g
for lo, hi, ref in ((1e4, 3e5, "0.32 um"), (1e6, 3e7, "2.3 um"), (1e8, 3e9, "20 um"), (1e10, 3e11, "170 um"), (1e12, 3e13, "1.4 mm")):
    b = max((F.dual(E, np.sqrt(lo*hi)*s, wd, p, one), E) for E in np.geomspace(5, 5e9, 50) for s in (.3, 1, 2) for wd in (2, 3.4) for p in (0, .5, 1) if abs(np.log(s))+wd/2 <= 3.41/2+1.3)
    g = np.sqrt(lo*hi); print(f"gam {lo:.0e} to {hi:.0e}: ell0 >= {b[0]*F.HBC:.1e} m from photons at {b[1]:.0e} eV (section 4: {ref}); length of those pairs, hbar c/sqrt(s) ~ {F.HBC*g/(2*b[1]):.0e} m", flush=True)
# exact extremal check: h(1/v^2)/h(0) between 1/R and R
s = np.exp(np.random.default_rng(0).normal(size=100000)*3); R = 1+s; t = np.exp(np.random.default_rng(1).normal(size=100000)*4); r = R*(1+t*t)/(R*R+t*t)
print("Harnack kernels: ratio/R max", (r/R).max(), " ratio*R min", (r*R).min())
print("Dual against the earlier referee's primal, their problem (T flat over the window; they get 6.6e-22 s for gam 1e8 to 3e9, 1.1e-19 s for 1e4 to 3e5):")
for lo, hi in ((1e8, 3e9), (1e4, 3e5)):
    print(f"   {lo:.0e} to {hi:.0e}: {max(F.dual(E, np.sqrt(lo*hi), np.log(hi/lo), p, np.ones_like) for E in np.geomspace(50, 1e7, 60) for p in (0, .5, 1, 2))*6.582e-16:.1e} s")
print("Fastest hiding place: least ell0 of [1+aZ(c)]^-n1 [1+aZ(1)]^-n2, Newton allows 7.1e-7 m (68%)")
for gc in (100, 150, 200, 300, 500):
    c = np.sqrt(1-gc**-2.); best = (9,)
    for n1, n2 in ((4, .2), (5, .2), (6, .3), (8, .3), (12, .5), (20, 1)):
        lo, hi = np.log(1e-9/F.HBC), np.log(1e-4/F.HBC)
        for _ in range(14):
            mid = (lo+hi)/2
            if F.glow(c, np.exp(mid), n1, n2).max() < 1: hi = mid
            else: lo = mid
        best = min(best, (np.exp(hi)*F.HBC*(n1+n2), n1, n2))
    print(f"   gam_c = {gc}: ell0 = {best[0]:.1e} m, n = {best[1:]}", flush=True)
