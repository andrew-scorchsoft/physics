"""Reruns the main numbers and checks them. About a minute. Prints PASS or FAIL per line."""
import sys
import numpy as np
import cosmo, kill_test, modes, cutoffs, phantom, fit

bad = 0
def check(name, ok, val=""):
    global bad; bad += not ok; print("PASS" if ok else "FAIL", name, val)

rows = {(r["cutoff"], r["ell_m"], r["epoch"][:4]): float(r["dNeff"]) for r in kill_test.run(False)}
check("nucleosynthesis safe at 1 mm (claim T05-16 false)", rows["physical", 1e-3, "nucl"] < 1e-25, rows["physical", 1e-3, "nucl"])
check("still safe with a comoving cut-off", rows["comoving", 1e-3, "nucl"] < 1e-3, rows["comoving", 1e-3, "nucl"])
a, r = cosmo.history(); i = np.searchsorted(a, 1e-7)
rad = lambda j: r[j]*a[j]**4 / cosmo.time_of(a[j])**3
check("noise/radiation ratio grows as time cubed", abs(rad(i)/rad(np.searchsorted(a, 1e-9)) - 1) < .02)

for k in (3., 10., 30.):
    y = modes.moments_rad(k, 40., 5.); v = 25*(y[2]+k*k*y[0])/modes.closed_rad(k, 40., 5.)
    check(f"mode k={k}: moments match closed form", abs(v-1) < .01, round(v, 4))
m, s, t = modes.mc_rad(10., 5.); check("Monte Carlo mode", abs(m-t) < 4*s, (round(m, 2), round(t, 2)))
e1, e2 = modes.energy_sum_rad(40., 5.); check("sum over modes gives Q t/3", abs(e1/e2-1) < .01, round(e1/e2, 4))
for k in (100., 300.):
    u, v = modes.moments_lcdm(k, 1e4); check(f"mode k={k} H0 to today", abs(u/v-1) < 1e-3, round(u, 4))
# planted failure: forgetting the redshift must not pass
check("planted: no redshift is caught", abs(e1/(e2*3)-1) > .5)

lim = {}
for cl, want in (("A", cutoffs.QA), ("B", cutoffs.QB)):
    q, c = fit.limit(cl); lim[cl] = q; check(f"expansion limit, closure {cl}", abs(q-want) < .05, round(q, 2))
(lo, hi), I = cutoffs.region(False), cutoffs.ligo(1)[1]
check("LIGO limits", abs(lo/7.85e-68-1) < .01 and abs(hi/2.265e-67-1) < .01, (lo, hi))
check("friction formula good to 6%", abs(I/.5-1) < .06, round(I, 3))
l = [cutoffs.ell_min(cutoffs.FLOOR_T, q) for q in (cutoffs.QA, cutoffs.QB)]
check("cut-off longer than about 30 m at the weakest coupling", 25 < l[1] < l[0] < 50, np.round(l, 1))
qk, qw = cutoffs.one_variable_kernels()
check("f(k) excluded by > 10^23, f(omega) by > 10^11", qk/cutoffs.QB > 1e23 and qw/cutoffs.QB > 1e11, (qk/cutoffs.QB, qw/cutoffs.QB))

less, tr, thr, ok = phantom.algebra()
check("constraint drift 5 : -1/2, threshold 3/13", ok and (less, tr) == (5, -phantom.sp.Rational(1, 2)) and thr == phantom.sp.Rational(3, 13), (less, tr, thr))
for k, want in (("traceless", -4e-4), ("trace", 1e-4)):
    m, s = phantom.simulate(k, n=40000); m0 = phantom.simulate(k, n=200, noise=False)[0]
    check(f"simulated dust from {k} noise", abs(m-m0-want) < 5*s, (round(m*1e4, 3), "+-", round(s*1e4, 3), "x 1e-4"))
print("all passed" if not bad else f"{bad} FAILED"); sys.exit(bad > 0)
