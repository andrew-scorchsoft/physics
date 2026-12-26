"""Reruns the main numbers and checks them. About a minute. Prints PASS or FAIL per line."""
import sys
import numpy as np
import cosmo, kill_test, modes, cutoffs, phantom, fit
import interference as si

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
l = [cutoffs.ell_min(cutoffs.FLOOR_2011, q) for q in (cutoffs.QA, cutoffs.QB)]
check("old claim, 2011 molecules: cut-off 30 to 42 m", 25 < l[1] < l[0] < 50, np.round(l, 1))
l = [cutoffs.ell_min(cutoffs.FLOOR_T, q) for q in (cutoffs.QA, cutoffs.QB)]
check("2025 clusters, weakest reading: 450 to 630 m", 440 < l[1] < l[0] < 640, np.round(l))
qk, qw = cutoffs.one_variable_kernels()
check("f(k) excluded by > 10^23, f(omega) by > 10^11", qk/cutoffs.QB > 1e23 and qw/cutoffs.QB > 1e11, (qk/cutoffs.QB, qw/cutoffs.QB))

less, tr, thr, ok = phantom.algebra()
check("constraint drift 5 : -1/2, threshold 3/13", ok and (less, tr) == (5, -phantom.sp.Rational(1, 2)) and thr == phantom.sp.Rational(3, 13), (less, tr, thr))
for k, want in (("traceless", -4e-4), ("trace", 1e-4)):
    m, s = phantom.simulate(k, n=40000); m0 = phantom.simulate(k, n=200, noise=False)[0]
    check(f"simulated dust from {k} noise", abs(m-m0-want) < 5*s, (round(m*1e4, 3), "+-", round(s*1e4, 3), "x 1e-4"))
s2, s0, thr, vec, tt = phantom.conserved(); A = phantom.sp.Symbol("A")
check("conserved kernel: 5 and -1/2 for uniform noise, threshold 3/10", (s2.subs(A, 1), s0.subs(A, 1), thr) == (5, -phantom.sp.Rational(1, 2), phantom.sp.Rational(3, 10)))
check("wave part of the conserved kernel is 1 per wave at every k", tt == [1, 1])
check("vector part has negative power for slow noise (w < k)", vec.subs(A, .25/(.25-1)) < 0, vec)

eps = si.loss_allowed(); check("allowed loss exponent from the experiment's own limit", abs(eps-.34) < .005, round(eps, 3))
rows = dict(si.conventions(eps)); D = list(rows.values())
check("window shut for nuclei, ball, and two of three published volumes", min(D[:5]) > hi, "%.1e" % min(D[:5]))
check("ball reading shut by about 800", 700 < D[2]/hi < 950, round(D[2]/hi))
check("window left by spread cubed: 10 (uniform), 3.6 (log-uniform)", abs(hi/D[6]-10.4) < .2 and abs(lo/D[6]-3.6) < .1, (round(hi/D[6], 1), round(lo/D[6], 1)))
check("floor used in cutoffs.py is the same number", abs(D[6]/cutoffs.FLOOR_T-1) < .01)
check("ball: formula in space and in wavenumber agree", abs(si.ball()/si.ball(1e-11)-1) < .03)
b1, b2 = si.blur_from_sodium(hi, eps), si.blur_from_xrays(hi)
check("blur must exceed 15 nm (sodium) and 1 micrometre (X-rays)", 1.4e-8 < b1 < 1.7e-8 and 1e-6 < b2 < 1.1e-6, (b1, b2))
c1, c2 = si.next_cluster(); check("a 1 MDa, 25 m/s run shuts every reading, by about 20", 18 < c1/hi < 24, round(c1/hi, 1))
check("one-loop running is far too small to help", si.running(hi) < 1e-60, si.running(hi))
for E0 in (.5, 1.5):
    r_, w_, s_ = si.simulate(E0, runs=1200); check(f"wave simulation, strength {E0}", abs(r_-w_) < 4*s_, (round(r_, 3), round(w_, 3), "+-", round(s_, 3)))
# planted failure: the wave-packet rule must not describe the simulated fringe
r_, w_, s_ = si.simulate(1.5, runs=1200); rule = np.exp(-1.5*(4/3*np.pi*si.R**3)/si.d**3)
check("planted: spread-cubed rule doesn't fit the simulation", abs(r_-rule) > 10*s_, (round(r_, 3), round(rule, 3)))
print("all passed" if not bad else f"{bad} FAILED"); sys.exit(bad > 0)
