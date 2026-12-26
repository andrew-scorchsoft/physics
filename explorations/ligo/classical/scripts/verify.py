"""Reruns the main numbers and checks them, in about half a minute. Prints PASS or FAIL per line.
The slow simulations and fits run side by side in at most 3 processes, one thread each."""
import multiprocessing, os, sys
from concurrent.futures import ProcessPoolExecutor
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import cosmo, kill_test, modes, cutoffs, phantom, fit
import interference as si
import bound as bd, heat as ht

pool = ProcessPoolExecutor(3, mp_context=multiprocessing.get_context("fork"))
FIT = {cl: pool.submit(fit.limit, cl) for cl in "AB"}
WAVE = {E0: pool.submit(si.simulate, E0, runs=1200) for E0 in (.5, 1.5)}
DUST = {k: (pool.submit(phantom.simulate, k, n=40000), pool.submit(phantom.simulate, k, n=200, noise=False)) for k in ("traceless", "trace")}
MODE = pool.submit(modes.mc_rad, 10., 5.)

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
m, s, t = MODE.result(); check("Monte Carlo mode", abs(m-t) < 4*s, (round(m, 2), round(t, 2)))
e1, e2 = modes.energy_sum_rad(40., 5.); check("sum over modes gives Q t/3", abs(e1/e2-1) < .01, round(e1/e2, 4))
for k in (100., 300.):
    u, v = modes.moments_lcdm(k, 1e4); check(f"mode k={k} H0 to today", abs(u/v-1) < 1e-3, round(u, 4))
# planted failure: forgetting the redshift must not pass
check("planted: no redshift is caught", abs(e1/(e2*3)-1) > .5)

lim = {}
for cl, want in (("A", cutoffs.QA), ("B", cutoffs.QB)):
    q, c = FIT[cl].result(); lim[cl] = q; check(f"expansion limit, closure {cl}", abs(q-want) < .05, round(q, 2))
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
    m, s = DUST[k][0].result(); m0 = DUST[k][1].result()[0]
    check(f"simulated dust from {k} noise", abs(m-m0-want) < 5*s, (round(m*1e4, 3), "+-", round(s*1e4, 3), "x 1e-4"))
s2, s0, thr, vec, tt = phantom.conserved(); A = phantom.sp.Symbol("A")
check("conserved kernel: 5 and -1/2 for uniform noise, threshold 3/10", (s2.subs(A, 1), s0.subs(A, 1), thr) == (5, -phantom.sp.Rational(1, 2), phantom.sp.Rational(3, 10)))
check("wave part of the conserved kernel is 1 per wave at every k", tt == [1, 1])
check("vector part has negative power for slow noise (w < k)", vec.subs(A, .25/(.25-1)) < 0, vec)

eps = si.loss_allowed(); check("allowed loss exponent from the experiment's own limit", abs(eps-.3385) < .002 and abs(bd.allowed(si.M, si.V)/eps-1) < 1e-3, round(eps, 4))
check("radius 4.1 nm, gap 107 nm, flight 12.3 ms", abs(si.R-4.11e-9) < 2e-11 and abs(si.SMAX-1.07e-7) < 1e-9 and abs(si.T-12.29e-3) < 1e-5)
check("LIGO ceilings, formula of 2605.05375", abs(bd.ceiling(7.5e-10)/2.44e-67-1) < .005 and abs(bd.ceiling(2.6e-10)/8.47e-68-1) < .005)
check("model fringe contrast near the measured 0.10 with no fitted scale", .10 < 2*abs(bd.fringe(si.M, si.V)[0])/bd.fringe(si.M, si.V)[1] < .16)
F = dict(bd.cases()); f = list(F.values())
for name, want in zip(F, (640, 1847, 677, 668, 673, 789, 592, 647, 610, 675, 720, 563, 981)):
    check("factor: "+name, abs(F[name]/want-1) < .01, round(F[name]))
check("from 820 to 640, step by step", all(abs(x/w-1) < .01 for (c, x), w in zip(bd.step_by_step(), (825, 758, 703, 668, 640))), [round(x) for c, x in bd.step_by_step()])
m1, m2, y1, y2 = bd.overlap_check(); check("flight averages 0.97 (ball), 0.92 (any mass), by brute force", abs(m1-m2) < 1e-4 and abs(y1-y2) < 1e-4, (round(m2, 3), round(y2, 3)))
v = bd.window_rows(); pick = lambda k: (float("%.3g" % v[k]), float("%.3g" % (v[k]*7.5/2.6)))
check("nuclei short by 10^17; 2024 rule by 9 x 10^7; 2022 volume by 23 and 68", 1e17 < v["nuclei"] < 1.5e17 and abs(v["v2024"]/8.67e7-1) < .01 and abs(v["v2022"]-23.4) < .2, (pick("nuclei"), pick("v2024"), pick("v2022")))
check("2025 rule as printed, wave noise: 1.5 left, then short by 1.9", abs(1/v["v2025_tensor"]-1.53) < .02 and abs(pick("v2025_tensor")[1]-1.88) < .02, pick("v2025_tensor"))
check("2025 rule as printed, scalar noise: 6.1 left, then 2.1 left", abs(1/v["v2025_scalar"]-6.14) < .05 and abs(1/pick("v2025_scalar")[1]-2.13) < .02, pick("v2025_scalar"))
check("2025 volume, action's factors: 11 and 3.9 left", abs(1/v["v2025_action"]-11.1) < .1 and abs(1/pick("v2025_action")[1]-3.86) < .03, pick("v2025_action"))
bl = si.floor(si.points(np.hypot(si.zero_point(), si.SN)), eps)/bd.ceiling(7.5e-10); check("nuclei averaged over their vibration: short by 2 x 10^5", 1.5e5 < bl < 2e5, bl)
check("floor used in cutoffs.py is the same number", abs(v["v2025_action"]*bd.ceiling(7.5e-10)/cutoffs.FLOOR_T-1) < .02)
q1, q2 = bd.no_model(.10, .01, (143e3, 197e3), 180.), bd.no_model(.66, .09, (4e5, 1e6), 170.)
check("no model of grating strength: factor 50 (2025 run), 140 (0.4 to 1 MDa)", abs(q1[2]-52.5) < 1 and abs(q2[2]-138.5) < 2, (round(q1[2]), round(q2[2])))
q3, q4 = bd.no_model(.66, .09, (4e5, 1.1e6), 170.), bd.no_model(.66, .09, (4e5, 1.2e6), 170.)
check("the 140 is fragile: 33 if clusters reach 1.1 MDa, nothing at 1.2", abs(q3[2]-33) < 1 and q4[2] == 0, (round(q3[2]), round(q4[2])))
check("letting the fastest clusters off still leaves 49", abs(bd.fast_tail()-49.1) < .5, round(bd.fast_tail(), 1))
am = bd.all_missing(); check("all missing contrast blamed on gravity: above about 450 in 95% of draws, middle about 1,000", 440 < am[0] < 485 and 950 < am[1] < 1080, np.round(am))
os_ = bd.other_spread(); check("spread of 107 nm: 2024 rule short by 1.3 x 10^8; 2022 volume short by 29; 5.8 left; as printed 0.8 to 3.2 left", abs(os_[0]-29.1) < .3 and abs(1/os_[1]-5.83) < .05 and abs(1/os_[2]-.80) < .01 and abs(1/os_[3]-3.21) < .03 and abs(os_[4]/1.33e8-1) < .01 and abs(os_[2]-1.25) < .01, np.round([os_[0], 1/os_[1], 1/os_[2], 1/os_[3]], 2))
rng = np.random.default_rng(3); worst = 9.
for _ in range(200):                       # the inequality itself: random lumpy densities on a grid
    m = rng.exponential(1, 500)**rng.uniform(0, 4); worst = min(worst, (m**2).mean()/m.mean()**2)
check("Cauchy-Schwarz on 200 random densities", worst >= 1, round(worst, 3))
# Theorem 1 with moving parts. Our first wording was FALSE. The counterexample is planted here for good.
b0, b1, cap = bd.counterexample(); check("FALSE wording is caught: contrast rises from 0 to 0.549 above a claimed ceiling of 0", b0 < 1e-12 and abs(b1-np.exp(-.6)) < 1e-9)
check("corrected ceiling (starting trace norm) holds, and is reached, in the counterexample", abs(b1/cap-1) < 1e-9, (round(b1, 3), round(cap, 3)))
df, c0, c1, cap = bd.correlated_start(); check("second FALSE wording is caught: same inside on both paths, correlated with the path, contrast 0 to 0.449", df < 1e-12 and c0 < 1e-12 and abs(c1-np.exp(-.8)) < 1e-9, (round(c0, 3), round(c1, 3)))
check("starting trace norm still gives the right ceiling there", abs(c1/cap-1) < 1e-9)
sh = np.array([bd.internal_motion(seed=k) for k in range(300)]); ot = np.array([bd.internal_motion(seed=k, shared=False) for k in range(300)])
check("corrected theorem: 300 random starts, inside uncorrelated with the path", sh.max() <= 1, np.round(sh.max(0), 3))
check("any other start: the trace norm keeps its ceiling, the contrast breaks the old one", ot[:, 1].max() <= 1 < ot[:, 0].max(), np.round(ot.max(0), 3))
check("ball: formula in space and in wavenumber agree", abs(si.ball()/si.ball(1e-11)-1) < .03)
b1, b2, b3 = bd.blur(), bd.blur(2.6e-10), si.blur_from_xrays(hi)
check("blur must exceed 15 nm (sodium) and 1 micrometre (X-rays)", 1.45e-8 < b1 < 1.6e-8 and 2e-8 < b2 < 2.2e-8 and 1e-6 < b3 < 1.1e-6, (b1, b2, b3))
# Heat in solids (heat.py, Theorem 1)
L_, P_ = ht.diff_ligo(), ht.diff_pathfinder(); near = lambda x, y, t=.02: abs(x/y - 1) < t
f_, x_ = ht.floor_25_9(); check("(alpha - beta) x the noise in Newton's pull is at least 25/9, at beta = alpha/6", near(f_, 25/9, 1e-6) and abs(x_ - 1/6) < 1e-3, (round(f_, 6), round(x_, 4)))
r_, b_ = ht.least_constant(); check("least int |grad m|^2 is 45/(4 pi): 400 random lumps stay above, a^2 - r^2 reaches it", r_ > ht.BALL and near(b_, ht.BALL, 1e-5), (round(r_, 3), round(b_, 5)))
g_ = [ht.direct(k, M=m, q=q) for k, m, q in ((0, (1., 2.5), (.7, -.4)), (1, (3., .5), (-1., 2.)), (2, (1., 1.), (0., 0.)))]
check("heat formula: double commutator with H equals the sum over particles (interacting, overlapping, magnetic potential)", all(near(x, y, 1e-9) for x, y in g_), [round(x, 5) for x, y in g_])
s_, o_ = ht.smooth_total(); check("planted: 'a perfectly smooth total can't heat' is FALSE; its slope is 0, the parts' isn't", s_ < 1e-20 and o_ > 1, (s_, round(o_, 3)))
check("LIGO's cap: 584 W/kg at 3 angstroms, 1.42e5 at 1; gaps 5.8e12 and 1.4e15 (REFEREE had 594 from a rounded cap)", near(ht.heat(L_, 3e-10), 584, .002) and near(ht.heat(L_, 1e-10), 1.42e5, .003) and near(ht.heat((2/3)/2.4e-67, 3e-10), 594, .002), (round(ht.heat(L_, 3e-10), 1), ht.gap(L_, 3e-10), ht.gap(L_, 1e-10)))
check("the other prior is 2.9 times worse", near(ht.heat(ht.diff_ligo(2.6e-10), 3e-10)/ht.heat(L_, 3e-10), 2.88, .01))
check("Pathfinder's cap: gaps 59 and 1.44e4, and 590 against 1e-11", near(ht.gap(P_, 3e-10), 59.4) and near(ht.gap(P_, 1e-10), 1.44e4), (round(ht.gap(P_, 3e-10), 1), round(ht.gap(P_, 1e-10))))
check("smearing that ends the clash: 0.11 micrometres (LIGO), 0.7 nm (Pathfinder)", near(ht.smear(L_), 1.07e-7) and near(ht.smear(P_), 6.8e-10), (ht.smear(L_), ht.smear(P_)))
check("CUORE leaves 1.4e11; copper warms 1.5 K a second; sodium's 4.1 nm still leaves 1.2e7", near(ht.gap(L_, 3e-10, ht.CUORE), 1.44e11) and near(ht.heat(L_, 3e-10)/385, 1.52) and near(ht.gap(L_, si.R), 1.2e7, .03), ht.gap(L_, si.R))
pw = [ht.power(L_, 3e-10, si.C/25), ht.power(L_, 1e-10, si.C/25), ht.power(P_, 1e-10, .046)]
check("powers of distance that close the gap: 0.77, 0.89; Pathfinder 0.48", np.allclose(pw, (.77, .89, .48), atol=.01), np.round(pw, 3))
d_ = ht.drag(); check("drag that would hold copper at 0.01 K: 149 per s; gravity's, built up for a day, is over 10 powers of ten below the 300 K need (estimate)", near(d_[0], 149) and d_[1]/d_[2] > 1e10, d_)
p_ = ht.own_pull(); check("drain: for conserved matter the average history drops out, leaving Einstein's pull with no alpha or beta", p_[0] < 1e-9 and p_[1] < 1e-9, p_)
check("planted: matter held at rest isn't conserved, and does leave a term behind", p_[2] > 1e-3, p_[2])
w_ = ht.radiation(); check("drain: gravitational waves slow copper atoms by 3e-20 per s at most at 1e13 Hz, 21 powers of ten under the 149 needed", near(w_[1], 3.2e-20, .05) and 21 < np.log10(d_[0]/w_[1]) < 22, w_)
check("three quarters of the waves were made since redshift 1", .72 < ht.since(1) < .80, round(ht.since(1), 3))
check("copper stage of 17 kg: 10 kW at LIGO's cap, 100 nW at Pathfinder's, against 0.26 nW (1 pW per mole)", near(17*ht.heat(L_, 3e-10), 9.93e3) and near(17*ht.heat(P_, 3e-10), 1.01e-7) and near(17*1e-12/63.546e-3, 2.7e-10), (17*ht.heat(L_, 3e-10), 17*ht.heat(P_, 3e-10)))
gw_ = lambda D_: (si.hbar**2*si.K*D_*3/(16*np.pi**1.5)/ht.COLD)**.2; check("Gaussian width that ends LIGO's clash: 0.04 micrometres; heat alone asks for 1/alpha of 1.4e-54", near(gw_(L_), 4.2e-8) and near(bd.ceiling(7.5e-10)*ht.gap(L_, 3e-10), 1.4e-54, .03), gw_(L_))
# Theorem 3: letting the strength change isn't enough by itself (running/REFEREE.md part 5; known in substance)
t_ = ht.least_noise(); check("trade-off: histories stay positive just above S_phi S_f = chi^2/4 and fail below; the sum is at least chi", t_[0] > -1e-9 and t_[1] < -1e-4 and 1 <= t_[2] < 1.05, t_)
t_ = ht.thermal(); check("thermal states: extra noise at any frequency only adds heat; level noise gives half the double commutator", t_[0] >= 1 - 1e-9 and t_[1] < 1e-9, t_)
c_ = ht.floor_heat(6e-15); check("even ball of 6 fm: 0.049 W/kg, two ways", near(c_, .0489, .002) and near(ht.floor_ball(6e-15), c_, .002), (c_, ht.floor_ball(6e-15)))
r_ = ht.floor_real(); check("planted: 'copper's nuclei lie within 6 fm' is FALSE. A soft edge puts 3.4% outside, and gives 0.075 W/kg", .02 < r_[1] < .045 and near(r_[0], .075, .02), r_)
b_ = ht.rms_bound(); check("bound with no edge: 0.601 hbar G/s^3; random shapes stay above it and 1 - 3r^2/7s^2 reaches it", near(ht.RMS, .601, .001) and b_[0] >= .999 and near(b_[1], 1, .001), b_)
f_ = ht.floor_rms(4.4e-15); check("copper: at least 0.049 W/kg up to an rms radius of 4.4 fm, 5e8 over the limit; 0.071 at the measured 3.90, under the soft-edge 0.075", .049 < f_ < .0498 and near(f_/ht.COLD, 5e8, .01) and near(ht.floor_rms(3.9022e-15), .0713, .003) and ht.floor_rms(3.9022e-15) < r_[0], (f_, ht.floor_rms(3.9022e-15)))
check("pull must fade by 2.1 pm (Gaussian width); 2109.14980's own 4.6 pm comes back at its 1e-11", near(ht.floor_width(), 2.15e-12, .01) and near(ht.floor_width(1e-11), 4.6e-12, .01), ht.floor_width())
check("with mass only known to be within 3 angstroms, Theorem 3's heat is far under the limit", ht.floor_heat(3e-10) < 1e-5*ht.COLD, ht.floor_heat(3e-10))
b_ = ht.carbon(); check("carbon-12 to 4.44 MeV: at least 3e-16 per s up to a transition radius of 4.5 fm, 7.0e-36 allowed, 4e19 over", near(b_[0], 3.1e-16, .02) and near(b_[1], 7e-36, .005) and 4e19 < b_[0]/b_[1] < 4.6e19, (b_[0], b_[1], b_[0]/b_[1]))
check("carbon's bound with no edge: random one-sign shapes stay above it, r^2 out to an edge reaches it; simple shapes have radii 3.2 to 4.1 fm", b_[3] >= .999 and near(b_[4], 1, .003) and min(b_[5]) > 3.15 and max(b_[5]) < 4.1, b_[3:])
u_ = ht.up_down(); check("friction: (rate up)(rate down) >= floor^2; a separate bath never lowers the rate up", u_[0] >= 1 - 1e-6 and u_[1] >= 1 - 1e-9, u_)
check("friction in the field: 1e4 to 1e5 extra jumps down a second hide carbon", 1e4 < b_[2] < 1e5, b_[2])
g_ = ht.field_drag(); check("friction in the field hides copper from a lag of 9 ps: 4 to 5e-4 per s on a nucleus faster than about 100 km/s", 8e-12 < g_[0] < 9.5e-12 and 4e-4 < g_[1] < 5e-4 and 7e4 < g_[3] < 1e5, (g_[0], g_[1], g_[3]))
check("it must grow past 1e20 Hz; stopping there leaves too much, and stopping at the solid's vibrations hides nothing", g_[2](2*np.pi*1e20) > 2*ht.COLD and near(g_[2](1e14), r_[0], .1), (g_[2](2*np.pi*1e20), g_[2](1e14)))
w_ = ht.warm_copper(lag=g_[0]); check("planted: 'that drag cools copper at 300 K by 1e7 W/kg' is FALSE: 30 by the classical formula, about 2e-8 from the jumps. 1e7 needs 150 per s", 25 < w_[0]*g_[1] < 45 and 1e-8 < w_[1] < 4e-8 and near(w_[0]*150, 1.1e7, .05), (w_[0]*g_[1], w_[1], w_[0]*150))
o_ = [ht.one_atom(q) for q in (.2, 2, 5)]; check("one bound atom, exact: the classical drag formula holds for long kicks and fails for short ones", near(o_[0], .98, .01) and o_[1] < .4 and o_[2] < .04, np.round(o_, 3))
check("one-loop running over 17 powers of ten is still about 1e-66", near(si.running(bd.ceiling(7.5e-10), 17.1), 1.1e-66, .05))
check("electrons hold under 0.06% of any atom's mass (hydrogen is the worst)", si.me/(1.00784*si.u) < 6e-4)
n = bd.next_run(); check("1 MDa at 25 m/s: 19 times over LIGO in the weakest reading; loss exponents 6.6 and 8,000", abs(n[0]-19.4) < .3 and abs(n[2]-6.57) < .05 and abs(n[3]-7978) < 80, np.round(n, 1))
check("1 MDa at 25 m/s: gap 118 nm, flight 79 ms", abs(si.h/(1e6*si.u*25)*si.L/si.d-1.18e-7) < 1e-9 and abs(2*si.L/25-.0786) < 1e-3)
check("noise the fringes need: 1.6e-64; LIGO needs Omega 7e-11 to shut the weakest reading", abs(F["any mass inside the cluster, beam average"]*bd.ceiling(7.5e-10)/1.56e-64-1) < .01 and abs(7.5e-10*v["v2025_action"]/6.7e-11-1) < .02)
check("loss of exp(-6.6) leaves about 0.1%", 1e-3 < np.exp(-n[2]) < 2e-3)
check("speed spread of a cluster held to 1 fm is over 180 m/s", si.hbar/(2*1e-15*si.M) > 180, round(si.hbar/(2*1e-15*si.M)))
check("one-loop running over 14 powers of ten (25 Hz waves to 100 nm): one part in 10^66", 5e-67 < si.running(hi, 14) < 2e-66 and 13.9 < np.log10(si.C/25/1e-7) < 14.2, si.running(hi, 14))
for E0 in (.5, 1.5):
    r_, w_, s_ = WAVE[E0].result(); check(f"wave simulation, strength {E0}", abs(r_-w_) < 4*s_, (round(r_, 3), round(w_, 3), "+-", round(s_, 3)))
# planted failure: the wave-packet rule must not describe the simulated fringe
r_, w_, s_ = WAVE[1.5].result(); rule = np.exp(-1.5*(4/3*np.pi*si.R**3)/si.d**3)
check("planted: spread-cubed rule doesn't fit the simulation", abs(r_-rule) > 10*s_, (round(r_, 3), round(rule, 3)))
print("all passed" if not bad else f"{bad} FAILED"); sys.exit(bad > 0)
