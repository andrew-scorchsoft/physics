# Critical scalar charge for 1/r boundary potentials: blind recalculation

Every number here comes from code written for this check. Labels: NUMERICAL means computed and converged as shown, ARGUED means reasoning without a proof. Nothing here is proved.

## 1. Conventions, taken from the papers

Action (arXiv:1709.07880, section 4): S = 1/(16 pi G) int sqrt(-g) [ R + 6/L^2 - F^2 - 4 |D Phi|^2 - 4 m^2 |Phi|^2 ], with D = nabla - i q A. Section 3 of that paper: "q >= q_W = Delta/L". Here L = 1, so q_W = Delta and m^2 = Delta(Delta-3).

The closed-form solution with no scalar is in arXiv:1412.1830, section 2.1: a = sqrt((lambda-1)(lambda+3))/lambda^2, with a_max "approx 0.678" at lambda = (sqrt(33)-3)/2. My symbolic code confirms that it satisfies every Einstein component.

Scope of the published work: 1709.07880 only treats profiles that fall faster than 1/r (its worked cases have n = 8). Its claim that q_c tends to q_W is therefore not a published number for the 1/r case, and I don't contradict it.

**Disagreements with published numbers.** The exact maximum is 0.677491, which to three figures is 0.677, not 0.678. Section 5 of 1412.1830 also quotes "0.6675" for the same quantity, which looks like a misprint. No other published number was contradicted.

## 2. Reduced equations and methods

Static, scale-invariant, axisymmetric ansatz (s = ln eta, 1/eta = polar radius in the bulk):

ds^2 = -e^{2s} e^{alpha} dt^2/z^2 + e^{beta} ds^2/z^2 + dz^2/(z^2(1-z^2)) + (1-z^2) e^{eps} dphi^2/z^2,
A = e^s p(z) dt, Phi = z^Delta psi(z).

z = 1 is the axis and z = 0 the boundary. With the scalar on, a charge density appears, so p is not constant and alpha is not beta. The larger SO(2,1) symmetry is then broken. All five functions are needed.

* `derive.py` gets the equations from the metric. Only the tt, ss, zz, sz and phi-phi Einstein components, one Maxwell component and the scalar equation are non-zero.
* **Solver 1** (`sol.py`, `cont.py`, `deep.py`, `qca.py`): Chebyshev collocation and Newton on tt, ss, phi-phi, Maxwell and scalar, with pseudo-arclength, or with ln(A/B) on the axis as the stepping parameter. The zz and sz equations are never solved. They are the check.
  sz reads: beta' - alpha' + 4 z^2 e^{-alpha} p p' = 0.
* **Solver 2** (`pde.py`): a separate two-dimensional Einstein-DeTurck solver. It builds the curvature numerically from the metric and shares no equations with solver 1. It handles scale-invariant and smooth profiles.
* No shooting was used.

## 3. Validation and convergence (NUMERICAL)

a_max from solver 1: 0.677490747 for N = 16, 24, 32 and 40, at lambda = 1.372281. Worst error in a against the closed form for lambda up to 4.3: 8.6e-5, 2.9e-6, 5.6e-8, 8.6e-10 (N = 16, 24, 32, 40).

Solutions with the scalar on (unsolved zz residual in brackets):

| Delta, q/q_W, a | N=20 | N=40 | N=80 |
|---|---|---|---|
| 2, 1, 1: Phi on axis | 0.651062822 (4e-5) | 0.651055675 (1.5e-8) | 0.651055673 (3e-12) |
| 2, 1, 10 | 1.603484844 (2e-4) | 1.603479355 (1e-7) | 1.603479353 (1e-11) |
| 2, 0.8, 2 | 1.440895 (3e-2) | 1.440062 (4e-4) | 1.4400532 (6e-9) |
| 4, 1, 3 | 0.3272886 (2e-2) | 0.3273497 (1e-10) | 0.3273497 (2e-11) |
| 6, 1, 1.1 | 0.317645440 (7e-5) | 0.317647364 (4e-8) | 0.317647365 (1e-11) |

Solver 2 at Delta=2, q=q_W, a=1 gives Phi on axis 0.65107855 (nz=24) and 0.65105636 (nz=32), and the condensate 0.445994, against 0.445994 from solver 1.

A further check on a published case: for the n = 8 profile with Delta=2 and q=q_W, solver 2 gives a = 6.475, 6.673 and 6.935 for largest Phi 0.230, 0.322 and 0.416. Extrapolating in Phi^2 puts the onset at a = 6.27, the lowest amplitude plotted in the condensate figure of 1709.07880.

The Kretschmann scalar K was tracked throughout. Its axis value uses a polynomial fit, and is good to about 1% for N of 60 or more, but not for smaller N.

## 4. (ii) When the solution with no scalar becomes unstable (NUMERICAL)

Perturbations eta^s f(z) obey s(s+1) = M0^2(lambda) - q^2 a^2, so there are two natural thresholds:

* **static**: q a = M0. A scale-invariant static mode appears, and the branch with the scalar starts here.
* **AdS2 bound**: q a = sqrt(M0^2 + 1/4). Beyond this the exponent s is complex and the instability is unavoidable.

As a goes to 0, M0^2 tends to Delta(Delta-1), checked to 1e-12.

q/q_W, static then AdS2 bound:

| a | Delta=2 | Delta=4 | Delta=6 | Delta=8 |
|---|---|---|---|---|
| 0.2725 | 2.549, 2.709 | 3.121, 3.155 | 3.288, 3.303 | 3.369, 3.376 |
| 0.4368 | 1.537, 1.640 | 1.882, 1.904 | 1.981, 1.990 | 2.028, 2.034 |
| 0.5828 | 1.078, 1.160 | 1.322, 1.339 | 1.389, 1.397 | 1.421, 1.425 |
| 0.6452 | 0.914, 0.992 | 1.124, 1.140 | 1.180, 1.187 | 1.206, 1.209 |
| 0.6710 | 0.826, 0.906 | 1.020, 1.037 | 1.070, 1.077 | 1.093, 1.097 |
| **a_max** | **0.7711, 0.8548** | **0.9573, 0.9749** | **1.0035, 1.0110** | **1.0240, 1.0282** |

At a_max both are below q_W for Delta = 2 and 4, and above it for Delta = 6 and 8. The static threshold crosses q_W at Delta = 5.765, and the AdS2 bound at 5.190. At large Delta the ratio tends to 1/(a lambda) = 1.0756.

I also solved the linear problem on the full smooth background a/sqrt(1+r^2) (Delta=2, a = 0.4 and 0.67). No mode bound to the core appeared below the far-region static value, so the far region sets the threshold. Exactly when a real time-dependent instability starts between the two thresholds was not worked out. For Delta = 2, 4, 6 and 8 the comparison with q_W is the same either way.

## 5. (iii) Solutions with the scalar on

Every branch starts at the static threshold and moves to larger a. For low q it starts on the upper bare branch (lambda > 1.372), so it is not joined to the bare branch that grows from the vacuum.

**Delta = 2 (NUMERICAL).** Solutions reach large a below, at and above q_W. Amplitude reached: a = 284 at q_W, 33 at 0.9 q_W, 16.9 at 0.8 q_W, 578 at 0.7 q_W, 2.39 at 0.6 q_W, 1.24 at 0.5 q_W, 0.72 at 0.4 q_W. In each case the run stopped at a preset or numerical limit with a still rising. At fixed a, q could be lowered to 0.38 q_W (a=0.7), 0.44 (a=1), 0.51 (a=1.5) and 0.55 (a=2) without reaching an end. K grows slowly with a (about 200 at a=1, 490 at a=10, 1700 at a=284, all at q_W) and is large at low q, but finite.

**Delta = 4, 6, 8 (NUMERICAL).** Below a certain charge the branch ends at a finite amplitude a_end. Approaching it, A/B on the axis goes to zero while K stays finite. The profile shows why: a long throat opens with p^2 z^2/A = 1/2 and no scalar at its top, which is the near-horizon region of a planar extremal charged black hole. So the end is an infinitely long throat, not a curvature blow-up.

| Delta | a_end (q/q_W) |
|---|---|
| 4 | 0.6215 (0.725), 0.775 (0.75), 0.934 (0.775), 1.128 (0.80) |
| 6 | 0.8994 (0.90), 1.0362 (0.95), **1.2144 (1.00)**, 1.303 (1.017), 1.44 (1.033) |
| 8 | 0.8250 (0.90), 0.9181 (0.95), **1.0139 (1.00)**, 1.1267 (1.05), 1.286 (1.10), 1.42 (1.125) |

The two bold values change by less than 2e-5 between N = 70 and N = 110. The unsolved residuals at the last point are 5e-7 and 3e-6.

Above the threshold a keeps growing: at q_W it reached a = 23 for Delta = 4. At 1.05 q_W it reached only 1.66 for Delta = 6, still rising, so the statement for Delta = 6 rests on section 6.

**Disconnected solutions.** Tracing at fixed a from high q downwards gave q falling steadily to an end, with no folds (Delta 4, 6 and 8, a up to 3 or 2). Newton searches at q = q_W from 60 scrambled starts each found nothing for Delta=6 at a = 1.5 and 2.5, or Delta=8 at a = 1.3 and 2.0. The same search at Delta=6, a=1.1 found the known solution 45 times out of 60. That is evidence, not proof, that none exist.

## 6. Critical charge

At large a the potential varies slowly over a local wavelength, so each patch of boundary behaves like a uniform system at zero temperature. A uniform extremal black hole grows a scalar when q^2 > 2 m^2 + 3, that is

q_c = sqrt(2 Delta(Delta-3) + 3)   (for all amplitudes, far region; ARGUED, supported by numerics).

| Delta | q_c/q_W from formula | extrapolated from runs at fixed a |
|---|---|---|
| 2 | none (right side negative) | no end found down to about 0.4 to 0.55 |
| 4 | 0.829 | 0.814 (a=2), 0.818 (a=3) |
| 6 | 1.041 | 1.037 (a=2), 1.039 (a=3) |
| 8 | 1.139 | 1.129 (a=1.5), 1.140 (a=2) |

The extrapolations assume q = q_inf + c/(ln(A/B) + d)^2, so trust them to a percent or two. The formula crosses q_W at Delta = 3 + sqrt(6) = 5.449. So q_W is more than enough for Delta = 2 and 4, and not enough for Delta = 6 and 8. There is no sign that q_W is special for 1/r potentials.

This counts solutions as acceptable when their curvature scalars are finite. Section 7 is stricter.

## 7. Is the horizon really regular?

Hickling (arXiv:1504.03723) reports that scale-invariant static solutions without the enhanced symmetry have a null singularity in place of the extremal horizon. I find the same.

A radial null ray on the axis has affine distance lambda to the horizon proportional to eta. Then

R_kk = c/lambda^2,   c = 4 q^2 Phi^2 (p^2/A) B on the axis,

independent of the ray's energy. The transverse tidal components R_kiki are (c/2)/lambda^2 each. For a timelike faller, replace lambda by proper time. I computed c from the geometry alone and compared it with the formula: 0.75346 against 0.75346 (a=0.75) and 1.76669 against 1.76718 (a=1), both at q=q_W, Delta=2. Other values of c: 0.198 (Delta 2, q_W, a=10), 2.53 (Delta 2, 0.8 q_W, a=2), 1.53 (Delta 4, q_W, a=3), 7.86 (Delta 6, q_W, a=1.1). Integrated twice along the ray this diverges, and separations scale as lambda^s with s(s-1) = -c/2.

| solution | curvature scalars | falling observer |
|---|---|---|
| exact a/r, no scalar | finite | finite: smooth |
| exact a/r, scalar on | finite | diverges as lambda^-2 for any q with Phi and p non-zero |
| a/sqrt(1+r^2), scalar on (a=0.8) | finite | diverges as lambda^-2; lambda^2 R_kk tends to 0.98 near the axis |
| a/sqrt(1+r^2), no scalar | finite | off the axis, diverges more mildly, as lambda^-(2-s) with 0 < s < 1 |
| faster fall-off (n=8), scalar on | finite | R_kk tends to a finite value |

The fourth row surprised me. The far-region perturbations of the bare solution have s = 0.954 (a=0.2), 0.807 (a=0.4), 0.679 (a=0.5) and 0.298 (a=0.65), reaching 0 at a_max. At a=0.4 the local power of the tidal component between R = 2600 and 11000 is 1.19, against 2 - s = 1.193. It has had one numerical test and nobody else has checked it.

**Faster-falling published cases.** The far region is empty AdS, where on linear grounds Phi falls as eta^(Delta-1) and A_t as eta^2. That gives gradient terms of order lambda^(2 Delta - 4) in R_kk, which is finite for Delta >= 2, and a charge term that vanishes. My n=8, Delta=2, q=q_W solution at a = 6.94 agrees (20x28 grid, xi^2 = 4e-6): K returns to 24 at the horizon, Phi R tends to a constant near 1.08, and R_kk levels off (9.0, 6.0, 4.4 at R = 7.5, 18, 73). For Delta < 2 the same counting suggests a divergence. The lambda^-2 behaviour should not appear in the n=8 cases.

**Small temperature (ARGUED, not computed).** A horizon at temperature T cuts the scaling region off at eta of order T, so everything is finite. An observer of fixed energy still meets tidal forces of order c/lambda^2 with lambda of order T, so they grow as T^-2 as T goes to 0, while the curvature scalars stay bounded.

So in the strict sense **no** charge gives a smooth zero-temperature solution with the scalar on for 1/r potentials. "Smooth static solutions at every amplitude" only holds in the sense of bounded curvature scalars.

## 8. Is the scale-invariant solution a fair guide to a smooth profile?

**Argument.** With s = ln eta, a smooth profile is a flow in s with effective amplitude r mu(r), from 0 at the core to a far away. The scale-invariant solution describes the far region if every source-free perturbation that decays towards the horizon has Re s > 0, and enough of them do. The exponents come in pairs s and -1-s, so that means one of each pair. For Delta=2, q=q_W:

* a = 0.8: s = 0.470 +- 0.573 i, 1.471
* a = 1.0: s = 0.592 +- 0.705 i, 1.208
* a = 1.2: s = 0.70 +- 0.80 i, 1.16

None lies between -1 and 0, so no tuning is needed.

**Tests with the two-dimensional solver.**

* No scalar: smooth-profile solutions found to a = 0.67, with a far region that matches.
* Scalar on, Delta=2, q=q_W: smooth-profile solutions found from a = 0.8 to 1.015, beyond a_max. The approach is slow and oscillates. A fit at a=0.8 gives s = 0.47 +- 0.50 i.
* The match only holds at very large r. At a=0.8 the largest K is about 160, near R = 500 to 650, against 81 for the scale-invariant solution. So it is a fair guide to existence and to the horizon, but underestimates the largest curvature by a factor of about two.
* Resolution: the gauge error xi^2 at a=0.8 is 3e-5 (18x28) and 7e-6 (20x36). By a=1.015 it is 0.5, so I don't trust that point beyond existence.
* Scalar on, Delta=6, q=q_W, a=0.72: a solution exists, but poorly resolved (xi^2 = 0.01).

**What follows.** If no scale-invariant far region exists, as for Delta=6, q=q_W, a > 1.214, a smooth profile has no solution with such a far region either. That is ARGUED. I did not test it with the smooth profile, and I did not test the core at large a, where it could add its own limits.

## 9. How sure I am

Sure (numerical, converged, two methods where noted): a_max; the thresholds in section 4; the branches in section 5; a_end at q_W for Delta 6 and 8; the lambda^-2 divergence (two methods).

Less sure: the exact large-a critical charge (argument plus percent-level extrapolation); that no disconnected solutions exist; the lambda^-(2-s) divergence for bare smooth profiles.

Not done: smooth profiles at large a or below q_W; finite temperature; time evolution; hovering black holes; a lower limit on q for Delta = 2.
