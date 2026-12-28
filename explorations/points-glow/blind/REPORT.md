# Do point-like spacetimes make the vacuum glow without limit? A blind calculation

Written without reading the rest of this repository. Sources used: arXiv 2402.08555 (Albertini, Dowker, Nasiri, Zalel), arXiv 2607.04980 (Zalel) and textbook field theory. No specialist has checked this. Nothing here was refereed by a second agent.

## Summary

**Answer: to infinity, in every case, at lowest order in the coupling.** The probability of leaving the vacuum per unit volume never settles to a finite number, and never goes to zero as it does in smooth spacetime.

| case | how the order-g² rate grows with the region's duration T, at fixed density | why |
|---|---|---|
| D=4, massless, links | like T^3 for phi^3 and g phi psi², T^4 for phi^4 (asymptotic). Measured slopes are still higher and falling towards these: T^3.53(0.09) for phi^3 and T^4.73(0.12) for phi^4 | the local fluctuation W_xx grows like T |
| D=4, massive, links | the same power laws at first, then faster. The free retarded function itself blows up exponentially | the random points kick the field |
| D=2, massless, chains | (ln T)^3 or (ln T)^4 from the points, plus a T² term that smooth massless 2D spacetime has too | W_xx grows as (1/pi) ln T |
| D=2, massive, chains | (ln T)^3 or (ln T)^4, then exponential once T is well beyond 4 rho/m³ | W_xx grows as (1/2pi) ln T, then random kicks win |

What stands behind the table: the 4D massless growth of W_xx, and its divergence in every state, are PROVED. So is the exponential mean-square growth of the 2D massive retarded function. The rates themselves are NUMERICAL. The final powers 3 and 4 are inferred from W_xx plus the shot-noise formula. If we allow the offset seen in W_xx, the data give powers of (T - 3.0) of 3.02(0.08) for phi^3 and 4.09(0.11) for phi^4 (N = 1000 upwards).

- **Mechanism.** Each point is a sharp, separate kick, so the kicks add as shot noise: rate = g² rho <W_xx^k>/k! for a k-field vertex. Finite W_xx would have given a finite glow. But W_xx has no limit as the region grows.
- **Is it only a choice of state?** The *size* is state-dependent. That it diverges is not: the commutator alone forces the average W_xx to grow in 4D, in every state (PROVED below).
- **Is it physical particles?** Partly. In 2D, a detector built only from later, free points does click, at the shot-noise rate. In 4D most of the growing part (about 80% at N=3500, and rising) sits in modes that look like random noise, not waves, and our 4D detector was swamped by its own dark counts. So in 4D we can't call the divergence a flux of ordinary particles.
- **Read literally, P/V tends to 0,** because P can't exceed 1. The question only makes sense for the lowest-order rate, or for -ln(survival)/V. Growth of the lowest-order rate also means that perturbation theory at fixed g fails in a big enough region.

## Set-up

Density rho = 1 unless shown. Retarded function: 2D, K = ½C(1 + (m²/2rho) C)^-1 with C the causal matrix; 4D, K = aL(1 + (m²/rho) aL)^-1 with L the link matrix and a = sqrt(rho)/(2 pi sqrt 6). D = K - K^T, and the Sorkin-Johnston (SJ) state is W = (|iD| + iD)/2. S is the ordered product of exp(-iV_x), as in both papers. The papers write g/rho where we write g for the coupling per point.

**PROVED (identity).** 1 - |<0|S|0>|² = g² Var(sum_x V_x) + O(g³), and by Wick's theorem

- phi^3/3!: Var = (1/6) sum W_xy³ + (1/4) sum W_xx W_yy W_xy
- phi^4/4!: Var = (1/24) sum W_xy⁴ + (1/8) sum W_xx W_yy W_xy²
- phi psi²: Var = 2 sum W^phi (W^psi)² + sum W^psi_xx W^psi_yy W^phi_xy.

Every term is non-negative separately. The last term in each line is the tadpole, absent with normal ordering. For equal masses, normal-ordered phi psi² is 12 times normal-ordered phi^3/3!, so it has no separate numerics below. Tables give q_k = sum g_x g_y Re W_xy^k / sum g_x², so rate/V = g² rho q_k/k!. "diag" is the x=y part, sum g_x² W_xx^k / sum g_x².

**PROVED (a useful zero).** sum_y,x W_xy² = 0 exactly for a uniform :phi²: term, on any causal set, because v and its conjugate have opposite eigenvalues and are orthogonal. So discreteness alone doesn't guarantee emission. It takes three or more fields, or a non-uniform coupling.

`fock.py` checks the identity without perturbation theory, building S exactly for 4 to 6 points: P/(g² Var) = 1.0000 at small g. It falls below 1 as g grows.

## What is proved

**1. In 4D, massless, W_xx diverges linearly in every state. PROVED** (written here, checked only by its author). Take a causal diamond of duration T, N = rho V points on average. There are constants 0 < c < C with

c rho^(3/4) T <= E[sum_x W_xx]/N <= C rho^(3/4) T for the SJ state, and the lower bound holds for *any* state with the same commutator.

*Any state.* Its symmetrised two-point matrix R satisfies R ± iD/2 >= 0. Projecting on the positive and negative spaces of iD gives Tr R >= ½ Tr|D|, with equality for SJ. So SJ has the smallest total fluctuation there is.

*Second moment.* Set rho=1. Tr D^T D = 2a² x (number of links). The expected number of links is of order T² per point, since links hug the light cone: the integral of exp(-pi tau⁴/24) over a cone is of order T². Cauchy-Schwarz gives the upper bound.

*Fourth moment.* E Tr(D^T D)² <= a⁴ x E[number of closed four-step walks on links]. Four intervals are all empty with probability at most exp(-|union|) <= product of exp(-V_i/4). Let q = exp(-pi tau⁴/96) on causal pairs and Q(x,z) = the integral of q(x,y)q(y,z) over y. Use r = |y-x| (space), a' = tau²(x,y) and b' = tau²(y,z). The angular integral cancels against 1/(2 r zeta), where zeta is the spatial distance from x to z, leaving Q <= (pi T/zeta)(integral of exp(-pi s²/96) over s > 0)² = 24 pi T/zeta. Then the integral of Q² over z is at most (24 pi T)² x 4 pi T² , of order T⁴. Walks with repeated points give the mean squared number of links, also of order T⁴. So E Tr(D^T D)² <= C' T⁴ N.

*Hölder.* E Tr D² <= (E Tr|D|)^(2/3) (E Tr D⁴)^(1/3) in absolute eigenvalues, so E Tr|D| >= c T N. QED.

*Check.* Numerically <lam⁴>/<lam²>² stays bounded: 8.0, 9.0, 9.9, 10.7, 11.3 for N = 250 to 4000 (it is slowing).

**2. The rate then diverges, with one gap. PROVED for a random fraction p < 1 of interacting points.** If each point interacts with probability p (field and state still on all points), averaging gives E Var = p² F + p(1-p) sum_x W_xx^k/k!, where F >= 0 is the full sum. By Jensen, and result 1, the rate is at least p(1-p) g² rho c^k (rho^(1/4) T)^k rho^(k/2)/k!, for any Gaussian state. At p=1 exactly the x≠y terms could in principle cancel the diagonal, as they do for k=2. **NUMERICAL:** they don't. In 4D massless runs they're positive and a falling share of the total, and at m²=1 they're positive or negligible.

**3. The massive free field is unstable on a 2D sprinkling. PROVED (exact second moment).** Averaged over sprinklings, K is the continuum function. Its mean square isn't. Two chains from x to y share some points, and between shared points they are independent, so G2 = E[K²] solves

G2 = ¼ J0(m tau)² + (m⁴/rho) * integral of ¼ J0² x G2.

Its forward-cone Laplace transform is ½ / ( s sqrt(s²+4m²) - m⁴/(2 rho) ). The pole gives G2 ~ exp(s* tau) with s*²(s*²+4m²) = m⁸/(4 rho²), so s* ≈ m³/(4 rho) for m² << rho. The points act as random mass kicks. Hence E[(Tr R)²] >= ¼ E Tr D² grows exponentially in any state: no state fixes it.

| D=2, m²=1, s*=0.248 | tau=12 | 20 | 28 | 36 |
|---|---|---|---|---|
| mean K², 400 sprinklings | 0.294(13) | 1.65(12) | 9.4(8) | 53(5) |
| theory (pole only) | 0.306 | 1.68 | 10.2 | 65 |
| smooth spacetime | 0.008 | 0.003 | 0.003 | 0.002 |

The typical (log-average) growth is a little slower, about 0.2 against 0.248 (NUMERICAL), as expected for random products. See `growth2d.out` for m² = 0.5 and 0.25, which also agree.

**4. In 4D the mean square of the massive K is at least the link part** (PROVED: a direct link has K = a whatever the mass), so Tr D² per point still grows at least as T². **NUMERICAL:** it then grows exponentially in proper time, at 0.46, 0.87 and 1.37 per unit for m² = 1, 2 and 4 (last six bins of `growth4d.out`, tau up to 24; fits with a tau^-3/2 factor give 0.54, 0.95, 1.45). At m² = 0.25 growth is only just visible. A rough estimate that ignores overlapping intervals gives 0.21 m² rho^(-1/4), about half what we see, so there is no derived 4D rate.

**CONJECTURE:** for small mass the 4D rate stays near 0.5 m² rho^(-1/4). *(Note added by the main session: exponential growth of the mean square for this rule isn't new to us. It's covered by Theorem 2 of [G13](../../../papers/gravity/gravity-13), R100, which holds for sums over links in any dimension. The size at small mass is still open.)* If so, with Planck density a 1 GeV scalar field built this way would e-fold in tens of microseconds. That would be a serious problem for the link rule, not just for the interacting theory. It rests on extrapolating m²/sqrt(rho) from 1 down to 10^-38, so treat it as a question to answer.

## Numbers

Two independent methods on the same sprinklings. Method 1 (`dense.py`): full diagonalisation. Method 2 (`lancz.py`): W e_x by skew-Lanczos on the links or chains, never forming W, for sampled x. On one sprinkling they agree to 0.1% in 4D and W_xx agrees to 0.7% or better in 2D (`t2.out`). Errors are standard errors across sprinklings.

**D=4 massless, smooth Gaussian window**

| N | T | runs | method | W_xx | q3 | diag part of q3 | q4 | diag part of q4 |
|---|---|---|---|---|---|---|---|---|
| 250 | 6.6 | 40 | 1 | 0.0935 ± 0.0009 | 0.00103 ± 3e-05 | 0.000866 ± 2e-05 | 9.29e-05 ± 3e-06 | 8.59e-05 ± 3e-06 |
| 1000 | 9.3 | 30 | 1 | 0.156 ± 0.001 | 0.00442 ± 8e-05 | 0.0039 ± 7e-05 | 0.000651 ± 2e-05 | 0.000629 ± 1e-05 |
| 4000 | 13.2 | 10 | 1 | 0.254 ± 0.001 | 0.0182 ± 0.0002 | 0.0168 ± 0.0002 | 0.00445 ± 8e-05 | 0.00439 ± 8e-05 |
| 8000 | 15.7 | 3 | 1 | 0.318 ± 0.002 | 0.0346 ± 0.0006 | 0.0327 ± 0.0006 | 0.0107 ± 0.0003 | 0.0106 ± 0.0003 |
| 16000 | 18.7 | 4 | 2 | 0.396 ± 0.004 | 0.0662 ± 0.002 | 0.0636 ± 0.002 | 0.026 ± 0.001 | 0.0258 ± 0.001 |
| 50000 | 24.9 | 3 | 2 | 0.564 ± 0.01 | 0.187 ± 0.009 | 0.183 ± 0.009 | 0.105 ± 0.007 | 0.105 ± 0.007 |
| 100000 | 29.6 | 3 | 2 | 0.683 ± 0.01 | 0.328 ± 0.02 | 0.322 ± 0.02 | 0.223 ± 0.02 | 0.223 ± 0.02 |
| 200000 | 35.2 | 2 | 2 | 0.846 ± 0.02 | 0.614 ± 0.03 | 0.608 ± 0.03 | 0.517 ± 0.04 | 0.516 ± 0.04 |
| 400000 | 41.8 | 1 | 2 | 0.985 | 0.964 | 0.958 | 0.946 | 0.946 |

Slopes. q3: T^3.53(0.09) over the 4 largest sizes, T^2.60(0.32) over the last pair. q4: T^4.73(0.12) over the 4 largest sizes, T^3.49(0.43) over the last pair. Fit: W_xx = 0.0248(0.0003) T - 0.0736(0.0034).

**D=4 massless, whole diamond, sharp edges**

| N | T | runs | method | W_xx | q3 | diag part of q3 | q4 | diag part of q4 |
|---|---|---|---|---|---|---|---|---|
| 250 | 6.6 | 40 | 1 | 0.0782 ± 0.0008 | 0.00101 ± 2e-05 | 0.000879 ± 2e-05 | 0.00013 ± 3e-06 | 0.000112 ± 3e-06 |
| 1000 | 9.3 | 30 | 1 | 0.129 ± 0.0005 | 0.00386 ± 3e-05 | 0.0035 ± 3e-05 | 0.000716 ± 7e-06 | 0.00067 ± 7e-06 |
| 4000 | 13.2 | 10 | 1 | 0.208 ± 0.0009 | 0.0141 ± 0.0001 | 0.0133 ± 0.0001 | 0.00395 ± 4e-05 | 0.00384 ± 4e-05 |
| 8000 | 15.7 | 3 | 1 | 0.258 ± 0.001 | 0.0259 ± 0.0002 | 0.0248 ± 0.0002 | 0.0088 ± 6e-05 | 0.00864 ± 6e-05 |
| 16000 | 18.7 | 4 | 2 | 0.333 ± 0.02 | 0.0531 ± 0.007 | 0.0515 ± 0.007 | 0.023 ± 0.004 | 0.0228 ± 0.004 |
| 50000 | 24.9 | 3 | 2 | 0.442 ± 0.01 | 0.125 ± 0.02 | 0.123 ± 0.02 | 0.0705 ± 0.01 | 0.07 ± 0.01 |
| 100000 | 29.6 | 3 | 2 | 0.466 ± 0.03 | 0.173 ± 0.04 | 0.17 ± 0.04 | 0.13 ± 0.04 | 0.129 ± 0.04 |
| 200000 | 35.2 | 2 | 2 | 0.64 ± 0.04 | 0.356 ± 0.09 | 0.353 ± 0.09 | 0.302 ± 0.1 | 0.302 ± 0.1 |
| 400000 | 41.8 | 1 | 2 | 0.807 | 0.706 | 0.699 | 0.709 | 0.707 |

Slopes. q3: T^2.90(0.40) over the 4 largest sizes, T^3.94(1.50) over the last pair. q4: T^3.96(0.57) over the 4 largest sizes, T^4.91(2.27) over the last pair. Fit: W_xx = 0.0197(0.0002) T - 0.0536(0.0017).

**D=4, m²=1, smooth Gaussian window**

| N | T | runs | method | W_xx | q3 | diag part of q3 | q4 | diag part of q4 |
|---|---|---|---|---|---|---|---|---|
| 250 | 6.6 | 40 | 1 | 0.0929 ± 0.0009 | 0.00105 ± 3e-05 | 0.000855 ± 2e-05 | 9.03e-05 ± 3e-06 | 8.48e-05 ± 3e-06 |
| 1000 | 9.3 | 30 | 1 | 0.155 ± 0.0009 | 0.00459 ± 8e-05 | 0.00387 ± 7e-05 | 0.000637 ± 1e-05 | 0.000627 ± 1e-05 |
| 4000 | 13.2 | 10 | 1 | 0.256 ± 0.001 | 0.0196 ± 0.0003 | 0.0174 ± 0.0002 | 0.00463 ± 8e-05 | 0.00463 ± 8e-05 |
| 16000 | 18.7 | 4 | 2 | 0.41 ± 0.003 | 0.0784 ± 0.004 | 0.0731 ± 0.003 | 0.0318 ± 0.003 | 0.0319 ± 0.003 |
| 50000 | 24.9 | 3 | 2 | 0.611 ± 0.009 | 0.246 ± 0.01 | 0.237 ± 0.01 | 0.15 ± 0.01 | 0.15 ± 0.01 |
| 100000 | 29.6 | 2 | 2 | 0.794 ± 0.03 | 0.547 ± 0.07 | 0.534 ± 0.07 | 0.454 ± 0.08 | 0.453 ± 0.08 |

Slopes. q3: T^4.03(0.06) over the 4 largest sizes, T^4.61(0.80) over the last pair. q4: T^5.54(0.09) over the 4 largest sizes, T^6.38(1.12) over the last pair. Fit: W_xx = 0.0256(0.0007) T - 0.0811(0.0072).

**D=2 massless, smooth Gaussian window**

| N | T | runs | method | W_xx | q3 | diag part of q3 | q4 | diag part of q4 |
|---|---|---|---|---|---|---|---|---|
| 250 | 22.4 | 40 | 1 | 0.843 ± 0.002 | 0.556 ± 0.01 | 0.601 ± 0.005 | 0.384 ± 0.005 | 0.508 ± 0.006 |
| 1000 | 44.7 | 30 | 1 | 1.06 ± 0.002 | 1.57 ± 0.02 | 1.2 ± 0.005 | 0.993 ± 0.007 | 1.27 ± 0.008 |
| 4000 | 89.4 | 10 | 1 | 1.28 ± 0.001 | 4.72 ± 0.07 | 2.09 ± 0.006 | 2.23 ± 0.02 | 2.68 ± 0.01 |
| 16000 | 178.9 | 4 | 2 | 1.51 ± 0.0006 | 12 ± 1 | 3.45 ± 0.004 | 3.84 ± 0.2 | 5.2 ± 0.009 |

Slopes. q3: T^1.57(0.03) over the 4 largest sizes, T^1.34(0.15) over the last pair. q4: T^1.11(0.02) over the 4 largest sizes, T^0.79(0.06) over the last pair. Fit: W_xx = 0.3190(0.0025) ln T - 0.1510(0.0095).

**D=2, m²=0.04, smooth Gaussian window**

| N | T | runs | method | W_xx | q3 | diag part of q3 | q4 | diag part of q4 |
|---|---|---|---|---|---|---|---|---|
| 250 | 22.4 | 40 | 1 | 0.77 ± 0.002 | 0.342 ± 0.006 | 0.457 ± 0.003 | 0.297 ± 0.003 | 0.353 ± 0.003 |
| 1000 | 44.7 | 30 | 1 | 0.87 ± 0.001 | 0.529 ± 0.005 | 0.66 ± 0.003 | 0.531 ± 0.004 | 0.576 ± 0.004 |
| 4000 | 89.4 | 10 | 1 | 0.984 ± 0.001 | 0.9 ± 0.01 | 0.955 ± 0.003 | 0.91 ± 0.004 | 0.942 ± 0.004 |
| 16000 | 178.9 | 4 | 2 | 1.11 ± 0.004 | 1.41 ± 0.03 | 1.36 ± 0.02 | 1.49 ± 0.04 | 1.51 ± 0.02 |
| 64000 | 357.8 | 2 | 2 | 1.25 ± 0.02 | 2.1 ± 0.2 | 1.98 ± 0.08 | 2.46 ± 0.1 | 2.49 ± 0.1 |

Slopes. q3: T^0.66(0.02) over the 4 largest sizes, T^0.57(0.14) over the last pair. q4: T^0.71(0.02) over the 4 largest sizes, T^0.73(0.09) over the last pair. Fit: W_xx = 0.1615(0.0042) ln T + 0.2613(0.0162).

**D=2, m²=0.25, smooth Gaussian window**

| N | T | runs | method | W_xx | q3 | diag part of q3 | q4 | diag part of q4 |
|---|---|---|---|---|---|---|---|---|
| 250 | 22.4 | 40 | 1 | 0.654 ± 0.002 | 0.294 ± 0.005 | 0.284 ± 0.003 | 0.201 ± 0.003 | 0.189 ± 0.002 |
| 1000 | 44.7 | 30 | 1 | 0.793 ± 0.002 | 0.598 ± 0.006 | 0.51 ± 0.003 | 0.432 ± 0.004 | 0.413 ± 0.004 |
| 4000 | 89.4 | 10 | 1 | 0.987 ± 0.002 | 1.17 ± 0.009 | 0.991 ± 0.007 | 1.06 ± 0.01 | 1.01 ± 0.01 |
| 16000 | 178.9 | 4 | 2 | 1.34 ± 0.02 | 2.76 ± 0.1 | 2.49 ± 0.09 | 4.15 ± 0.3 | 3.46 ± 0.1 |
| 64000 | 357.8 | 2 | 2 | 1.93 ± 0.01 | 7.02 ± 0.2 | 7.25 ± 0.09 | 19.4 ± 1 | 14.1 ± 0.2 |

Slopes. q3: T^1.19(0.02) over the 4 largest sizes, T^1.35(0.07) over the last pair. q4: T^1.73(0.03) over the 4 largest sizes, T^2.22(0.13) over the last pair. Fit: W_xx = 0.2877(0.0497) ln T - 0.2759(0.1861).

**D=2, m²=1, whole diamond, sharp edges**

| N | T | runs | method | W_xx | q3 | diag part of q3 | q4 | diag part of q4 |
|---|---|---|---|---|---|---|---|---|
| 250 | 22.4 | 40 | 1 | 0.919 ± 0.01 | 1.61 ± 0.1 | 1.52 ± 0.1 | 6.85 ± 1 | 3.06 ± 0.4 |
| 1000 | 44.7 | 30 | 1 | 2.67 ± 0.08 | 362 ± 1e+02 | 538 ± 3e+02 | 1.66e+05 ± 1e+05 | 4.61e+04 ± 4e+04 |
| 4000 | 89.4 | 10 | 1 | 76.9 ± 7 | 2.78e+08 ± 9e+07 | 3.5e+08 ± 1e+08 | 1.18e+13 ± 6e+12 | 2.04e+12 ± 1e+12 |

Slopes. q3: T^14.88(0.30) over the 4 largest sizes, T^23.62(1.20) over the last pair. q4: T^22.24(0.51) over the 4 largest sizes, T^31.53(1.88) over the last pair.


The "4 largest" slopes are power-law fits to the four largest sizes with two or more runs. Rows with one run have no error bar, and a last-pair error that uses one is too small. Last-pair slopes follow the trend but are noisy at the largest sizes, where only a few points x are sampled per sprinkling.

**Windows and edges.** Smooth windows (Gaussian of width 0.1T; cos⁴) and sharp ones (whole diamond; inner half) all grow the same way; see `fits.out`. The shot-noise part is 86-98% of q3 for smooth 4D windows, and rises with size, so this isn't an edge effect. Boxes of two shapes behave alike (`box1.jsonl`, `box2.jsonl`).

**Against smooth spacetime** (same Gaussian window, `smooth.py`), D=4 massless: q3 = 1.4e-6 and falling as T^-2 at T = 24.9, q4 = 3.8e-10 and falling as T^-4. On points they are 0.19 and 0.105, and rising. For massive fields the smooth values are exponentially small.

**Massless 2D is a special case.** Fields there have no scale, so any smooth or sharp window gives a T² rate in the continuum too, from very soft quanta. We see it for phi^3 (slope T^1.86(0.02) with sharp edges, still rising to 2). For phi^4 its coefficient is too small to see. This isn't a discreteness effect. The growing diag column is.

**Tadpoles.** Without normal ordering, massless fields also get a constant source. That gives a large, growing rate even in smooth spacetime (T⁴ expected in 4D from W_xx² T²; T² ln² T in 2D). It makes the answer larger, never finite.

**When mass bites.** In 2D at m²=0.25 the slope turns up again at the largest sizes, and at m²=1 the rate rises by eight orders of magnitude, as result 3 predicts. A logarithmic fit is meaningless there. In 4D at m²=1 the slopes stay near 4 and 5.5 while the massless ones fall.

## State or particles? Tests we ran

1. **Other states with the same commutator** (`states.py`). We tried SJ with weights that fade at the edges ("soft") and with random weights. At the centre of a 4D diamond (N=2000) q3 is 0.0091 (SJ), 0.0026 (soft), 0.0106 (random). So the size depends on the state by a factor of 3 to 4. All grow with T at a similar rate (central W_xx from N=500 to 4000: x2.09, x2.10, x2.08), and the soft state pays for its low centre with a higher average, as result 1 demands.
2. **A fixed window in a growing region.** With the interaction confined to a Gaussian of fixed width 1, 4D q3 goes 0.0023, 0.0044, 0.0090, 0.0174 as N goes 500 to 4000. The local rate depends on how big the surrounding region is. That is the SJ state's non-locality, and it means that no local observer gets a definite rate from this rule.
3. **A detector made only of later, free points** (`det.py`). A wave packet A with [A,A†] = 1, after the interaction has ended. Clicks at order g² are ||[V,A]|0>||², which uses only the causal response, though the partner quanta still use the state. We scale mass, packet and window with the region, so shot noise goes as N (times logs) and smooth, momentum-conserving emission as N².

| D | N | runs | dark counts | phi^3 clicks | shot noise alone | phi^4 clicks | shot noise alone |
|---|---|---|---|---|---|---|---|
| 2 | 4000 | 6 | 0.215 ± 0.021 | 0.9212 ± 0.076 | 0.7997 | 0.2651 ± 0.024 | 0.2642 |
| 2 | 8000 | 6 | 0.130 ± 0.013 | 1.935 ± 0.24 | 1.84 | 0.651 ± 0.031 | 0.6697 |
| 2 | 16000 | 6 | 0.068 ± 0.001 | 4.077 ± 0.85 | 4.274 | 1.657 ± 0.093 | 1.719 |
| 2 | 32000 | 6 | 0.041 ± 0.004 | 9.975 ± 1.4 | 10.19 | 4.391 ± 0.23 | 4.518 |
| 2 | 64000 | 4 | 0.023 ± 0.002 | 21.39 ± 12 | 24.95 | 12.22 ± 0.71 | 12.09 |
| 4 | 30000 | 4 | 2.632 ± 0.594 | 0.002412 ± 0.00055 | 0.002262 | 0.0003989 ± 8.4e-05 | 0.0003956 |
| 4 | 100000 | 3 | 1.674 ± 0.125 | 0.008545 ± 0.00073 | 0.008285 | 0.002052 ± 0.00019 | 0.002046 |

Fitted powers of N in 2D: phi^3 clicks 1.13(0.07), phi^4 clicks 1.39(0.03); shot noise alone 1.25(0.02) and 1.39(0.02).

In 2D clicks match pure shot noise and rule out N². Dark counts are small and falling, so these are real clicks on a wave-like mode. In terms of the ordinary coupling g rho they fall as density rises, so smooth physics returns. In 4D the dark counts exceed one per mode, so that detector proves nothing about particles, though its extra clicks also match shot noise.

4. **Where W_xx lives** (`spec.py`). 4D massless, N = 500, 1000, 2000, 3500: modes above the random-matrix edge carry 23, 23, 21 and 20% of W_xx. The other modes overlap with smooth functions no more than random vectors do. A random-matrix estimate for the centre, W_xx ≈ 0.027 T, is close to the measured slope 0.0248 ± 0.0003.

A plane-wave counting argument agrees: quanta with frequency below a fixed cutoff contribute a finite rate, g² rho (cutoff²/8pi²)^k/k! in 4D. That finite glow is the part that deserves the name particles. It follows from Poisson statistics (PROVED for fixed plane-wave amplitudes; we assume the SJ low modes are close to plane waves).

## Trying to break it

- **Cancellation between points?** Possible in principle (it's exact for k=2). Not seen for k=3,4 up to the sizes above.
- **Numerics?** Doubling the Krylov size changes W_xx by 0.1% (4D massless), 1% (4D, m²=1) and 0.2 to 3%, worst at N=64000 (2D) (`conv.out`).
- **An alternative vacuum with no emission?** S is unitary, so it always has some eigenstate or near-eigenstate, and that state doesn't decay. "Leaving the vacuum" is therefore never state-free. But such a state isn't a vacuum of the free field.
- **FALSE: "the rate tends to a finite constant".** This was the natural first guess, shot noise with a fixed W_xx. The 2D massive data look flat enough to suggest it over a small range, but W_xx climbs as (1/2pi) ln T, since a bigger region resolves more boosted modes.
- **Beyond lowest order.** Not settled. For a single strong kick, survival falls only as a power of g W^(3/2), so -ln(survival)/V may grow like ln T instead of T^k. CONJECTURE.

## Limits

- The proof in result 1 has had no referee. It needs one.
- 4D sizes reach only T = 42 (N = 400000) in units of the point spacing. Direct power-law slopes are larger than 3 and 4. We only get 3 and 4 after allowing the fitted offset in T, or from result 1 plus the shot-noise formula.
- At p=1 the divergence of the rate is NUMERICAL, not proved.
- The massive exponential is seen in K, D and 2D W_xx. In 4D interacting rates at m²=1 we only see the start of it.
- We didn't search the literature for earlier versions of any of this.
- Only the link and chain rules were tested. Rules built from smeared wave operators could behave differently.

## What it leaves open

1. Is there a retarded function on a 4D sprinkling whose commutator doesn't force W_xx to grow with the region? The proof shows exactly what it must avoid: a number of links per point that grows without limit, each with a fixed weight.
2. What is the exact growth rate of the massive 4D link field at small m²/sqrt(rho)? If it stays near m² rho^(-1/4), the free theory is already in trouble.
3. After removing the noise modes, is there a state-independent, finite click rate for long waves, and what does it say about how discrete spacetime could be?

## Files

`glow.py`, `links.c` (tools; compile line at the top of `links.c`), `dense.py`, `lancz.py`, `states.py`, `det.py`, `growth.py`, `growth4.py`, `spec.py`, `smooth.py`, `fock.py`, `t2.py`, `conv.py`, `check_K.py`, `fits.py`, `showst.py`, `showdet.py`, `show.py`. Raw data in `*.jsonl`, printed output in `*.out`, run lists in `queue*.sh`. `dense.jsonl.gz` needs unpacking before you run `fits.py`.
