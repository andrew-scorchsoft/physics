# Where the branches of charged boson stars in arXiv:1209.2378 end

> **Added when this was saved, 27 December 2026.** This agent was not told our prediction. Afterwards we checked its ending sizes with separate code and a different method, `code/round_check.py`, with the output in `code/round_check.out`. That needs `full.py` and its helpers from `../throats/code/`. It agrees at every charge, and reaches endings directly between 0.7071 and 0.7115, the gap listed as open below. The last "edge" line of that output, near 0.7123, had not settled and should be ignored.

Paper: Sanle Hu, James T. Liu, Leopoldo A. Pando Zayas, "Charged Boson Stars in AdS and a Zero Temperature Phase Transition", arXiv:1209.2378 (title checked). Five pages. I read all of it, and took figure data from the vector figure files in the arXiv source.

Labels: PROVED, NUMERICAL, ARGUED, CONJECTURE, KNOWN. Nothing here is a written proof. No specialist has checked it, and I refereed none of it: this is one worker's result, by two numerical methods.

## Short answer

- NUMERICAL. The branch that carries the paper's largest masses does not end at a fold. It ends where the star reaches its own horizon. The outside becomes an extremal Reissner-Nordstrom-AdS (RN) black hole, exactly as far as I can measure, and the inside is infinitely redshifted.
- The scalar-dominated branch for q < q2 is the ordinary case: a maximum mass at a turning point, then a spiral to a singular centre.
- NUMERICAL + ARGUED. The size at the horizon end is limited from below by the scalar's stability in the throat of the extremal hole: r* >= r_BF(q), the upper edge of the window where that throat is unstable to the scalar. From a charge between 0.67 and 0.68 upwards the end sits on the edge itself, so the largest mass has a closed form.
- ARGUED. That edge goes to infinity at q = sqrt(203)/20 = 0.71239, so the largest mass does too. At 0.72 and 0.75 I find no end (followed to mass 845 and 7417).
- The paper's plotted largest masses on this branch are where its data stop, not true maxima. They are 1 to 5% low.

## 1. Units

Paper: S = (1/16 pi G)(R - Lambda) - F^2/4 - |D phi|^2 - m^2|phi|^2, D = d - iqA, phi = sigma e^{i omega t}/sqrt2, mL = 10. I set L = 1, s = sqrt(16 pi G) sigma, a = sqrt(16 pi G) A, g = q_phys L/sqrt(16 pi G) = 10 q, where **q is the paper's plotted unit, q_phys/[(16 pi G)^(1/2) m]** (axis of its Fig. 4). With e^{-2v} = N = 1 - 2 mu/r + r^2, e^{u+v} = S, h = b/S, E = r^2 b'/S:

    S'/S = (r/4)(s'^2 + g^2 h^2 s^2/N^2)
    E'   = r^2 g^2 h s^2/N
    N'   = (1-N)/r + 3r - (r/4)(N s'^2 + m^2 s^2 + g^2 h^2 s^2/N + E^2/r^4)
    (r^2 N S s')' = r^2 S (m^2 - g^2 h^2/N) s

Outside: N = 1 - 2 mu/r + E^2/(4r^2) + r^2. In the plotted units, M/(Gm)^-1 = 10 mu and particle number N/(Gm^2)^-1 = 2.5 E/q. The paper's radius is r m = 10 r.

**Conversion.** In the unit where a small extremal hole has mass = charge, the scalar's charge is 2g = **20 q**. So q_unit = Delta is q = Delta/20 = **0.580594**, with Delta = 3/2 + sqrt(102.25) = 11.6119.

Checks against what the paper says or plots:
- Its Newtonian limit G m^2 = q_crit^2/4 pi gives q = 1/2, i.e. 20q = mL. Correct.
- Fig. 5 as M -> 0: omega must tend to Delta/(10 q), which is 2.002 at q = 0.58 and 1.935 at 0.6. The curves start at 2.004 (M = 0.045) and 1.947 (M = 0.165). Mine at the same masses agree.
- First law dM = (omega/m) dN along my branches: good to 5e-6 (q = 0.60), 2e-5 (0.58), 5e-5 (0.75).

## 2. The paper's curves, reproduced

Solver 1: shooting from the centre in C (Dormand-Prince 8(5,3), 80-bit), classing each trajectory (turns up / crosses zero / horizon) and following the class boundary in the (sigma0, frequency) plane. This finds every zero-node branch in the scanned region. The scan went to sigma0 = 6.

Reading error from the vector files is about one plot unit in 1000-2000, so +-0.001 in M; the rest is the authors' own error and symbol rounding. Distance of every plotted point from my curve, as a fraction of that curve's range:

| curve | points | worst | median |
|---|---|---|---|
| Fig. 2 left, green (0.58) | 13 | 0.004 | 0.0006 |
| Fig. 2 left, **blue**, against my zero-node branch | 14 | 0.003 | 0.002 |
| Fig. 2 right, green / red | 13 / 13 | 0.002 / 0.009 | 0.0007 / 0.002 |
| Fig. 3 left / right, green (0.60) | 16 / 29 | 0.009 / 0.009 | 0.003 / 0.001 |
| Fig. 5 left green / red; right green | 13 / 15 / 31 | 0.006 / 0.005 / 0.005 | 0.003 / 0.003 / 0.001 |

I also find q1 between 0.557 and 0.558 (paper's first point 0.558) and q2 between 0.5844 and 0.5846.

## 3. Every branch and its end

M and N in the paper's units. r* is the horizon radius over L. "Paper" is its Fig. 4 unless stated.

**Horizon ends (gauge-dominated branch for q < q2, the single main branch for q > q2)**

| q | r* | M* | N* | smallest e^{-2v} reached | smallest e^{2u(0)} reached | paper's largest M |
|---|---|---|---|---|---|---|
| 0.56, end A (sigma0 1.38) | 0.2927 | 3.43 | 2.93 | 4e-10 | 4e-19 | 3.349 |
| 0.56, end B (sigma0 2.10) | 0.2917 | 3.41 | 2.92 | 4e-10 | 1e-20 | - |
| 0.57 | 0.35790 | 4.4958 | 3.6937 | 3e-10 | 3e-17 | - (0.565: 3.820, mine 3.945) |
| 0.58 | 0.41666 | 5.6133 | 4.4296 | 6e-8 | 5e-13 | 5.446 |
| 0.584 | 0.43883 | 6.0785 | 4.7192 | 8e-9 | 3e-14 | 5.933 at q = 0.585 (mine 6.1973) |
| 0.59 | 0.47137 | 6.8083 | 5.1569 | 1e-10 | 7e-17 | - |
| 0.60 | 0.52490 | 8.1414 | 5.9117 | 2e-10 | 1e-16 | 7.743 (Fig. 5); 6.797 (Fig. 3) |
| 0.62 | 0.63549 | 11.4877 | 7.6214 | 1e-10 | 5e-17 | - |
| 0.65 | 0.83614 | 20.053 | 11.320 | 2e-9 | 2e-16 | - |
| 0.68 | 1.2294 (edge) | 49.45 | 21.27 | 5e-9 | 2e-21 | - |
| 0.70 | 2.1038 (edge) | 207.3 | 56.8 | 2e-8 | 2e-29 | - |
| 0.71 | 4.9167 (edge) | 2426, ARGUED | 296.9 | 3e-4 (at M = 567) | 4e-24 | - |
| 0.72 | none found | > 845 | > 143.9 | 0.016, at r = 3.45 | 1e-16 | - |
| 0.75 | none found | > 7417 | > 594 | 0.23 at its lowest, then rising | 3e-13 | - |

At 0.68 and 0.70 the largest stars I computed have M = 48.10 and 189.6. The approach is logarithmically slow, so the M* there are extrapolations (section 6). At 0.71 I reached only 567, and 2426 is what the edge formula gives. At 0.66 and 0.67 (extra runs) M* = 25.08 and about 33.1. In the last two rows the scaled value e^{-2v}/r^2 at the largest star is 1.4e-3 (0.72), so those stars are near a large-size limit, with M growing as N^1.47 and N^1.49 against the expected 3/2.

**Spiral ends** (centre density to infinity, e^{2u(0)} -> 0, e^{-2v} stays finite, M and N oscillate with shrinking steps to a limit)

| q | branch | first turning point M, N (sigma0) | limit M, N | smallest e^{-2v} |
|---|---|---|---|---|
| 0.56 | scalar | max 1.388, 1.199 (1.05) | 0.777, 0.641 | 0.40 |
| 0.57 | scalar | max 1.544, 1.323 (1.06) | 0.838, 0.692 | 0.36 |
| 0.58 | scalar | max 1.808, 1.533 (1.14); paper 1.769 | 0.920, 0.760 | 0.31 |
| 0.584 | scalar | max 2.054, 1.729 (1.25); paper 1.951 at 0.583, mine there 1.960 | 0.96, 0.79 | 0.24 |
| 0.57 | gauge, upper arm | min 2.570, 2.194 (1.85); paper 2.710 at 0.565, mine there 2.727 | about 3.2, 2.7 | 0.009 |
| 0.58 | gauge, upper arm | min 2.294, 1.937 (1.84); paper 2.290 | about 2.8, 2.3 | 0.065 |
| 0.584 | gauge, upper arm | min 2.151, 1.809 (1.70); paper 2.180 at 0.583 | about 2.65, 2.2 | 0.096 |
| 0.60 | detached piece (paper's red, Fig. 3) | fold in sigma0 near 2.1; largest M about 2.0 | about 1.3 on the arm I followed | 0.27 |

The paper's 1.769 at 0.58 is a coarse-sampling maximum: its points straddle the true one.

At 0.56 the gauge branch is an arc with a horizon at **both** ends and its minimum mass (2.977, paper 2.957) between. It appears at q1 already near the horizon state. By 0.57 the second end has become a spiral. The detached piece for q > q2 still exists at 0.59 and 0.605 and I did not find it at 0.61 or above. I followed only one of its two arms at 0.60, and did not follow it at 0.59. No other zero-node branch turned up for sigma0 up to 6.

## 4. The horizon end

**From outside.** NUMERICAL. Everything outside r* tends to extremal RN-AdS of radius r*, with no scalar:

    M* = 10 (r* + 2 r*^3),  N* = 5 r* sqrt(1 + 3 r*^2)/q,  omega*/m = 2 q sqrt(1 + 3 r*^2).

The three hold together. At q = 0.60 the last star has M, N, omega L = 8.14140, 5.91169, 16.21803, and the formulae at r* = 0.52490 give 8.1414, 5.9117, 16.218. The radius is 5.25/m, mass over charge (geometric) 0.8141/0.7094 = 1.148, and light from the centre is redshifted by a factor of about 1e8 at the last star, without limit as the end is approached. There is no actual horizon in any star, and the centre stays regular.

**Inside.** With x = r* - r, there is an exact leading scaling solution (derived by power counting from the equations above, then seen in the numerics):

    e^{-2v} = n x^2,  s = c x^(1/2),  e^{u+v} ~ x^-k,  h = h1 x,

with n(3/2 - k)/2 = m^2 - g^2 h1^2/n, h1 = E*/((k-1) r*^2), k = (r* c^2/4)(1/4 + g^2 h1^2/n^2), and one more relation from the N equation. At q = 0.60 it predicts k = 1.462, and the measured growth is 1.468. It has three modes that grow towards the horizon, as x^-k, x^-1 and x^-(2-k), and two that decay. A regular star has two free numbers and r* is a third, so the end is an isolated point.

**What sets the size.** The scaling solution exists (k < 2) only outside the window of radii where the extremal hole's throat is unstable to the scalar, and k = 2 exactly at the window's edges. Every end I found lies on the large side, r* >= r_BF, where r_BF is the larger root of

    m^2 L2^2 - (scalar's electric term) = -1/4 :  (609 - 3G) r^4 + (103 - G) r^2 + 1/4 = 0,  G = (20 q)^2.

This is the usual Breitenlohner-Freedman edge for a charged scalar in the hole's near-horizon region. That k = 2 solves the system there is a short substitution; that nothing exists inside the window I checked on grids of r* at eight charges from 0.55 to 0.71 (NUMERICAL). Solutions do exist below the small edge (r* < 0.12 or so), and I found no star that ends there.

- q up to about 0.67: r* is above the edge (0.292 against 0.289 at 0.56; 0.525 against 0.475 at 0.60; 0.836 against 0.802 at 0.65; 0.9251 against 0.9067 at 0.66). The value needs the full interior solution. I have no formula for it.
- q = 0.68 and 0.70: r* is the edge itself. There the star's radius creeps up as r_BF - r = const/(ln e^{-2v}_min)^2, the behaviour expected when two fixed points merge. The slope of (r_BF - r)^(-1/2) against -ln e^{-2v}_min is predicted with no fitting: 0.4435 (0.68) and 0.2269 (0.70). Free three-parameter fits at the deep end give 0.445 and 0.228, and limits r* = 1.2299 and 2.1061 against edges 1.2294 and 2.1038, closing as deeper data are used. A pure power law fits 4 times worse.

**Does the largest mass go to infinity?** Yes, ARGUED with NUMERICAL support. The edge goes to infinity where 609 = 3G, i.e. (20q)^2 = 3 + 2 (mL)^2 = 203, **q = 0.712390**. M* then grows as (0.71239 - q)^(-3/2). This is KNOWN as a charge condition: Denef and Hartnoll, arXiv:0901.1160, eq. (15), q^2 gamma^2 >= 3 + 2 Delta(Delta-3), for the zero-temperature instability of the planar extremal hole (their gamma q is 20q here).

Other marked charges fit less well: q = 1/2 (flat-space balance) and 0.5806 (20q = Delta) mark nothing at the end. The second is close to q2 = 0.5845 but not equal to it. At q = 1/sqrt2 = 0.70711 (zero effective mass in the planar throat, and the lowest charge with a planar Lifshitz interior) the largest mass is not infinite if the edge rule holds. I have not reached an end between 0.7071 and 0.7124, so an earlier divergence in that narrow gap is not excluded by direct computation.

## 5. What is extreme, and stability

- At the horizon end both M and N are largest, and neither is stationary: dM = omega dN with omega finite and non-zero. They are limits, never reached. (End B at 0.56 is the same on its own arm.)
- For q = 0.59 and above there is no turning point of M or N anywhere on the main branch, from zero mass to the end. So the turning-point test shows no change of stability before the end. It cannot see everything, and I computed no perturbation modes.
- For q1 < q < q2 the gauge branch has a cusp in (N, M) at its minimum mass. One mode changes sign there. The arm to the horizon has the lower mass at given N. It has no later turning point.
- The scalar branch loses a mode at its maximum mass, as usual.
- At equal charge each star I compared (q = 0.58, 0.60, 0.70) is lighter than the extremal RN hole, and the ratio rises to 1 at the end (0.9984 to 1 at 0.58). Above N* the extremal hole is stable to this scalar in its near-horizon region. Hairy black holes, which I did not compute, may matter for which state is preferred.

## 6. Second method

Solver 2: separate Python code using different variables. It never builds a near-critical star. It solves for the limiting solution directly: Newton iteration on (sigma0, frequency, r*) so that the solution regular at the centre enters the throat with none of the three growing modes, at x = r* e^-T.

| q | method 1, M* | method 2, M* (T) |
|---|---|---|
| 0.57 | 4.4958 | 4.4959 (9) |
| 0.575 | 5.0488 | 5.0490 (9) |
| 0.58 | 5.6137 | 5.6133 (10) |
| 0.584 | 6.0787 | 6.0786 (10) |
| 0.585 | 6.1973 | 6.1973 (10) |
| 0.59 | 6.8083 | 6.8084 (10) |
| 0.60 | 8.1414 | 8.1415 (10) |
| 0.62 | 11.4877 | 11.4879 (10) |
| 0.65 | 20.0529 | 20.0533 (10) |
| 0.66 | 25.084 | 25.089 (9) |

Both use the same field equations, derived once, so this does not test the equations. The figure match and the first law do. Ordinary stars at 0.58, 0.60, 0.68, 0.70, 0.72 and 0.75 agree between the codes to about 1e-7 or better.

Method 2 did not converge at 0.56, 0.565 or 0.67. At 0.56, r* = 0.2927 and 0.2917 rest on method 1 with extrapolation (+-0.0003). At 0.68 to 0.71 the check is the parameter-free slope, not method 2.

## What an expert would have expected

- The spirals and the turning point of the scalar branch: standard (KNOWN).
- A charged star ending as an extremal RN hole with a frozen interior: expected by anyone who knows self-gravitating monopoles near the black-hole threshold (Lue and Weinberg, hep-th/9905223 abstract: "extremal Reissner-Nordstrom outside the horizon but has a nonsingular interior").
- A charge above which stars grow without limit, and two branches that merge as the charge rises: found for lighter scalars by Gentle, Rangamani and Withers, "A soliton menagerie in AdS", arXiv:1112.3979 (sections 4.1-4.2), months before this paper. Dias and others, arXiv:1112.4447 (abstract), find solitons in AdS5 that stop at finite mass for small charge and not for large.
- The critical charge from the planar throat: a specialist would guess it from Denef-Hartnoll.
- Less obvious, perhaps: that the end point is pinned to r >= r_BF, sits exactly on the edge for the top few per cent of charge, and gets there logarithmically. I have **not** done a proper search for this, so I make no claim that it is absent from the literature.

## Points about the paper

1. **Fig. 2, left panel: red and blue are swapped.** (Section "Properties of the solutions": green and red are zero-node, blue is one-node.) The right panel follows the text. In the left panel the blue points lie on my zero-node branch (worst 0.3%) and the red points on my one-node branch: at sigma0 = 1.071, 1.308, 1.488, 1.643 I get one-node masses 3.703, 2.951, 2.610, 2.414 against red 3.691, 2.943, 2.603, 2.409. The figure's own right panel shows the same: its red curve tops out at 5.189, as the left panel's blue does. Very sure. It changes no conclusion.
2. **"Maximum mass" of the gauge-dominated branch** (section "A Zero Temperature Phase Transition", Fig. 4). The grey points are where the data stop. The paper's own Fig. 3 and Fig. 5 stop at 6.80 and 7.74 for the same q = 0.6. The limits are 5.61 and 6.20 where Fig. 4 has 5.446 and 5.933. Very sure of the numbers. In fairness, the approach is slow, the paper doesn't claim an explanation, and the shape of the diagram stands.
3. The paper says it suspects a largest charge above which no regular solution exists, and leaves it for later. I find stars at every charge up to 0.75, the highest I tried. At 0.71239 it is the largest mass that disappears, not the stars. I say nothing about higher charges.
4. Small slips: eq. (8) has Delta = 3/2 - sqrt(...), which is negative; the sign must be plus for sigma2 = 0 to be the normalisable choice. The sigma(0) axis label should read sigma(0)/(16 pi G)^(-1/2), as the other axes do; the numbers are right. The action has R - Lambda, not the usual R - 2 Lambda, which matters only if L is worked out from Lambda.

I found no error in its mass, number, charge or frequency units.

## Left open

- Stability itself: normal modes along the horizon-bound arm.
- The interior number r*(q) for q below about 0.67, and the exact charge where the end lands on the edge.
- Direct computation of an end between 0.7071 and 0.7124.
- Whether hairy black holes connect to the end point.
