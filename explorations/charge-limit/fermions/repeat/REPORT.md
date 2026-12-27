# Fermion fluid and the a/r electric defect in AdS4: independent answer

Labels: PROVED (derivation given), NUMERICAL, ARGUED, CONJECTURE, KNOWN. No specialist has checked this.
Units L = 1. Action (1/16 pi G)(R + 6 - F^2) + fluid. x = q/m, where x = 1 means equal electric and gravitational force.

## 1. Set-up

**Symmetry (PROVED).** ds^2 = -rho^2 T(y) dt^2 + R(y) drho^2/rho^2 + dy^2 + C(y) dphi^2, A_t = rho a(y), with rho = 1/r on the boundary.
The local chemical potential over the mass is w = x a/sqrt(T), which depends only on y. So the fluid fits the scaling symmetry exactly.
It does break the larger SO(2,1) symmetry of the empty solution: the fluid picks a rest frame, a(y) is no longer constant and T/R is no longer constant.
The cross term drho dy can be removed by rho -> rho g(y).

**Equations.** Let t,s,c be the y-derivatives of (1/2)ln T, (1/2)ln R, (1/2)ln C; th = t+s+c; A = a/sqrt(T); E1 = A/sqrt(R); E2 = a'/sqrt(T).

    t' + t th = -1/R + 3 + E1^2 + E2^2 + (b/2)(E + 3P)
    s' + s th = -1/R + 3 + E1^2 - E2^2 - (b/2)(E - P)
    c' + c th =  3 - E1^2 - E2^2 - (b/2)(E - P)
    E2' + E2 (s + c) = (b/2) x N,    A' = E2 - A t
    constraints: t - s = 2 A E2,   ts + tc + sc + 1/R = 3 + E1^2 - E2^2 + b P
    N = (w^2-1)^(3/2)/3,  E = int_1^w s^2 sqrt(s^2-1) ds,  P = wN - E  (zero for w < 1)

Force balance P' = N w' follows, which checks the factors of two. Both constraints stay satisfied to 1e-10 or better.
Smooth axis: C ~ y^2. Flat boundary: R/C -> 1. The boundary amplitude is a = lim a(y) sqrt(C/T).

**Two parameters (PROVED).** x = q/m, and b = 8 pi G L^2 m^4 g_s/(2 pi^2), where g_s counts spin states times species (g_s = 2 for one Dirac species).
So the number of species enters only through b. In the notation of 1008.2828: x = sqrt(2)/mhat, b = betahat mhat^4.
Check against that paper: at z = 2, mhat = 0.36 our algebra gives betahat = 19.95; they quote about 20. The limits z -> 1/(1-mhat^2) and z ~ 36/((1-mhat^2)^(3/2) betahat) also agree.
Shot solutions at x = 2.5, b = 1 and 10 and x = 2, b = 30 pass through a Lifshitz region with exponents 6.184, 1.789, 2.577, equal to the algebraic values.

## 2. Without the fluid (KNOWN, reproduced)

R = T = r^2, f = r^2 - 1 - 2M/r - a^2/r^2, smooth axis at r0: a^2 = r0^2 (1 + 2 r0 - 3 r0^2).
a_max = 0.67749 at r0 = (3 + sqrt 33)/12. Shooting and collocation both give 0.67749. This confirms A_t = a/r in the R + 6 - F^2 normalisation.
This is a fold. The second branch ends at r0 = 0.2258, a = 0.2573, where f gets a double zero (1/r0 = 4.43, as in 1412.1830).
Local potential on the axis: a/r0 = sqrt(1 + 2 r0 - 3 r0^2). At the fold it is 0.9297. Its largest value on the second branch is 2/sqrt 3.

## 3. With the fluid

For every x >= 1 scanned there is one connected curve of solutions, starting at a = 0. x and b were scanned over 1 to 3 (some to 7) and 0.001 to 10^4, plus the b = infinity limit solved separately.

**Main result.** Smooth static solutions exist for every a if and only if x > sqrt 2 = 1.4142, for every b.
For x < sqrt 2 the largest a stays finite and depends on b. (NUMERICAL, with the argument in section 4.)

| Threshold | Value | Status |
|---|---|---|
| Fluid first appears, on second branch only | x = sqrt3/2 = 0.8660 | PROVED |
| Fluid is present at the old fold, so the fold itself starts to move | x0 = sqrt(24/(15 + sqrt33)) = 1.0756 | PROVED |
| a_max becomes infinite | x = sqrt2, any b | PROVED for the uniform region; ARGUED and NUMERICAL for the defect |
| b1(x): below x0, the far arm of the curve goes past 0.6775 | table | NUMERICAL |
| b2(x): the fold disappears and the curve becomes monotonic | table | NUMERICAL |

b1: x = 1.00: 172; 1.01: 156; 1.02: 142; 1.03: 129; 1.04: 118; 1.05: 107.8; 1.06: 98.8; 1.07: 90.7; 1.0756: 86.5.
Read the other way, a_max exceeds 0.6775 for x above x_c(b): 1.0756 for b < 86.5; 1.059 at b = 100; 1.034 at 125; 1.014 at 150; 0.985 at 200; 0.947 at 300; about 0.90 at 1000.
So x = 1 is not special at finite b. Very many species can raise a_max even with x slightly below 1, through a small, dense, pressure-supported star. In the pressureless limit (b = infinity) static fluid needs x > 1, and then any x > 1 is enough.

b2: x = 1.08: 148; 1.09: 129; 1.1: 114; 1.15: 69; 1.2: 47; 1.3: 25.4; 1.4142: 14.2; 1.5: 9.6; 1.7: 4.25; 2: 1.63; 2.5: 0.51; 3: 0.215; 5: 0.0232; 7: 0.0056. For light particles b2 x^4 tends to about 13 to 14 (betahat about 3.4).

**Largest a for x < sqrt 2.** This is the larger of the fold value and the end value.

| x | b = 1 | 10 | 30 | 100 | 1000 | infinity |
|---|---|---|---|---|---|---|
| 1.0 | 0.6775 | 0.6775 | 0.6775 | 0.6775 | 0.818 | 0.88 (limit x -> 1+) |
| 1.2 | 0.678 | 0.682 | 0.696 | 0.872 | 1.002 | 1.041 |
| 1.3 | 0.679 | 0.700 | 0.822 | 1.006 | 1.143 | 1.188 |
| 1.4 | 0.683 | 0.744 | 0.994 | 1.207 | 1.41 | 1.486 |
| 1.4142 (just below sqrt2) | 0.683 | 0.754 | 1.026 | 1.257 | at least 1.474 | 1.598 |

So a_max jumps from a finite value (0.68 to 1.60, set by b) to infinity at sqrt 2. It does not grow without limit as sqrt 2 is approached from below.

**How the branches end.**
- x < sqrt 2: a finite a_end, where an infinitely long throat opens outside the star. The throat is AdS2 x R2: A = 1/sqrt2, no fluid (w = x/sqrt2 < 1), 1/R = 6 - alpha^2, where alpha = t is set by the star's charge. Nothing blows up. The star becomes hidden behind an extremal horizon.
- Followed for over 400 AdS lengths at x = 1.3, b = 30, the throat does not change. By collocation at x = 1.40, b = 30, a stays at 0.9942 while the throat grows from 14 to 93.
- x > sqrt 2: w > 1 in the throat, so it fills with fluid and slowly turns into the Lifshitz region of the uniform electron star, with R -> infinity, and a -> infinity. Followed to R above 90000 (x = 1.43, b = 10) and R above 60 and still growing exponentially (x = 1.5, b = 1). Directly solved to a = 60 at x = 2.5 and, by collocation, a = 45 at x = 3, b = 0.1.
- For x > sqrt 2 and b < b2 the curve still folds at about 0.68 to 0.8, comes back to a smaller a (0.26 to 0.75), then turns and runs to infinity. Solutions exist for all a, but a slow increase of a must jump at the fold.
- For small b the curve makes a shrinking, in principle endless, series of small folds near its end below sqrt 2, because the throat's decaying modes have complex rates for alpha below about 2.1 to 2.2. These do not affect the maximum.

**Black continuation.** The empty exterior ending on this throat is a one-parameter family with a(alpha) rising from 0.289 (alpha -> 0) through 0.477 (1), 0.881 (sqrt(10/3)), 1.075 (2), 1.97 (2.3) to infinity (alpha -> sqrt6). w never exceeds x/sqrt2 there, so for x < sqrt 2 it holds no fluid. Its end matches a_end of the star branch exactly. So for 1.0756 < x < sqrt 2 the static family carries on past a_end to every larger a, but with an extremal charged horizon instead of a smooth interior. (NUMERICAL)
If "a_max goes away" allows such horizons, sqrt 2 is not the dividing line; the question is only whether charge can get there.

## 4. Why

- sqrt 2 is set by a uniform region (PROVED). In the extremal planar throat A_t/sqrt(-g_tt) = 1/sqrt2. With sigma' = 0 the constraint t - s = 2 A E2 forces A^2 = 1/2 or t = 0, and the remaining equations then force b(E + P) = 0. So there is no fluid-filled throat of fixed size: either x < sqrt2 and it is empty, or x > sqrt2 and it must flow. The Lifshitz region needs w^2 = x^2 (z-1)/(2z) > 1, so x > sqrt 2 and no b helps.
- Large a means slowly varying (the change over one local length is 1/a), so the solution must look locally like the uniform zero-temperature state with mu = a/r. That is smooth only for x > sqrt 2. (ARGUED)
- 0.8660 and 1.0756 come from the local potential on the axis of the empty solution, not from a uniform region.
- b1 and b2 depend on the star's own field. We found no uniform-region explanation.

## 5. Where the fluid picture fails

- It needs many occupied levels: mL large, and k_F times the star's width large. At fixed b, mL grows as G -> 0, so this can be arranged. It fails at the onset (w -> 1) at 0.866 and 1.0756, near the star surface, and for b above about (mL)^(5/2), where the star is only about b^(-1/5) wide. Expect shifts of order 1/(mL) in x0. b1 at x below 1 needs extremely many species or heavy particles and is the least safe.
- sqrt 2 is safer. The Dirac equation in AdS2 x R2 has its pair-production threshold at m^2 L2^2 = q^2 E^2 L2^4, with no 1/4 shift, which again gives x = sqrt 2 at any mL. (KNOWN mechanism; our conversion.)
- Not covered: how fast fermions get there. On the first branch below the old fold no fluid is allowed when x < 1.0756, so matter would have to be pair-created or added. We also did not test stability, clumping along the axis, free energies, or time evolution. So nothing here shows cosmic censorship is saved or violated.

## 6. Is it obvious?

Partly. An expert would expect sqrt 2 at once from the uniform electron star, and the 1.0756 onset takes a few lines. Less obvious: a_max stays finite between 1 and sqrt 2; it depends on the number of species; it jumps at sqrt 2 rather than diverging; the branch ends on a smooth extremal horizon, not a singularity; and x = 1, the weak gravity value, is a threshold only in the pressureless limit. A useful calculation, not a breakthrough.

## Methods and checks

1. Shooting in C (Dormand-Prince, error 1e-10) with arc-length tracing. 2. Collocation (scipy solve_bvp), controlled by outer length, amplitude or position along the curve. 3. Separate code path for the pressureless limit.
Collocation confirms: a_max = 0.67749; a_end(1.05, 107.8) = 0.67740 (shooting 0.67740); a_end(1.2, 30) = 0.61871 (same); a_end(1.05,100) = 0.65848 (same); b2(1.3) between 25.0 and 25.4 (shooting 25.37); b2(2.0) just above 1.61 (shooting 1.63); the different behaviour at x = 1.40 and 1.43. The two share the same equations of motion.
Weak points: at b >= 1000 and x near sqrt 2 shooting runs out of digits, so those entries are lower bounds or come from b = infinity. An early version stopped too soon at small b; fixing it moved some end values below 0.36 but no threshold. The absence of separate extra branches for x >= 1 rests on a grid scan. For x < 1 separate branches do exist at large b.

## 7. Prior work (searched 27 December 2026, after the answer)

arXiv queries (9), Zenodo (4, no hits), and INSPIRE citation lists of 1702.05490 (104), 1709.07880 (146), 1008.2828 (178) and 1412.1830 (49), filtered by keyword on title and abstract, not read in full. We found no earlier study of a charged fermion fluid with an a/r or other localised potential in this setting.
- 1412.1830 (Horowitz, Iqbal, Santos, Way): the empty solution, the fold at 0.678, the end at 4.43, and hovering black holes. No fluid.
- 1709.07880 (Crisford, Horowitz, Santos): charged scalar, numerics mainly for faster-falling profiles. Footnote 1 says a fermion would need "a more complicated analysis". So the gap is stated there.
- 1901.11096 (Horowitz, Santos): dilaton and two Maxwell fields, scalar matter only.
- 1008.2828 (Hartnoll, Tavanfar): the uniform star and the mhat < 1 condition, which is our sqrt 2. KNOWN.
- 2602.10460 (Acito, Grandi): electron star in global AdS at finite temperature, uniform on the sphere. Opened at abstract and introduction only.
