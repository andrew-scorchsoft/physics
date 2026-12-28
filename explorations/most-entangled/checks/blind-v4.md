# Blind recalculation: area of the edge at fixed 3-volume or fixed 4-volume

Done without opening anything else in this folder or in `open-problems/screen-2/`, and without reading commit messages. The one thing seen by accident was a list of file names (`gaps.md`, `gaps-*.py`). G = 1, D = 4, dA means the second-order change unless it says "first order". Scripts: `blind-v4-*.py`.

## Frozen answers

1. **Coefficients.** In flat space dA/dV3 = 2/R and dA/dV4 = 3/R², with V4 = 2πR⁴/3. Verified.
2. **Fixed V4: -dA/4 = K**, with no remainder, for both parities and for both kinds of data. NUMERICAL (exact rational arithmetic, l = 2 to 12, six radial profiles and all their cross terms, 1584 matrix entries counting both volumes, no mismatch). Not proved for general l.
3. **Fixed V3: -dA/4 = K for metric-only data, but not for extrinsic-curvature data.** There -dA/4 = K + (π/R) ∫₀ᴿ Y² dr, where Y = φ for magnetic parity, and for electric parity Y solves Y' + (l+1)Y/r = P, regular at r = 0. The extra piece is never negative. Same status and same range as 2. For constant B (l = 2) the ratio (-dA/4)/K is 4/3.
4. **Tiny ball, tips a proper time 2R apart, light-cone-cut edge:**

| | E² | B² |
|---|---|---|
| dA / (πR⁶) | 8/135 | 0 |
| dV4 / (πR⁸) | 17/945 | 1/315 |
| (dA - 3 dV4/R²) / (πR⁶) | 1/189 | -1/105 |

   With the edge chosen by the stationarity rule instead, dA at fixed V4 is -(π/105) R⁶ (E² + B²). At fixed V3 it is -πR⁶ (E²/105 + 4B²/315).
5. **First-order matter.** At fixed V3, -dA/4 = K for every T_ab. At fixed V4, -dA/4 = K - 2π ∫_D φ T d⁴x, where T is the trace, D the diamond and φ = ((R-|t|)² - r²)/4R². So the two agree when the trace averages to zero with that weight, and for traceless matter always (Maxwell, radiation, a conformal scalar with its improved stress tensor). They don't agree for dust (uniform dust: ratio 7/6), for de Sitter (ratio 5/3) or for a massive or minimally coupled scalar in general.
6. **Wang, arXiv 1904.01034.** The Alexandrov area is right. The D-dimensional 4-volume formula has two wrong coefficients (details below).

## Derivation

**Gauge and modes.** Transverse-traceless gauge, h_0a = 0. Then x^i x^j h_ij = s(t,r)Y (electric) and x^i h_iA ∝ s X_A (magnetic), where sY solves the flat scalar wave equation. The gauge conditions fix all other components from s. Data are polynomials, s = r^(l+2n) at t = 0 (metric only) or ds/dt = r^(l+2n) (extrinsic curvature only). Different l, m, parity, and metric with extrinsic-curvature data, don't mix, by rotations, reflection and time reversal.

**Second-order metric.** Only its l = 0 part matters, since the round sphere is stationary for A - cX. Its effect is that of the source T_eff = -G₂[h,h]/8π put into the first-order matter formula of answer 5. The contribution is +∫ w G₂_00 for V3, and that plus ∫_D φ R₂[h,h] for V4, with w = (R²-r²)/2R. The formulas used for G₂_00 and R₂ were checked against a full expansion of the Ricci tensor for the constant-E and constant-B waves.

**Matter formula.** Integrate φ R₁ over D by parts. In each half ∂_a∂_b φ is proportional to the flat metric, φ vanishes on both cones, and its time derivative jumps at t = 0. The three pieces give (3/R²) dV4, the cone displacement inside dV4, and (2/R) dV3: ∫_D φ R₁ = (3/R²) dV4 - (2/R) dV3. With R₁ = -8πT this gives the V4 formula from the V3 one. ARGUMENT, then checked exactly on six random spherical metrics (static, time-dependent and conformal parts together) and on de Sitter (`blind-v4-matter.py`).

**Boundary of the domain of dependence.** Write the future sheet as t = R - r + u₁ + u₂ with the edge at r = R + ρ, t = τ. The null condition becomes ordinary differential equations along the flat generators:
u₁' = -h_nn/2, with u₁(R) = ρ + τ, and
2u₂' = |∇u₁|² + 2h_ni ∂_i u₁ + (h²)_nn - u₁ ∂_t h_nn, with u₂(R) = ρ h_nn/2. The past sheet is the time reverse.
V4 = ∫(u₂⁺ + u₂⁻) + ∮ρ² - ¼∫ h·h, plus the second-order metric.

**Caustics.** Near the tip u₂ grows like 1/r, which is integrable against r² dr. The true boundary differs from the expansion only where r is of order ε (the wave's size), a region of 4-volume of order ε⁴. So the crossing region can't affect order ε². ARGUMENT, and tested: the exact Kasner and plane-wave diamonds below include their real tips.

**Choosing the edge.** For V3 the edge Hessian is (L-2) ρ² - ½ l(l-1) τ², with L = l(l+1). For V4 it is (L-2) ρ² + 0·τ². So **the rule doesn't fix time displacements of the edge at fixed V4**. For vacuum waves this does no harm: the term mixing τ with h also vanished in every case, so dA is the same whatever τ is. With first-order matter that mixing term need not vanish, and then no stationary edge exists. This doesn't affect dA at first order, but it is a gap in the rule at second order.

**Normalisation of K.** The TT action is (1/64π)∫(ḣ² - (∂h)²). Matching the norm of h to that of s for free waves over all space gives φ = N r ds/dt with N² = L/(16π(L-2)) for magnetic parity, and φ = N r d²s/dt² with N² = 1/(16πL(L-2)) for electric parity. In both cases φ is r times x x (Weyl), so the two parities match under duality. ARGUMENT. No constant was adjusted to fit the area.

## Checks

- **Pure gauge.** The n = 0 data (static, both parities; and electric with ds/dt = r^l) are gauge. They shift the edge at first order and have non-zero G₂. After the edge rule both functionals give exactly 0.
- **Exact Kasner (2/3, 2/3, -1/3), E only.** Exact null cones, four sizes, extrapolated to zero: dA/(πR⁶E²) = 0.05925923 against 8/135 = 0.05925926, and dV4/(πR⁸E²) = 0.01798941 against 17/945 = 0.01798942. NUMERICAL.
- **Exact vacuum plane wave, E² = B².** dA/(πw⁴R⁶) = 0.0296296296 against 4/135, and dV4/(πw⁴R⁸) = 0.010582010582 against 20/1890. NUMERICAL, 10 digits or more. With Kasner this fixes the E² and B² numbers separately.
- **The two routes agree.** The mode code with the light-cone-cut edge gives 1/189 for E² and -1/105 for B², as the tiny-ball code does.
- Flat space and de Sitter come out right.

## Wang, arXiv 1904.01034

His H² is H_ijk H^ijk = 2B² and D² = 4E² in D = 4.

- **Area (section IV B and Table II).** (14d²-32d-4)E² + 6(d-4)H² - 3D² gives 8π/135 E² and 0 for B². We agree.
- **4-volume (section V, last formula).** It prints (7d³+58d²+146d+**108**)E² + **6**(d+2)(d+6)H² - (3/2)(d+2)D². In D = 4 that is 0.017919π E² + (2/315)π B². The exact solutions give 0.017989π E² and (1/315)π B². The coefficients should be **116** and **3**.
- **Why.** (a) H²: adding up his own two parts (written out in Appendix C of version 1) gives 3(d+2)(d+6) for every d, so the last sum slipped by a factor of 2. (b) E²: in his √g the term +2E_ik E^k_j n^i n^j r²t² should have a minus sign. It comes from C_k00i C^k_0^0_j, where one time index is raised. That changes 108 to 116.
- **How big.** The E² error is 0.4%. The B² one is a factor of 2. With the printed values, the combination dA - 3 dV4/R² would be 0.005502π E² - (2/105)π B², not π/189 and -π/105, and the E² + B² result at the stationary edge would fail.
- **Versions.** The same formula is in versions 1 and 2 (22 August 2019, the latest). Crossref lists no erratum for PRD 100, 064020, and a web search found none. The journal page refused access, so **the printed journal version and its supplement haven't been checked**.
- We didn't recheck his geodesic-ball, light-cone-cut or maximal-slice results. The corrected coefficients are tested against exact solutions only in D = 4; for other D they rest on redoing his sum.

## What isn't settled

- A proof of -dA/4 = K at fixed V4 for general l.
- What fixes the edge in time at fixed V4 once matter is present.
- Whether anything here is already published. No search was done, apart from the errata.

*Frozen here, before opening `gaps.md`.*

---

## Comparison with `gaps.md` (written after the freeze; nothing above was changed)

**Every number both of us calculated agrees.**

| Item | Here | `gaps.md` |
|---|---|---|
| Waves at fixed V4, stationary edge | -dA/4 = K, l = 2 to 12 | Same, l = 2 to 8, plus a proof for every l |
| Excess at fixed V3 | (π/R)∫Y² | Same, using the formulas in `referee-1.md` section 3 |
| Edge Hessian for V4 | L-2 in space, 0 in time | Same |
| Tiny ball, tips fixed | 8π/135 E²; 17π/945 E² + π/315 B² | Same |
| Tiny ball, stationary edge | -π(E² + B²)/105 | Same |
| Traced matter | K - 2π∫φT | Same, their equation (1) |
| Wang's H² coefficient | Twice too big | Same |

**What this adds, or where I'd push back**

1. **The stationary-edge rule for V4 breaks down in time once matter is present. `gaps.md` doesn't say so.** Moving the edge in time costs nothing at second order for any l. So if the first-order metric pushes the edge in time, there is no stationary edge at all, rather than an undetermined one. Vacuum waves don't push. Traceless matter can: for h = 2t r^l Y_l η, whose T_ab is traceless and conserved, the push is 2 - 24/((l+3)(l+4)) (R = 1), which is 6/5 at l = 2 (`blind-v4-edge-time.py`, exact, with a boost as control). The first-order statement, -dA/4 = K for traceless matter, stands. A combined claim at second order for matter and gravitons needs another way to fix the edge in time. For V3 this happens only at l = 1.
2. **Wang's E² coefficient is traced.** `gaps.md` left this open. It's a sign error in his √g, and correcting it turns 108 into 116.
3. **E² and B² are now tested separately.** Their plane wave tests only the sum. The exact Kasner diamond has B = 0, so the two solutions together confirm each coefficient.
4. **No erratum on Crossref.** The journal version is still unchecked.
5. I ran `gaps-even-proof.py` and it leaves no remainder, but I haven't refereed the proof for every l, or anything in the section on 2306.01837.

One loose phrase above the line: not every pure-gauge case has non-zero G₂. The static electric l = 2 one is a constant shear, so its G₂ is zero.
