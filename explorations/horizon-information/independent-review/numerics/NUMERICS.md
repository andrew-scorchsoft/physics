# Independent numerical reproduction, Gravity 24–28

Revision 8bd36e0. All code here was written from the manuscripts' equations before the authors' scripts were opened. Floating-point checks only, with no interval arithmetic. Nothing below proves an inequality. Full output is in `results.txt`. Each script runs in under about a minute and a half on one core.

## Verdict

No printed number I checked is wrong beyond its stated error, and no headline inequality could be broken. The G27 sharp-fraction claims, which the authors' own scripts never test directly, survive three separate nonlinear codes and direct optimisation. The problems are of scope and validation, not arithmetic (findings N1–N7).

## 1. Claims, paper values, my values

Error estimates come from grid, basis or method changes. "Holds" means consistent with the claim at the points tested.

### G27 (pulses), units r_h = 1

| Claim | Paper | Mine | Method | Error | Verdict |
|---|---|---|---|---|---|
| Bound ρ(d) ≥ (1+d/π)^-2 | bound only | see table below | K_d is a causal convolution, `a + k*a`. I computed k(v) two ways, then took the operator norm of a Toeplitz Galerkin matrix by Lanczos | k: 1e-8 for v ≤ 30, 2e-5 at v = 100; norm: about 1e-6 relative | Holds at all d. Loose by up to a factor 2 near d = 10 |
| d²ρ(d) → π² = 9.8696 | limit | 9.99562 (d=1000), 9.88663 (d=10⁴) | same | 1e-6 | Holds. Approach is slow and non-monotone, with a hump near 11.85 around d = 30 |
| d²ρ_c(d) → 4k² = 80.7629 (zero endpoint) | limit | 82.3612 (1000), 80.9559 (10⁴) | same, with a projected operator | 3e-5 | Holds. Hump at about 118 near d = 30 |
| Nonlinear infimum = linear value ‖K_d‖^-2 at every d | exact statement | linear optimum sent forward at I ~ 1e-6 to 1e-5 gives (M/I)/ρ = 1.0000015, 1.0000047, 1.0000088 at d = 3, 10, 20 | double-null code and spectral Bondi code, agreeing to about 1e-6 or better | 1e-6 | Holds |
| Same claim, attacked at order-one energy | – | smallest (M/I)/ρ found: 1.0002 to 1.0012 at M = 1e-4; 1.015 to 1.12 at M = 0.01; 1.14 to 2.4 at M = 0.1; 1.5 to 10 at M = 0.5 (d = 3 to 43) | profile optimisation (BFGS, random starts, signed profiles) with a third code evolved outwards from the marginal tube | 1e-4 | Could not beat it. The infimum is approached only as energy → 0 |
| Same for zero-endpoint input (paper claims only the limit) | – | smallest ratio 1.0000 to 1.003 at I = 1e-4, 1.008 to 1.09 at I = 0.1, for d = 3 to 60 | forward optimisation over cosine news | 1e-3, limited by 10 modes at d = 60 | Consistent with the linear value at finite d as well |
| Fraction table, T = 1 | 0.9999036 | 0.99990360 | double-null and Bondi agree | 1e-8 | Reproduced |
| T = 4 | 0.9949708 | 0.99497079 | both | 1e-8 | Reproduced |
| T = 12 | 0.9337218 | 0.93372186 | both | 1e-8 | Reproduced |
| T = 60 | 0.0618711 ± 2.3e-5 | 0.06186754 | spectral Bondi, 7 grids | 1e-8 | Within the stated error, but the last two printed digits are wrong |
| Trial-profile table, d = 10, 100, 1000, 10⁴ | 11.6898, 10.7271, 9.9988, 9.8876; 73.632, 95.061, 82.399, 80.967 | 11.6773, 10.7167, 9.9957, 9.8866; 73.655, 94.922, 82.364, 80.956 | convolution kernel | 1e-4 | Agree to 0.15%. These are trial values, not optima |

Actual values against the bound:

| d | 0.1 | 1 | 3 | 10 | 30 | 100 | 1000 | 10⁴ |
|---|---|---|---|---|---|---|---|---|
| d²ρ(d) | 0.0097531 | 0.7791542 | 4.301930 | 11.357238 | 11.848151 | 10.715192 | 9.995616 | 9.886633 |
| d²(1+d/π)^-2 | 0.009393 | 0.575394 | 2.354942 | 5.714836 | 8.087150 | 9.277524 | 9.807883 | 9.863406 |
| ratio | 1.04 | 1.35 | 1.83 | 1.99 | 1.47 | 1.15 | 1.019 | 1.002 |
| d²ρ_c(d) | 0.009996 | 0.999262 | 8.844678 | 69.71917 | 117.60908 | 94.85325 | 82.36124 | 80.95594 |

Two facts help the reader and are not in the paper.

- **Convolution structure.** The background is static, so K_d is a truncated causal convolution with one scalar kernel. The kernel runs from k(0+) = 1/4 to k(∞) = 1/2, and k̂(s) = X(∞)/X(1) − 1 for the horizon-regular radial solution X. That gives every ρ(d) at almost no cost.
- **Fixed energy (NUMERICAL).** Near-optimal profiles at fixed I have (M/I)/ρ(d) − 1 ≈ (3 to 6) × I/d in units r_h = 1, for d ≥ 30 or I ≤ 0.1. For I = 1 the values are 1.83, 1.163, 1.035 and 1.011 at d ≈ 11.5, 31, 101 and 301. For this one family, the fraction at fixed positive energy tends to the same π². The paper lists this scaling as open (`pulses/body.tex:384`). It is evidence for an answer, not a proof.

### G26 (records), H_Λ = 1

| Claim | Paper | Mine | Method | Error | Verdict |
|---|---|---|---|---|---|
| F_* at y_b = 4, 3, 2.8, 2.791 | 0.01271456, 0.02211749, 0.32905070, 3.74610955 | same to all 8 decimals | ray and mass equations shot backwards in advanced time from the marginal end; record from a = sinh^(2/3)(3t/2) in cosmic time | < 1e-8 | Reproduced |
| L_b, F_b and two-term columns | table | same to all decimals | same | < 1e-8 | Reproduced |
| Crossing y, density ratio | 2.79014969144, 21.7211348269 | 2.790149691437, 21.721134826903 | root of the mean integral | 1e-12 | Reproduced |
| Second coefficient → 1/10 | 0.100000005 at y_b = 2.79015 | 0.1000795, 0.1000139, 0.10000082 at x_b = 2.2e-3, 3.9e-4, 2.3e-5 | 30-digit shooting | 1e-8 | Holds |
| Bracket for F_* | inequality | satisfied in all four rows | – | – | Holds |
| No rate history with a lower peak works | F > F_* needed | random histories need ≥ 1.03 F_*; optimised ones reach 1.0000 to 1.025 F_*, from above; constant rate 1.000007 | forward ray and mass, piecewise-linear m_v, Nelder–Mead | 1e-5 | Could not beat it |
| Smooth completion just above F_* | exists | built at 1.01 and 1.001 F_*, y_b = 3: stops at R_f < R_N, positive mass, neighbouring rays separate. At 0.99 F_* it fails | explicit smooth blend and taper | – | Holds |

### G25 (magnetic)

| Claim | Paper | Mine | Method | Error | Verdict |
|---|---|---|---|---|---|
| Supremum (3−λ)/(1−λ), λ < 1 | 3, 5, 21 at λ = 0, 0.5, 0.9 | explicit laws reach 2.9940, 4.9801, 20.588 with R = 0.999 R_* | κ(x) built directly; u, h, q, f and horizons by quadrature; growth from the clock geodesic in the numerical lapse | 1e-5 | Holds |
| Constraints 0 < κ ≤ 1, u > 0, W ≥ \|P\|, one static region | stated | all satisfied; one horizon at λ = 0, two at λ > 0 | finite differences of u over about 30 e-folds of field | 1e-10 (κ: 6e-4 at one grid edge) | Holds |
| Fixed-law gap | L < (3−λ+Δ)/(1−λ+Δ) | satisfied by every law built, for example 2.941 < 2.993 | Δ from each law | – | Holds |
| λ = 1 unbounded across laws | – | L = 10 and 100 | same | 1e-4 | Holds |
| λ > 1: one law, arbitrarily long | – | λ = 1.05 and 1.5: one law each gives L = 6.33, 63.6, 318 as Q → 1, with the predicted roots | same | 1e-4 | Holds |
| Explicit law λ, k | 2.1756907866, 0.2523847008 | 2.17569078655, 0.25238470082 | mpmath quadrature | 1e-11 | Reproduced |
| Loss table (thin shell to r = 0) | 0.046772916, 0.041255441, 0.040862467, 0.040826001 | same to within 1e-9 | w = 1/v̇ form, with no m_v in the equations | 1e-9 | Reproduced |
| Loss bound, adversarial pulses | limit α → 0 | 25 random four-shell pulses and an optimiser: a single early shell is worst. At C = 2, μ = 0.25 the loss is 0.122, 0.0463, 0.0409, 0.0406 at α = 0.1 to 1e-4; limit 0.0408 | same | 1e-4 | Holds as a limit only. At α = 0.1 the loss is three times the limiting value (the paper says finite α can exceed it) |

### G24 (clocks)

| Claim | Paper | Mine | Method | Error | Verdict |
|---|---|---|---|---|---|
| The match family has 3 parameters | eq. (family) | null space of dimension 3 | singular values of the discretised Hessian equations | gap 1e13 | Holds |
| Trapped match iff D_f < 2/H | sharp | best margin 3.7e-3, 3.7e-4, 0, 0 at D_f H = 1.99, 1.999, 2, 2.001, for durations 0.3 and 3 | linear programme over the whole family, any sign of W | 1e-9 | Holds and is sharp |
| Tolerance bound | ε ≥ 0.0785 for a = T, L = 1 | a trapped match first appears near ε = 0.23 | linear programme over radii (Chebyshev, degree 5 to 10); an upper estimate of the true threshold | 5% | Valid but loose: factor 3 here, 9 for L = 4, 5 for k = 1, 3 for a = T^(2/3) |
| Tolerance for the width theorem | none given | past the critical width the error needed is ≤ 0.027, 0.12, 0.28 at D_f H = 2.02, 2.1, 2.25 (H = 1, unit duration) | same | upper estimates | The proposition gives 0 for constant H, so says nothing here |

### G28 (signals)

| Claim | Paper | Mine | Method | Error | Verdict |
|---|---|---|---|---|---|
| Two-ramp error ≤ C(δ/h + ηh) | constant not given | worst error/(δ/h + ηh) → 1 as h → 0, 1.36 at h = 0.4 | spectral solution of the physical equation with s ≠ 0; worst Hessian error from the numerical derivative of the estimate at every node | 1e-3 | Holds |
| Optimal exponents, no gradient budget | δ^1/2 η^1/2 | 0.502, 0.498 | fit over δ = 1e-3 to 1e-7, η = 1 to 0.01 | 0.005 | Holds |
| q = 1 | 1/2, 1/2 | 0.502, 0.498 | same | 0.005 | Holds |
| q = 2 | 2/5, 3/5 | 0.405, 0.596 | same | 0.005 | Holds |
| q = ∞ | 1/3, 2/3 | 0.341, 0.661 | same | 0.008 | Holds |
| Minimum-size term ηh₀ | – | error/(ηh₀) = 1.09 for η = 1, 0.1, 0.01 | same | – | Holds |
| Lower-bound pairs indistinguishable | discrepancy ≤ 2δ | 0.05 × 2δ over random and extreme inputs; slopes ±0.025 √(δη) | physical equation solved on both members | 1e-3 | Holds. Example constants differ from the upper bound (2.03) by about 80 |

## 2. Are the authors' scripts independent validation?

I ran `exterior_check.py` and `inverse_check.py`. Both pass and print the manuscript tables (T = 60 grid change 2.24e-5 against the printed 2.3e-5). The other scripts listed also pass.

| Script | What it does | Class |
|---|---|---|
| G27 `exterior_check.py` | Finite differences for the paper's own reduced system. The tube flux residual is a real test of the evolution. The bounds are only asserted for profiles that miss them by large factors. The collar section uses invented profiles, not solutions | Consistency check. No test of the sharp constants |
| G27 `inverse_check.py` | Evaluates two fixed trial profiles, the ones used in the proof, so it samples the upper bound only. It never computes ‖K_d‖, tries other profiles or runs a nonlinear case | Consistency check. The equality ρ = ‖K_d‖^-2 and both lower bounds were untested before this review |
| G26 `events_check.py` | Rebuilds a completion, then finds the horizon by integrating the ray back from the final root, and recomputes the crossing in cosmic time | Independent validation of the reconstruction |
| G26 `events_optimum_check.py` | Two integrations of the same pair of equations in different variables, both sharing `dust_radius`, J and p. Constant rate only | Independent for the value of F_*. Does not test that no other history does better |
| G26 `bracket_check.py` | Rescaled form of the same equation | Consistency check, useful for the 1/10 |
| G25 `threshold_check.py` | Builds joins and checks value and pressure integrals. The growth factor is set to b/α rather than measured; horizons, κ ≤ 1 and λ > 1 are not checked here | Consistency check. The factor column is circular |
| G25 `infall_check.py` | Geodesic evolution, a separate energy quadrature and a symbolic connection | Independent validation for simple pulses, not adversarial ones |
| G25 `matter_check.py` | One explicit law with λ = 2.1757 found two ways, plus critical masses | Independent for that example |
| G24 `equivalence_check.py` | Symbolic substitution of the paper's formulas; sharpness checked by evaluating the paper's inequality at chosen points | Verifies algebra. Circular as a test of necessity |
| G24 `radial_check.py` | Integrates null and timelike geodesics and finds the intersections | Independent validation of the pulse example |
| G28 `probe_check.py` | Centred-difference solve of the physical equation against the reduced integral | Independent for the change of variables. The error test uses one fixed error pattern and asserts a ratio below 2, so it is not adversarial. The lower-pair check re-evaluates the paper's formula |

## 3. Findings

- **N1, MINOR, CONFIRMED.** `pulses/body.tex:344`. The converged T = 60 fraction is 0.0618675, not 0.0618711. The error is inside the stated grid change, but digits beyond 0.0619 should go.
- **N2, MINOR, CONFIRMED.** `pulses/positive.tex:7-26` and `64`. The closed-form bound is sharp only as d → ∞. At d ≈ 10 the true minimum is twice the bound, and d²ρ overshoots π² by 20%, d²ρ_c overshoots 4k² by 46% near d = 30. The paper should print these exact values next to its trial values.
- **N3, MINOR, CONFIRMED.** `pulses/positive.tex:57-104`. The infimum at each d is approached only at zero energy, and I found a strict excess at every positive energy tried. At d ≈ 39 and I ≈ 5.3 (hole mass 0.5) the best fraction found is 2.4 times the "nonlinear infimum". "Under any fixed finite positive energy ceiling" is correct but easy to misread as a statement about finite-energy pulses. Say so in the abstract.
- **N4, MINOR, CONFIRMED.** `pulses/numerics.tex:2-24`. The scripts do not test the paper's central equality or either lower bound. The caveat at line 24 is honest. The scripts here fill the gap.
- **N5, MINOR, CONFIRMED.** `magnetic/body.tex:146`. The supremum needs laws whose angular signal speed nearly vanishes. From eq. (convex), ∫₀^x κu dt = P + λ = 2b/r_i − 3 + λ, which tends to 0 as r_i → 2b/(3−λ), while xu > 1 there. So the u-weighted mean of κ, the squared angular speed, must tend to 0 for every such law. The laws built here have κ ≈ 0.0003 over many decades of field at R = 0.999 R_*. This is a physical cost of approaching threefold growth, and the paper does not state it.
- **N6, MINOR, CONFIRMED.** `clocks/body.tex:240-271`. The tolerance bound is loose by factors of 3 to 9 in the cases tried, and it gives nothing for the constant-H width theorem. There, a 1% overshoot of the critical width is compatible with trapping at coefficient error about 0.03, so the sharp width is not a robust experimental discriminator.
- **N7, EDITORIAL, CONFIRMED.** The scripts named as reproducing G24 and G25 check algebra or set the quantity they report (section 2). Describe them that way.

## 4. What was not checked

- G27's interior delay theorem (Theorem 1) and the reflected-flux estimate, beyond running the authors' script.
- G25's off-axis polarisation and self-dual action; G24's global completions; G28's global minimax lower bound over all protocols.
- Optimisation used 7 to 10 modes and a few starts. It gives no certificate that a stranger profile cannot do better.
- In the outward code at d = 100 the flux residual is 3e-5, so ratios there are good to about 1e-4.
- The Bondi run failed for one case (d = 20, I = 9.85), where the double-null result stands alone.
