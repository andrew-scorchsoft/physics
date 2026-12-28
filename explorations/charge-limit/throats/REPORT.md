# A charged star down an infinite extremal throat in AdS4

Independent derivation. Our earlier work on this question was not consulted. L = 1, m² = Δ(Δ−3), x = q/q_W, q_W = Δ. Labels: PROVED, NUMERICAL, ARGUED, CONJECTURE. No specialist has checked any of this, and no second person or agent has refereed it.

## Answer in brief

* For each (Δ, q) the solutions form a **discrete set, not a family**. The throat radius r is an output. (ARGUED by counting, NUMERICAL in every case computed.)
* They exist only in a **finite window of charge, x_min(Δ) ≤ x < x_∞(Δ)**, with

  **x_∞² = 2 − 6/Δ + 3/Δ²**, that is q² = 2Δ(Δ−3)+3 = 3+2m².

  This is where a planar extremal throat (AdS2×R²) becomes unstable. There is no solution at x = 1.2 or above for Δ ≤ 10, and none at 1.5 for any Δ. (NUMERICAL)
* **r diverges at the top**: r ≈ [m² / 3(q_∞² − q²)]^{1/2}, a power −1/2. **r never reaches zero at fixed Δ.** At the bottom the family folds back at a finite r and spirals to a singular star (central scalar → ∞).
* Above a charge x_max(Δ), r is a closed formula: the radius at which the throat is exactly marginally stable. Below it (only for Δ > 5.893) r has to be computed.
* **Δ = 2 has no solutions found at any charge from 0.7 to 1.5.** For Δ = 4 and 5 the whole window lies below q_W. The window straddles q_W only for Δ > 3+√6 = 5.449.
* Benchmark Δ = 8, x = 1.02: **r = 0.70674181347, φ(0) = 0.28369319083**.
* As Δ → ∞, x_min → 1 (as 1 − 0.34/Δ), so q_W is the exact lower limit only there.

## 0. Conventions checked

The source of arXiv:1709.07880 was opened. Its action, field equations (R_ab + 3g_ab = 2(F F − g F²/4) + 2 DΦ DΦ† + h.c. + 2m² g|Φ|², ∇_a F^a_b = iq[...]), and Δ = 3/2 + √(9/4+m²) match the brief. In its section 3, q_W = Δ comes from the superradiance condition 0 < ω < qμ with ω → Δ and μ → 1 for a **vanishingly small** extremal hole. So it is a small-hole statement, and it is confirmed as stated. The nonlinear numbers in that paper are mostly for Δ = 2 and profile n = 8.

## 1. Equations and counting

Gauge I: ds² = −h dt² + dλ²/h + R² dΩ², A = A(λ)dt, φ real.

* R'' = −2R(φ'² + q²A²φ²/h²)
* h'' + 2h'R'/R = 6 − 4m²φ² + 8q²A²φ²/h + 2A'²
* (R²A')' = 2q²R²Aφ²/h,  (R²hφ')' = R²(m² − q²A²/h)φ
* constraint: 1 + 3R² = RR'h' + hR'² + R²A'² + 2m²R²φ² − 2q²A²R²φ²/h − 2R²hφ'²

Checked against the symbolic Einstein tensor, Maxwell and Klein-Gordon equations in this gauge and in a proper-distance gauge.

**Throat (PROVED, symbolic residual zero).** R = r, h = k²λ², A = Eλ with k² = 6 + 1/r², E² = 3 + 1/r². This is the near-horizon limit of the extremal hole with Q² = r²(1+3r²).

**Modes in the throat.** With ρ ∝ λ:

* scalar: φ ~ ρ^{−1/2±ν}, ν² = 1/4 + m²r²/(1+6r²) − q²r²(1+3r²)/(1+6r²)²
* radius: δr ~ ρ. The would-be ρ^{−2} partner is removed by the constraint (Birkhoff).

**Count.** A smooth centre has two free numbers: φ(0) and the local potential A(0)/√h(0). There are two conditions: no δr ~ ρ mode, and no ρ^{−1/2+ν} mode. So solutions are isolated, and r is not free. (ARGUED)

Three points matter here.

1. **For 0 < ν < 1/2 both scalar modes decay.** If you only ask that φ → 0, one condition drops out and you get a one-parameter family. That is not the right problem. Joining a throat of length ρ_c to a scalar-free outside fixes the ratio of the two modes at ρ_c to be O(1), so (slow)/(fast) ~ ρ_c^{−2ν} → 0. The fast mode is the right one, but convergence with throat length is slow. (ARGUED)
2. **ν imaginary is excluded.** φ then oscillates in ln ρ with infinitely many nodes. So ν² ≥ 0 is necessary for any nodeless solution. (PROVED)
3. **ν = 0 is a genuine second class.** φ ~ ρ^{−1/2}(C + D ln ρ) with D > 0. Here ν = 0 replaces the condition on the slow mode, so the count is unchanged, and r solves ν(r,q) = 0. It is the limit of long throats with ν² = −(cπ/ln ρ_c)². This was tested directly (section 5).

Also PROVED: R'' ≤ 0, so R rises monotonically to r. The star is always narrower than its throat.

## 2. Results (NUMERICAL)

### Critical charges

| Δ | x_min (first fold) | r there | φ(0) there | x_max (ν reaches 0) | r at x_max | x_∞ (r = ∞) |
|---|---|---|---|---|---|---|
| 2 | none found | | | | | none (x_∞² < 0) |
| 3 | none in 0.7–1.5; solutions only at x = 0.5774–0.5788 | | | | | 0.577350 |
| 4 | 0.780139 | 0.78478 | 0.979 | all marginal | | 0.829156 |
| 5 | 0.857816 | 0.58051 | 0.868 | all marginal | | 0.959166 |
| 6 | 0.896589 | 0.47590 | 0.800 | 0.948839 | 0.74459 | 1.040833 |
| 7 | 0.919271 | 0.41136 | 0.750 | 1.020856 | 0.91119 | 1.097307 |
| 8 | 0.933997 | 0.36695 | 0.710 | 1.066039 | 0.97812 | 1.138804 |
| 10 | 0.951770 | 0.30905 | 0.647 | 1.125398 | 1.04369 | 1.195826 |
| 12 | 0.962077 | 0.27195 | 0.599 | 1.163383 | 1.07580 | 1.233221 |

* ν > 0 solutions exist only for Δ > 5.8933. For Δ = 6 they occupy only 0.91852 < x < 0.94884, with marginal ones on both sides. For Δ = 7 there is a small marginal piece near the bottom, x < 0.9231.
* For Δ = 3 (massless) and just below, r falls as x rises, the reverse of Δ > 3.

### Throat radius r(x), first branch

"m" = marginal throat (ν = 0), where r is the root of ν(r,q) = 0. A dash means no solution.

| x | Δ=4 | Δ=5 | Δ=6 | Δ=7 | Δ=8 | Δ=10 | Δ=12 |
|---|---|---|---|---|---|---|---|
| 0.70, 0.75 | – | – | – | – | – | – | – |
| 0.79 | 0.94267 m | – | – | – | – | – | – |
| 0.80 | 1.15723 m | – | – | – | – | – | – |
| 0.81 | 1.49892 m | – | – | – | – | – | – |
| 0.82 | 2.26231 m | – | – | – | – | – | – |
| 0.86 | – | 0.59455 m | – | – | – | – | – |
| 0.88 | – | 0.73486 m | – | – | – | – | – |
| 0.90 | – | 0.91806 m | 0.49125 m | – | – | – | – |
| 0.92 | – | 1.20290 m | 0.58438 | 0.41409 m | – | – | – |
| 0.94 | – | 1.81712 m | 0.69066 | 0.49255 | 0.38823 | – | – |
| 0.95 | – | 2.69434 m | 0.75213 m | 0.53451 | 0.42608 | – | – |
| 0.96 | – | – | 0.82219 m | 0.57758 | 0.46491 | 0.33854 | – |
| 0.98 | – | – | 1.00183 m | 0.66854 | 0.54234 | 0.41282 | 0.33966 |
| 1.00 | – | – | 1.28446 m | 0.77203 | 0.62146 | 0.48177 | 0.40839 |
| 1.02 | – | – | 1.87973 m | 0.90428 | 0.70674 | 0.54890 | 0.47112 |
| 1.04 | – | – | 9.78808 m | 1.10015 m | 0.80473 | 0.61769 | 0.53239 |
| 1.06 | – | – | – | 1.42230 m | 0.92940 | 0.69123 | 0.59492 |
| 1.08 | – | – | – | 2.17071 m | 1.12047 m | 0.77331 | 0.66093 |
| 1.10 | – | – | – | – | 1.43439 m | 0.87028 | 0.73295 |
| 1.12 | – | – | – | – | 2.13654 m | 0.99772 | 0.81464 |
| 1.14 | – | – | – | – | – | 1.20484 m | 0.91275 |
| 1.15 | – | – | – | – | – | 1.35388 m | 0.97243 |
| 1.16 | – | – | – | – | – | 1.55795 m | 1.04550 |
| 1.18 | – | – | – | – | – | 2.42251 m | 1.26902 m |
| 1.20 | – | – | – | – | – | – | 1.66038 m |
| 1.22 | – | – | – | – | – | – | 2.71521 m |
| 1.25–1.50 | – | – | – | – | – | – | – |

**More than one solution.** Yes, near the bottom of the window. After the first fold the curve spirals inwards as φ(0) → ∞: for Δ = 8 it folds at x = 0.93400 and again at 0.94735, closing on about x ≈ 0.945, r ≈ 0.405. So there is one solution for x > 0.9473, two or more between 0.9340 and 0.9473, and by continuation infinitely many at the spiral centre. At Δ = 8, x = 0.945: r = 0.40690, 0.40543, 0.40540 (φ(0) = 0.526, 0.968, 1.311). The spiral is resolved to about φ(0) ≈ 1.3; the "infinitely many" is CONJECTURE from the pattern.

**A trap.** If the real part of ν is used when ν is imaginary, or φ = 0 is imposed at a finite cut-off, one finds "solutions" for x > x_∞ with r growing roughly exponentially in x (Δ = 8: r = 100 at x = 1.237, r = 1000 at x = 1.322). The first version of this code did exactly that. They have the wrong tail and are not solutions.

## 3. Understanding the limits

**Large r.** Expanding ν² = 0 gives q² = 3 + 2m² − m²/(3r²) + O(r⁻⁴), so r = [m²/3(q_∞²−q²)]^{1/2}. The ratio of exact to asymptotic r is 0.9998 at 1 − x/x_∞ = 10⁻⁴, for all Δ listed. (PROVED algebra, given that the solution is marginal; that part is NUMERICAL.) For m² > 0, r → ∞ from below q_∞. For m² = 0 it is reached from above.

**Why the top is marginal.** For x > x_max an infinite throat of the "fast mode" type would need ν² < 0. The star instead settles at the largest stable throat, ν = 0. Beyond x_∞ no large throat is stable, and the star family runs on instead with the scalar extending outside. (ARGUED, consistent with the shooting maps)

**Very heavy scalars, Δ → ∞ at fixed x.** The scalar becomes charged dust with qA/√h = m, and

* m²φ² = 3/[2(x²−1)] − α'²/(2x²), where g_tt = −e^{2α}. The central density is fixed by x alone.
* for x² ≥ 9/5: r² = (x²−1)/(6−3x²), diverging at x = √2;
* for x² < 9/5 the dust ends sharply where R' = 0, and r comes from an ordinary differential equation;
* **exact solution at x² = 9/5**: ds² = −cosh⁶y dt² + (4/3)(dy² + tanh²y dΩ²), m²φ² = (15/8) sech²y, r = 2/√3. (PROVED within the dust limit, symbolic.)
* numerically x_max(Δ) → 1.341640 on extrapolating Δ = 72 to 184, against 3/√5 = 1.341641, and r → 1.155 against 1.154701. (NUMERICAL agreement; that the limit is exactly 9/5 is CONJECTURE.)

**Small r.** As x → 1⁺ in the dust limit, r → 0.7441 √(x²−1): nearly balanced extremal dust, with a slight electric repulsion held in by AdS. At finite Δ, gradient energy cuts this off at |x−1| ~ 1/Δ, r ~ Δ^{−1/2}:

| Δ | (x_min−1)Δ | r_min √Δ | r√Δ at x = 1 |
|---|---|---|---|
| 16 | −0.4237 | 0.903 | 1.308 |
| 32 | −0.3803 | 0.852 | 1.186 |
| 64 | −0.3593 | 0.829 | 1.137 |
| 128 | −0.3488 | 0.819 | 1.114 |
| 256 | −0.3435 | 0.814 | 1.104 |

So the threshold tends to q_W − 0.34/L, about a third of a unit of charge below q_W. At x = 1.10, r = 0.426, 0.398, 0.384 for Δ = 64, 128, 256, closing on the dust value 0.3698. In strictly flat space r = 0 at fixed Δ would need qr finite with q → ∞, so it is only reached together with Δ → ∞.

**Comparison with known charge conditions**

| condition | charge | relation to the window |
|---|---|---|
| small extremal hole superradiant | x ≥ 1 | inside the window for Δ > 5.449, above all of it for Δ < 5.449 |
| planar extremal hole unstable near the horizon | x > x_∞ | exactly the top of the window (Δ > 3) |
| throat of radius r stable | ν² ≥ 0 | saturated for all x ≥ x_max |
| "charge exceeds mass" (large Δ) | x > 1 | bottom of the window as Δ → ∞ |

## 4. Benchmark: Δ = 8, q = 8.16

| quantity | quad-precision shooting | collocation |
|---|---|---|
| r | 0.7067418134697 | 0.706741813470(10) |
| φ(0) | 0.2836931908256 | 0.283693190825(2) |
| qA(0)/√h(0) | 6.7027237281792 | 6.702723728178(2) |

ν = 0.217362503. Safe to about 11 digits. (NUMERICAL)

## 5. Checks

* **Method A, shooting:** proper-distance gauge, extrapolation (Bulirsch-Stoer) integrator in double or 113-bit arithmetic, nested bisection on whether φ gets a node, turns up, or R turns over. No throat formula is put in.
* **Method B, collocation:** the other gauge, multi-domain Chebyshev with Newton and arclength continuation, throat out to λ = 10¹⁰–10²⁰. The constraint is not imposed. Relative violation is below 10⁻¹⁰ for tabulated points, rising to 10⁻⁶ on the deep spiral.
* They agree to 8 digits at (Δ,x) = (12,1.0), (10,1.0), (10,1.06); to 7 at (8,1.0); and to 4–5 at (8,0.96) and (7,0.98), where double-precision shooting converges slowly because ν is small. A shooting attempt at (12,1.1) did not bracket the solution, so that point rests on collocation alone.
* **Marginal solutions, tested without assuming ν = 0:** shooting towards the marginal point gives r = 1.43438 at (8,1.1), 1.49893 at (4,0.81), 1.20292 at (5,0.92) and 1.28448 at (6,1.0), against 1.43439, 1.49892, 1.20290 and 1.28446. At (12,1.2) it had reached only 1.618, still rising towards 1.660. At (8,1.1) these are ordinary asymptotically-AdS4 stars whose throat lengthens, with |ν| ln(length) staying near 0.47π over the resolved range. This is evidence that the marginal solutions are true limits.
* Class maps over φ(0) and A(0) for Δ = 2, 4, 8 show at most one place where a throat can open for a nodeless star. For Δ = 2 a scan of about 19,000 stars at each of x = 0.7, 1.0, 1.5 came nowhere near a stable throat. This is a search, not a proof.

**Weak points.** Solutions disconnected from the followed curve are not excluded for Δ = 3, 5, 6, 7, 10, 12, where only the curve was followed. For x very near x_∞ the marginal tail needs an enormous throat, so r there rests on the formula. The identification of x ≥ x_max with ν = 0 was tested by shooting at five points, not everywhere.

## 6. What r says about the outside

A static throat of radius r fixes the outer hole's charge, Q = r√(1+3r²). For an isolated round hole it also fixes μ = √(1+3r²) and mass M = r(1+2r²). If the outside is not round (a hole hovering over a planar horizon, held by a localised boundary field), r still fixes Q, but the boundary amplitude a needs:

1. the scalar-free hovering-hole solution for that boundary profile, giving Q(a). This is a two-variable problem and depends on the profile;
2. a check that the hole's position is a static equilibrium;
3. a check that the outside has no unstable or zero mode of the scalar at that a.

Setting r(Q(a)) = r(x) would then give the curve in the (a, q) plane where the star's throat becomes infinitely long. Point 3 is not automatic. (ARGUED)

One consequence: since Δ = 2 has no such solutions, the singular line drawn in arXiv:1709.07880 for Δ = 2 cannot be an infinite throat of this kind. Something else must happen there, such as the central scalar growing without bound.

## 7. What an expert would find obvious

* The counting, that r is an output, and that ν² ≥ 0 is required. Near-horizon instability of extremal AdS-RN holes, and its suppression for small holes, is standard (Dias and Masachs, arXiv:1610.03496, section 3; opened).
* x_∞: it is the textbook zero-temperature instability of the planar hole. That r diverges there as a square root is one line of algebra once the throat is known to be marginal.
* That a family leaving the stable region sits at ν = 0 with a logarithmic tail, and approaches it as 1/log. This is the usual behaviour at the edge of the AdS2 stability bound.
* The spiral at large φ(0): every star family does this. Gentle, Rangamani and Withers (arXiv:1112.3979; opened in part) map AdS4 soliton branches, their limiting solutions and critical charges in detail for m² = −2.
* That heavy charged matter at charge ≈ mass is extremal dust, so q_W is the large-Δ threshold.

Less obvious, in our view: that Δ = 2 has no solutions; that Δ = 4 and 5 live wholly below q_W; the finite lower edge and its −0.34/Δ approach to q_W; that ν > 0 throats need Δ > 5.893; and the exact dust solution at x² = 9/5. Only a short literature search was done (arXiv, 27 December 2026), so no claim of novelty is made for any of it.

## 8. Left open

* Is there a proof that no solution exists for x ≥ x_∞, or for Δ = 2?
* Why is the dust threshold exactly 9/5?
* Which boundary amplitudes a correspond to these r?

## Code

| file | purpose |
|---|---|
| check_eqs.py | symbolic field equations in both gauges, throat check |
| shootlib.c, shootlib2.c, shoot.py | method A |
| bench.py, cross.py, cross2.py, limit.py | benchmark and method A against B |
| bvp.py | method B |
| cont.py, homot.py, marg.py, marg2.py, full.py | continuation in r, Δ; ν = 0 family; full family and tables |
| zoom.py, line.py, scan2.py | maps and searches |
| dust.py, dust_th.py, large.py, smallr.py, fin.py | Δ → ∞ limits, asymptotics |
| full_rest.txt, smallr.txt, bench_quad.txt | raw output |
