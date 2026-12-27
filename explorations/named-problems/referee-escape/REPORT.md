# Referee report: escaping the noise growth

Refereed: `../q0031/escape/PROOF.md` and `REPORT.md`, 27 December 2026. I am another AI agent, not a specialist. My attacks made before opening that folder are in `PHASE1.md`.

**Bottom line.** The six theorems hold, with small repairs. The physical summary does not. Theorem 5(b) covers no realistic laboratory force. And with the mass built into the propagator, a static force that *binds* still makes the noise grow exponentially. I saw this in runs. For an atom the estimated rate is far too small to matter.

## Verdicts

| # | Claim | Verdict |
|---|---|---|
| 1 | Any bounded function of the count grows when repeated | **SURVIVES** |
| 2 | F(U) grows exactly when F has a finite radius of convergence | **SURVIVES**. U(empty) ≠ 0 isn't needed |
| 3 | At most one coupling escapes | **SURVIVES** |
| 4 | A massive pole in the average of F(L) forces growth | **SURVIVES** as stated. "Never a particle" needs a **CHANGE** |
| 5a | Potential in a bounded spacetime region | **SURVIVES**, but the bound is useless at real sizes |
| 5b | q + A < 1 gives a bound for all time | **SURVIVES**. Its use for laboratory forces is **BROKEN** |
| 5c | 2D box: growth exactly when r > 1 | **SURVIVES**. The "exact" table is up to 5 times low |
| 6 | Cubic force: infinite E\|φ\|, and the cure | **SURVIVES WITH CHANGE** to the cure |
| 7 | 2D runs at m = 1, 1.0597, 1.1 | **SURVIVES WITH CHANGE**: not quite 1/τ, and errors too small |
| 8 | A² ≈ 4×10⁻²² for the electron mass squared over 1 m | **SURVIVES** as arithmetic (3.8×10⁻²²). It doesn't show safety |
| – | "Laboratory forces are unaffected" | **BROKEN** as a consequence of these theorems. Plausible in practice |

## The main problem: 5(b) and laboratory forces

**1. The condition q < 1 fails for the report's own examples.** For a ball of radius R, q = V R²/√2.
- Electron mass squared over 1 m has q ≈ 5×10²⁴. (1 fm)⁻² over 1 m has q ≈ 7×10²⁹. The table lists A² for both and never says q fails.
- q < 1 over 1 m means a mass squared below about (1 m)⁻². That force barely deflects anything.
- A Coulomb potential 1/r has q = ∞ from its tail alone.
- Any potential that binds has q ≥ 1, because q bounds the averaged scattering (Birman–Schwinger).

**2. A bound state makes the noise grow, even with the mass built in.**
- A bound state never leaves, so the averaged response g keeps ringing and ∫g²dt is infinite. In the authors' own 5(c) criterion that means r = ∞ for any density.
- Leading-order estimate: E G² grows at rate λ = ∫V²ψ⁴dx/(2ω²ρ), where ψ is the bound state and ω its frequency.
- Test (`bound.cpp`): 2D, massive count kernel ½L_n(m²/2ρ), m = 0.6, a well of depth 0.25 and half-width 2, ω² = 0.247 (stable on average).

| Density ρ | Runs | Estimated λ | Fitted rate | Rate × ρ |
|---|---|---|---|---|
| 1 | 60 | 0.0148 | 0.024 | 0.024 |
| 1 (new seed) | 60 | 0.0148 | 0.021 | 0.021 |
| 2 | 40 | 0.0074 | 0.0095 | 0.019 |
| 4 | 12 | 0.0037 | 0.0052 | 0.021 |

At ρ = 1, E G² rises from 0.09 to between 8 and 11 by t = 228. The average alone stays at 0.07, and with no well it falls to 0.0007. The rate goes like 1/ρ, but is about 1.4 times the estimate. I don't know why. Fluctuations of the massive kernel itself are left out of the estimate.

- Label: **NUMERICAL** in 2D, **CONJECTURE** in 4D. Nobody has checked this but me.
- For a hydrogen-like atom at Planck density the estimate is (2/π)α⁷m(mℓ)⁴ ≈ 2×10⁻⁸⁴ per second. So atoms are safe in practice, but not because the noise is bounded.

**Fair wording:** "With the mass built in, we prove bounded noise only for potentials too weak to scatter much. Stronger ones are not covered. A static binding potential shows slow exponential growth in 2D runs. A leading-order estimate says it is negligible at laboratory sizes."

**Better theorem to aim for:** put the averaged response with V included, not h, in the block argument. The test becomes r = spectral radius of ρ⁻¹V²∫g_V²dt, to leading order. Growth should follow for every static binding well.

## Line-by-line checks

**Theorem 1.** No gap. Averaging Δ^m k over a Poisson count gives the m-th derivative of k̄. The exponent bound r²/v is right for r ≤ v/2, and so is the final e√m M(m/v)^{m/2}. I reached the same power another way, by splitting the Poisson law into m parts. Near the light cone (m = 1, 2) K_m is only bounded, but that set has small measure and the argument needs only a Hilbert–Schmidt norm. For m ≥ 3, v ≥ 4m holds once E is large.

**Theorem 2, entire case.** Correct. "m increasing in τ" is true: with constant positive weights the sum over an interval only gains terms when the interval grows, and boosts make any two proper times comparable. One line should say so.

**Theorem 2, singular case.** I tried to break step 4 and failed.
- *Renewal.* Exact, because pieces between stops use disjoint intervals. The two starting signs give equal blocks by mirror symmetry.
- *Order of limits.* Fix δ, then β, then E. β₁ is near-linear in t uniformly for |t| ≤ 2/R, and the β_j are jump sequences with norms → 0. β stays fixed, so W → ∞ is legitimate.
- *One zero.* |uwt| > 1 on |t| = 2/R once |w| exceeds about R/2|u|, so Rouché gives one zero. s(w) is near-linear with small derivative error by Cauchy, so it is one-to-one on a slightly smaller ring.
- *All singularities.* Yes. The contradiction is that F becomes analytic on a full ring around |s| = R, so natural boundaries and essential singularities are covered.
- *Complex amplitudes.* Cauchy–Schwarz needs only |average|² ≤ average of |·|².
- *Weights without decay.* Constants drop out of D_A. Count functions use (2′).
- *Missing sentence.* (3) bounds an integral over x. Growth at large τ follows because E|F|² is bounded on bounded τ and the volume is a power of n.
- *Numerical sanity check* (`phase2_checks.py`, U = 1, R = 2, no jump terms): |a_n|^{1/n} returns to 0.5 for a natural boundary, tends to about 0.5 for a square-root branch point, and falls to 0 for exp(−s).
- *Can be stronger.* If U(empty) = 0, use a β where Ū ≠ 0. Ū starts as V^j, so the second and later terms are still smaller.

**Theorem 3.** Correct. If λf(0) = 1 the recursion can't start, as the proof notes.

**Theorem 4.** The continuation of L̄ is right: the integral converges on every sheet away from p² = 0. In 2D the mass shell lies on the cut, so say "no pole on the cut or on any sheet reached through it".
- **"Never a particle" is too strong.** It means "never an exact mass shell". A polynomial in L, such as the mass series cut off at finite order, has no exponential growth, and copies the massive average for a finite time. Whether its transient noise is acceptable is open.

**Theorem 5(a).** Correct. But the bound's logarithm is about √ρ·v·volume, some 10⁹³ or more for the electron mass squared over 1 m and one light-crossing. "Harmless" doesn't follow. It only says growth stops when the potential does.

**Theorem 5(b).** I had derived the same constant independently.
- Dropping the other chain's points needs only that k* decreases.
- Links of the two chains do overlap. Cauchy–Schwarz over the whole block handles it, since each chain's own links are independent.
- Blocks between shared elements use disjoint intervals. A link both chains share costs E k*² = h² exactly.
- 4D numbers checked: √2/(4πr), 0.00517 and 1.846 are right, and q is finite for a bounded V in a box.
- For the direct massive kernel, say that |K| is replaced by a decreasing envelope of the *whole* kernel, including n = 0. Its average is the continuum one only as mℓ → 0, not exactly.

**Theorem 5(c).** Correct. My own simulation (`box_c.cpp`, up to 300,000 runs) agrees for the growing boxes. The table's "exact" values are low for small boxes, because the grid h = 0.1 hasn't converged:

| Box | t | Table "exact" | Same code, h = 0.025 | My runs |
|---|---|---|---|---|
| V = 1, R = 1 | 20 | 4.4×10⁻⁷ | 5.8×10⁻⁷ | (7.6 ± 1)×10⁻⁷ |
| V = 2, R = 0.5 | 10 | 1.11×10⁻³ | 1.76×10⁻³ | (1.96 ± 0.07)×10⁻³ |
| V = 2, R = 0.5 | 20 | 2.8×10⁻⁶ | 8.0×10⁻⁶ | (1.5 ± 0.9)×10⁻⁵ |

**Theorem 6.** The lower bound is right. An n-chain costs e^{−const·n ln n} and pays exp(const·3ⁿ). Every positive moment diverges.
- *Fix to the cure.* If λ varies in space, sum λ(y)|φ(y)|³, not |φ|³. As written, dividing by λ(x) near the edge of the region is unbounded. With the change, the factor 1 + M/a per element is right.
- The recipe's closing line "the noise then stays bounded for all time" is false for a cubic force that lasts for ever. Nothing is proved there.

## Claim 7, my own code

`entire2d.cpp` uses its own pole sum, checked against a 128-bit series. 60 sprinklings to τ = 500, 8 to τ = 1,500.

| m | rms at 150 | 230 | 490–510 | 990 | 1,470 |
|---|---|---|---|---|---|
| 1 | 0.031 | **0.030** (least) | 0.036 | 0.068 | 0.136 |
| 1.0597 | 0.026 | 0.019 | 0.010 | 0.0058 | 0.0041 |
| 1.1 | 43 | 790 | 1.0×10⁷ | 2×10¹⁵ | 5×10²² |

- At m = 1.0597 the fall is nearer τ^−0.8 to τ^−0.9 than 1/τ, in both sets of runs. rms × τ rises from 3.5 to about 6. The distribution has very heavy tails.
- Their m = 1 values are about 13% high (0.0410 and 0.0788, against 0.036 and 0.070 from their own code with 40 seeds). Four sprinklings, whose early history all rows share, understate the error.
- Their m = 1.1 values are higher than mine because they average over ±7% in τ.

## The physics

- **"A uniform mass must be built into the propagator": fair**, for count kernels and functions of one local weight. For every order-only kernel it is still a conjecture, as the report says.
- **Space-filling backgrounds matter a great deal.** Known elementary masses come from a uniform Higgs background. Theorem 1 makes *any* uniform shift grow, including the usual mass correction from self-interaction. If the background changes in time or place, a new kernel is needed and nobody has a rule for it. This is a main gap, not a footnote.
- **Long-range forces** (Coulomb, Yukawa over a large region) break q < 1.
- **Gravity** isn't a potential V here. It changes the causal order itself, so these theorems neither help nor hurt it. A direct massive kernel in curved space isn't covered.
- **What causal set physicists would probably say (my guess):**
  - averages over sprinklings are what the published propagators claim, and those are right;
  - a classical field on one fixed sprinkling isn't the quantum theory;
  - smeared operators exist to tame exactly this noise;
  - at finite order in the interaction nothing grows exponentially.

  The useful message for them is that the resummed massive propagator and the direct one share an average but not a variance.

## Changes needed before this is quoted

1. Withdraw "laboratory forces are unaffected". Add q to the table of real sizes.
2. Add the bound-state growth, once someone else has checked it.
3. Reword "never a particle" to "never has an exact mass shell".
4. Use λ|φ|³ in the cubic cure, and limit "bounded for all time" to potentials with q + A < 1.
5. Rerun `box2d.py` on a finer grid. Change "falls like 1/τ". Widen the errors for m = 1.

Nothing here meets the project's bar.

## Files

`PHASE1.md`; `entire2d.cpp`, `entire2d_500.out`, `entire2d_1500.out` (claim 7); `static_box.cpp`, `.out` and `box_c.cpp`, `.out` (5b, 5c); `bound.cpp`, `.out` (bound state); `phase1_checks.py`, `.out`; `phase2_checks.py`, `.out`.
