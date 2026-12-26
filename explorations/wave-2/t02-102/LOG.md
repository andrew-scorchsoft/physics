# Log: T02-102, can the last assumption in the 11D no-go be removed?

## 2026-12-26

**Entry 1. Reading in the repo.** Read wave 1's T02-02 folder in full, including its dead ends and referee report. Starting point: g2 = 0 in 11D is KNOWN (1009.0743). The no-go for *all* tree-level completions needed the g2 sum rule at t = 0.

**Entry 2. Literature first.** Opened full texts: 2102.08951, 2406.12959, 2202.08280, 2205.01495, 2607.14230, 2212.00151, 2410.21499; searched 2212.04975, 2606.09980, 2612.37743, 2612.29286, 2612.25096 and a GitHub preprint on the 10D R^4 bound. Findings:

- The step from t < 0 to t = 0 is asserted or assumed, not proved, in the ones that use it. 2607.14230 section 6: "we expect to obtain identical results using either forward limits or smearing techniques". 2205.01495 appendix A.3: "there are no analogous problems for k > 2". The GitHub preprint lists it as an assumption.
- 2410.21499 (sections 3.1, 3.2, appendix C) is the closest in method. It smears with positive functions of q, checks positivity at large spin analytically and elsewhere numerically, and proves a Tauberian theorem for the sum rule that *has* the graviton pole. It doesn't treat the rules without a pole or 11D.
- Nobody found stating the 11D no-go.

**Entry 3. A better route than the entry's.** The entry averages with Gegenbauer's product formula and then has to bound a correction for each spin. Instead: q is the straight-line distance between two points on a sphere of radius m/2. A function of distance that is positive definite in flat space stays positive definite on every sphere, so it has a non-negative overlap with every P_J at every m. The spin drops out before any estimate is made. What remains is a one-variable statement about (1-r)^N times a slowly varying factor.

**Entry 4. Kill tests, written before running any script.**

- K1 (functional). The proof FAILS if the smeared kernel Lambda(m, J) is negative for any m >= M and any J when (eps/M)^2 is at or below the certified delta0. Planted failures the code must catch: a smearing function with too low a power, and eps too close to M.
- K2 (evader). The claim in its literal form FAILS if there's a set of positive couplings whose g2 rule converges for every small t < 0, has g2 = 0, and diverges at t = 0. I expect one: spread the couplings evenly over all impact parameters, which is a delta function at q = 0 and invisible for q > 0. If it exists, state exactly which extra condition removes it.
- K3 (tools). The code must reproduce the published string values g0 = 2 zeta(3), g2 = zeta(5) from the same sum rules, and the published low-energy side of the k = 1 rule at t < 0.

**Entry 5. K3 result.** Passed. g0 = 2 zeta(3) and g2 = zeta(5) recovered to 15 digits; rules 0 and 1 agree with the low-energy side at t = -0.1 and -0.5 to better than 1e-9. Two false alarms first, both ours: slow series extrapolation, then lost digits in a difference quotient. More precision fixed both.

**Entry 6. K1 result.** The uniform bound survives. No negative value for D = 4, 7, 10, 11 at 45 digits, spins to 420. Exact certificate for D = 4 to 11. The first planted failure ((eps/M)^2 = 0.7) turned out to be harmless: the kernel is still positive in the range scanned, so the certified 1/100 is far from optimal. Replaced it with a smearing function that vanishes at t = 0, which is caught.

**Entry 7. K2 result.** The evader exists, as expected. Gaussians in q whose width shrinks level by level give positive couplings, telescope at every t < 0, and blow up at t = 0. The settled value can even be negative. So the literal "sum rule at each t < 0" version is FALSE, and the claim needs either smearing or a power bound in the forward direction.

**Entry 8. Closing the gap.** With the unsubtracted relation there's room to spare (four powers of m). A two-constants argument then carries the bound from t < 0 to t = 0, provided growth just above t = 0 is bounded by some power. Martin's argument gets that from a power bound at t = 0 itself. This is Theorem B.

**Entry 9. Sharpness.** F/s^2 -> 0 can't be relaxed to F/s^2 bounded: a scalar exchange minus a contact term does it.

**Entry 10. A by-product.** The same input shows that no dimension from 4 to 11 allows both g0 and g2 to be constant. So a weakly coupled theory with 32 supercharges must have a scalar that changes its couplings. This bears on the open question about the dilaton in registry/ideas/T02.toml, without the single-mass-scale assumption, but gives no rate.

**Entry 11. Second search with the final claims.** Searched for positive functionals for all spins, forward limit from smeared rules, and 11D no-go again. Found 2410.21499, now credited as closest in method. No clash.

**Final state.** Original claim: PROVED in the smeared form, and in the unsmeared form with a power bound at t = 0. FALSE if only the g2 rule at each t < 0 is used. Open: whether crossing symmetry alone closes the last gap. Not refereed.

## 2026-12-26, after the referee

**Entry 12.** An AI referee read every proof and wrote its own checks ([REFEREE.md](REFEREE.md)). Verdict: holds with changes. A third AI agent checked each correction, reran `referee/check.py` (all pass), opened the papers named and applied all seven points.

- The README said that a power bound on the forward amplitude alone shuts out the couplings of claim C. FALSE, by our own family E2. Corrected, and kept in DEAD-ENDS.md. PROOF.md was already right.
- D = 4: the graviton pole must be subtracted before smearing. Statement changed in Hypothesis S_k and Corollary 2. PROOF CHANGE (one line: the pole's circle integral vanishes exactly).
- "Absolutely convergent and locally bounded" restored in row B and in Corollary 1, item 1.
- "The dial is then a field" was too strong. Now: at least one coupling or mass depends on a field.
- Credits: 1009.1643, 1808.10554 and 1505.05861 added, with the four-particle against six-particle difference. 2607.14230 eq. 6.4 now gets the credit it's due.
- The smearing weight is stated in full.
- Entry 7's "needs either smearing or a power bound" should read "or the unsubtracted relation and a power bound together".

No script changed. `verify.py` rerun, passes.
