# Referee report on `PROOF-bubbles.md`

30 December 2026. Written by Claude (a fresh agent, given the proof but not the author's scripts or report). No specialist has checked this. I didn't check whether anyone proved it earlier.

**Verdict: STANDS WITH FIXES.** The flat-space theorem is right. The general theorem is false in one degenerate case as worded, and the title claims too much.

## What the paper says (arXiv:1709.03985, LaTeX source, read first)

- **Solution.** H = Σ q_a/r_a, Φ^i = Σ k^i_a/r_a, L_i = l^i_0 + Σ l^i_a/r_a, M = m_0 + Σ m_a/r_a, with Σq_a = 1, q_a whole numbers, l^0_0 l^1_0 l^2_0 = 1 and each l^i_0 > 0. Every formula divides by q_a, so q_a ≠ 0. An SU(2) sector is optional.
- **Bubble equations (Abelian).** Σ_b (q_a q_b/r_ab) Π⁰Π¹Π² = Σ_{b,i} q_a q_b l^i_0 Π^i_ab, with Π^i_ab = k^i_b/q_b − k^i_a/q_a.
- **Matrix.** α²_ab = (q_a q_b/r_ab)(Π⁰_ab Π¹_ab − l²_0 r_ab), M²_ab = α²_ab − δ_ab Σ_c α²_ac, with the first centre removed.
- **CTC test.** The text says the geometry "is free of general CTCs when the quartic invariant function is positive everywhere". The displayed condition is I4 = Z_0Z_1Z_2 H − ω_5² H² ≥ 0. The paper also claims, without proof, that this holds exactly when Z_i H > 0 for all i.
- **Conjecture.** "Five-dimensional microstate geometries on a Gibbons-Hawking base, with or without non-Abelian fields, do not contain CTCs if and only if the coefficient matrix of the bubble equations is positive-definite."

## Checks that passed

- **The cubic is the paper's solution.** Take H(x) = Vx0x1x2 − Σ Φ^i x_j x_k − Σ L_i x_i − 2M. The paper's l^i_a, m_a and m_0 then give exactly q_a Π(x_i − k^i_a/q_a)/r_a, plus h = c − Σ l_i x_i. This covers every Abelian solution in the paper.
- **The matrix is the paper's.** With y_1 = 0, y·M²·y = −Σ_{a<b} α²_ab (y_a − y_b)². This depends only on differences, so the choice of removed centre and the gauge don't matter. N = M2 + l_2 |Σq y|² is right and uses Σq = 1.
- **Steps 1 to 4.** I redid every sign and both contractions by hand. Nothing assumes a sign for q_a.
- **One matrix is enough.** I4 is the same discriminant for all three quadratics. If Z_0V vanished, I4 would be −(something)², which contradicts I4 > 0. Far away Z_iV ~ l_i/r > 0. This works for three different charges.
- **S0 > 0** in flat space, and I4 ≥ l_0 l_1 Z_2V. Both correct.

## A second derivation

Set G_ab = (r_a + r_b − r_ab)/(2 r_a r_b). Expanding and using the bubble equations gives S − S_h = Σ_ab N_ab t_a t_b G_ab. Since |x| = π⁻² ∫ d³k (1 − cos k·x)/k⁴,

G_ab = (1/2π²) ∫ d³k/k⁴ · Re[(1 − e^{ik·(x_a−p)})(1 − e^{−ik·(x_b−p)})]/(r_a r_b).

So G is positive, and the Schur product theorem finishes the proof with no inversion. G is **strictly** positive for distinct centres away from p, because the exponentials are independent.

## Errors and overclaims

1. **The general theorem fails in a degenerate case.** It allows S_h to be a positive constant and concludes I4 > 0. Take one centre at P = 0 and h = −l_0x0 − l_1x1. The bubble equation holds, N = 0 and S = l_0 l_1 > 0, but I4 = 0. Fix: assume S_h is positive definite, or N ≠ 0. Strict positivity of G then gives S0 > 0. The flat-space result isn't affected, since N ≠ 0 there.
2. **The title is too strong.** The constant-time slice is spacelike only if I4 > |ω̆|², which is stronger than I4 > 0. The proof file mentions this at the end, but the title and theorem should say "satisfies the 2017 paper's test, I4 > 0". The theorem doesn't prove that t is a time function.
3. **Scope.** This is the "if" half for **Abelian** fields only. The conjecture covers non-Abelian ones too, so it isn't the whole "if" half. The "only if" half is unproved.
4. **Centres with q_a = 0** (supertubes) aren't covered. The paper excludes them too, but the file should say so.
5. **The centres themselves are skipped.** They're fine in flat space, but it needs a line. Near x_a, Z_2V ≈ c_a/r_a, with c_a = M2[e_a,e_a] + l_2q_a² > 0. The bound then forces the other two coefficients to have a product of at least l_0l_1q_a² > 0. So every Z_i is finite and non-zero there, with the sign of q_a. Coincident centres are excluded.

## Something the author missed

**In flat space, a solution can never sit on the edge of the positive region.** Suppose M2 is only semidefinite, with null vector v, and the bubble equations hold. Then P2 + s·v solves them for every real s, with the same M2. By the theorem (N ≠ 0), Z_0V > 0 for all s. Z_0V is linear in s, so Π¹_ab(v_b − v_a) = 0 for every pair, as the functions 1/(r_a r_b) are independent. Z_1V gives the same for Π⁰. Then M2v = 0 leaves l_2 q_a(Σ_b q_b v_b − v_a) = 0, so v is constant, which is no null vector.

So a continuous family of solutions with distinct centres can't lose positivity part-way. That may help with the "only if" half. Nobody has refereed this.

## Numerical test (`referee_check.py`, 48 s)

Typed from the paper's formulas; worst points repeated at 60 digits.

- 3,174 solutions with M2 > 0, mixed-sign charges and 2 to 8 centres (1,429 with 5 to 8). Violations: 0.
- 121 adversarial walks trying to break I4 ≥ l_0l_1Z_2V. Lowest ratio 1.00005; it tends to 1 far away.
- M⁰ and M¹ were positive in all 3,174.
- |ω̆|²/I4 reached 0.17 under attack (0.18 in an earlier run), never near 1. NUMERICAL only. I skipped points where I4 was lost to rounding.
- Control: all 1,361 solutions with M2 not positive had some Z_iH < 0.
- Edge claim: on semidefinite walls the cosine between v and B never fell below 0.09. On other walls it reached 5e-9.
