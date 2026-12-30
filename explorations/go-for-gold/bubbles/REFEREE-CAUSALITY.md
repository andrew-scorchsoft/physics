# Referee report on `CAUSALITY.md`

30 December 2026. Written by Claude (a fresh agent told to break it). Not blind: I read the proof first. No specialist has checked it, and I didn't search for earlier work.

**Verdict: STANDS WITH FIXES.** The inequality is right. It needs three fixes. The same argument also gives a stronger bound.

## Normalisation (sources opened)

- hep-th/0701216 and 1305.0957 (eq. 6.39) both say t is a time function if and only if −g^{tt} = (ZV)⁻¹(𝒬 − ω²) > 0, with Z³ = Z_0Z_1Z_2 and 𝒬 = Z³V − μ²V². So I4 = 𝒬.
- I redid this by hand. g^{tt} = −Z² + |k|²/Z, and |k|² = Vμ² + |ω|²/V in the base metric. The fibre part μ is included.
- Their equation is ∇×ω = V∇M − M∇V + ½(K∇L − L∇K), with m_a = k⁰k¹k²/2q². This gives ½q_aq_bΠ⁰Π¹Π² for each pair.
- That equals the formula in `CAUSALITY.md`, so no factor of 2 is lost. 1709.03985 has the same I4 and M2.

## Checks that passed

- **Lemma.** The Gram kernel is Σ c_a†v(a)†v(b)c_b = |Σv(b)c_b|², in the right order. The Schur product is fine. a = b = 0 makes 1/P infinite, but inverted centres are never at 0.
- **Step 3.** With the inner product antilinear in the first slot, Im(t̄_a t_b) = +ηΠ2_ab. The cross term in |y_a − y_b|² is then +2ηΠ2_ab Im K_ab, and W_ab = −q_aq_bΠ⁰Π¹/r_ab gives −2η n·ω. The η² terms are N[z,z] = S0.
- **Step 5.** Correct. On an axis through all the centres, ω = 0.
- **Assumptions.** It uses Σq = 1, l_I > 0, q_a ≠ 0, distinct centres and M2 > 0. It doesn't use whole-number q or l_0l_1l_2 = 1. Z_IV > 0 is derived, not assumed.

## Fixes needed

1. **"By symmetry the same floor holds with the other two pairings" isn't proved.** Those floors need M0 > 0 or M1 > 0, and the hypothesis is only M2 > 0. I found no exception in about 27,000 solutions, so call it NUMERICAL. Theorem 2 of `EXTEND.md` would imply it, if that survives its own referee. The main theorem doesn't need it.
2. **Warner's "there are no theorems" is about something else.** He starts from the bubble equations and Z_IV > 0. This theorem starts from M2 > 0, so it answers him only if Z_IV > 0 implies M2 > 0. That isn't shown here.
3. **"Stably causal there" leaves out the centres.** Add the argument below.

## The whole 5D space

- **At V = 0.** Each Z_IV is finite and positive, and so is ZV. The metric is smooth there, and −g^{tt} ≥ l_0l_1Z_2V/(ZV) > 0.
- **At a centre.** I4 ≤ V Z_0Z_1Z_2, so the bound gives Z_0Z_1 ≥ l_0l_1 wherever V ≠ 0, and at the centres by continuity. Also Z_2 = N_aa/q_a ≠ 0 there. The bubble equations give μ = 0, and ω stays bounded. So −g^{tt} → Z² > 0.
- **Smoothness.** This is a smooth point if |q_a| = 1. Otherwise it's an orbifold point, and the argument holds on the cover.
- **At infinity.** −g^{tt} → (l_0l_1l_2)^{2/3} = 1.

So **stable causality does follow for the complete space**. It only needs −g^{tt} > 0 at each point, so I4 − |ω|² needn't be bounded below. In fact it tends to 0 at infinity.

Global hyperbolicity also holds. Nothing depends on t, and the slices are complete with one flat end. So causal curves have bounded dx/dt, and each endless one crosses every slice.

If M0 and M1 are also positive, multiplying the three floors gives **−g^{tt} ≥ 1**.

## The constant 1 isn't sharp

Put a constant c in front of the imaginary part of the kernel. **For c ≥ 0, the matrix kernel is positive exactly when c ≤ 9/8.** I checked the steps by computer, but **this part hasn't been refereed**.

*Proof.*
1. Let F = |a−b| − (|a|+|b|) log P and L = −i a×∇_a. Then iσ·(a×b)/P = (σ·L)F. Also |a|³Δ_a(F/|a|) = |b| − |a−b|.
2. Divided by √(|a||b|), the kernel is unchanged by rotations and scaling. So it splits into channels, with angular momentum l and scaling frequency k.
3. For l ≥ 1, step 1 says |a−b|_l = λF_l, where λ = (l+½)² + k². The real part is R_l = −½|a−b|_l = −½λF_l > 0.
4. σ·L is l or −(l+1), so the eigenvalues are R_l(1 − 2cl/λ) and R_l(1 + 2c(l+1)/λ). For l = 0 only the positive real part is left.
5. The smallest λ/2l is 9/8, at l = 1, k = 0. ∎

Step 3 of the proof then gives the stronger result:

**I4 − (81/64)|ω|² ≥ l_0 l_1 Z_2V, so |ω|²/I4 < 64/81 ≈ 0.79 everywhere.**

So |ω|² never gets close to I4, even in a deep throat. The proof only needs one direction n, and for that weaker kernel the best constant lies between 9/8 and about 1.137 (NUMERICAL).

## Numerical attack (`referee_causality.py`, 54 s)

| Test | Result |
| --- | --- |
| Full 5×5 metric inverted at 40 digits, 40 solutions | −g^{tt}ZV = I4 − \|ω\|² to 3e-38 |
| ω against Bena–Warner's ω_ij, and the curl equation | 4e-40 and 5e-24 |
| Channel formula λ/2l, and the identity in step 1 | 6e-11 and 1e-15 |
| About 11,000 solutions (the count varies with speed), 2 to 8 centres: near-collinear, near-coincident, hierarchical, near the wall det M2 = 0 | no violation, even of the 81/64 version |
| Longer hill climbs with 3 to 5 centres (three seeds, 15,850 solutions) | no violation |

- **Largest |ω|²/I4: 0.2136**, for three centres with charges (1, 1, −1). I confirmed it from Bena–Warner's own formula for 𝒬. The true maximum may be higher.
- With two centres the climbs stop at 0.1111, apparently 1/9. Replace the "0.11" in `CAUSALITY.md`.
- I4 − |ω|² tends to the floor l_0l_1Z_2V far away, so that constant is sharp.

## What stays open

- The largest possible |ω|²/I4, between 0.214 and 0.790.
- Whether Z_IV > 0 alone gives M2 > 0. That's what Warner's remark needs.
