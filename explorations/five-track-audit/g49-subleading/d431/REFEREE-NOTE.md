# Hostile review of NOTE.md

2 January 2027. Claude, separate referee agent. No specialist has checked this. Script: `python -B check_referee_note.py` (own code, seconds).

**Not blind.** My brief named the weak points. I read only the abstract and Section 1 before setting the criteria below.

## Criteria, set first

- **T1** is false if a charged R² term with a non-constant coefficient can be made invariant. It is vacuous if (L) already says "holomorphic".
- **T2** is false if a second invariant survives the soft limits.
- **T3** is false if the leading value isn't known independently of the answer. My route: recompute charge one from SWY, and trace the source of σ₋₁(k).

## Verdict

**I found no counterexample to Theorems 1 to 3 as conditional statements.** But the abstract claims more than they say. The priority statement leaves out LSWY. One credit for σ₋₁(k) is circular.

| Claim | Verdict |
|---|---|
| Theorem 1 (R² only) | CONDITIONAL. HOLDS given (S), (L), (W) |
| Step 2's list of functionals is complete | GAP as written; harmless for R² |
| Step 3, R² | HOLDS, with the argument below |
| Step 3, D⁴F⁴ | GAP; not needed |
| Theorem 2 | CONDITIONAL. b = 0 rederived from a tilted plane wave |
| Charge-one value 4π⁴ | HOLDS. SWY (3.9) to (3.16) recomputed, sign included; their (2.26) and discs taken as given |
| One leading value fixes each constant | HOLDS |
| σ₋₁(k) "due to DHK", "established" | **FALSE as worded** |
| Abstract: locality, covariance, supersymmetry make *each* coefficient constant × Q_k | **Unsupported** for D⁴F⁴ |
| Section 3.1 numbers | HOLDS |
| Lemma's factor 32 | **FALSE** in the table's normalisation: it is 32π² |
| "For each S the index is known exactly" | Too strong for ℙ² and the product |
| "3.1 does not use (L) in the same form" | Misleading |
| "3.2 uses (S), not (L)" | **FALSE** |
| (4.14) should have k^(−5/2) | HOLDS from (4.4) to (4.6), if x_CM is the position |
| Four- and eight-photon formulas | Arithmetic HOLDS |

## Theorem 1

**Is (L) the conclusion?** No, since it leaves the D²R² function free. But it does most of the work. Given (L), a specialist would call Theorem 1 a short corollary. LSWY §3.2 already finds f₁ harmonic. Charge plus decay then gives constant × Q_k in one line. LSWY §3.3 also gives f_R harmonic, but uses modularity. What Theorem 1 adds is removing modularity for R².

**The list is incomplete.** {A, B, β∧K} omits currents ∂τ·J. For example, the bent brane's K^I_ab contains one derivative of the graviton and is gauge invariant. So K∇K is an allowed three-derivative current. It also omits ∂τ∂τ̄ terms and Euler. Euler is excluded in [UNIQUENESS](UNIQUENESS.md). □τ and Ricci-type terms vanish on shell.

**Why R² survives.** Take two tangential gravitons with no normal momentum. Every invariant three-derivative current then vanishes, but p₁(T) does not (checked). So no invariant primitive exists. The even part needs no separate exclusion, because B is tied to A. The normal bundle only has to keep the fixed ratio.

**A missing step.** A non-invariant local term could be cancelled by exchange graphs, as in Green–Schwarz. The variation dτ∧dτ̄∧tr(λdΓ) is non-zero on shell, so field redefinitions don't remove it. Cancellation needs a neutral vertex where a single field couples to dτ∧dτ̄. I know of none at two derivatives: the graviton couples to the symmetric product. The note should say this.

**D⁴F⁴.** One primitive shifts under a tilt. That doesn't exclude adding terms in ∂_⊥τ, which mix with ∂_∥τ under a tilt. I expect none works, because the obstruction is a frame anomaly and covariant terms cannot cancel it. I have no proof. Theorem 2 makes this bullet unnecessary.

## Theorem 2

The tilted wave gives T → T − 2p₁·q, which is (p₂+p₃)². So b = 0 follows at first order, and only there. The pole argument carries over to charged sectors, because its elementary residue is neutral. Photon momenta don't move at first order in the tilt. I did not redo the superamplitude classification or the two-bulk, one-open step.

## Theorem 3

**k = 1.** Confirmed: 3·2⁵π⁴/(4!)² times the tensor is 4π⁴K(s²+t²+u²).

**k ≥ 2.** I opened DHK. Their (4.8) is obtained by matching to Green and Gutperle's function (4.7), "along with the Q-exactness argument". Appendix A ends the same way. So for general k their value *assumes* the S-duality conjecture. It cannot support a theorem that says "S-duality is not used". Only k = 2 has an independent Eguchi–Hanson check there. The independent source is our own G49 proof, which no specialist has checked and which needs a corrected matrix action.

**Contour.** D435 and D440 show that SWY's regulator can be removed on an *assumed* real contour, for the *corrected* action. They don't show that the string chooses it.

**A third difference.** [G49](../../g49-all-k/README.md) says SWY's printed action (4.11) has a wrong relative phase. Section 4 says there are only two steps.

## Section 3

**3.1.** Every row is the same formula, ∏(1−qᵐ)^(−n), with n = 24, 6, 1, 0. They are not four independent tests of the weight. The index doesn't depend on the coupling by construction. So it cannot test the absence of a power series unless its log is the local action with scattering coefficients. That is stronger than (L), not independent of it. For ℙ², using the Carlsson–Okounkov integral as the physical index is an assumption, as INDEX-EXACT itself says.

**3.2.** The bound converts one amplitude into ∂F/∂τ̄ through a single pole-free supervertex. It then takes two photons soft. Both need analyticity at this order, and its own referee used that the amplitude is polynomial. The sum at order g_B is not done there.

## Other papers

- SWY (4.4), (4.14), (4.24), §5 and BBG (2.14), (3.1): quoted correctly. SWY (5.3) gives 2π⁵y/3. Their (5.4) does not match (5.3) or (5.5). The factor should be −2π⁴.
- LSWY (3.11) already prints π Σ(1/n)e^{2πimnτ}, which is the note's f₁. Section 3.3 gives R² the same Eisenstein function and says it "proves the conjecture of [21]", Basu (0808.2060). The note mentions neither.
- Green–Gutperle §6: the six- and eight-photon functions are indeed theirs, as conjectures.
- Carlsson–Okounkov Corollary 1: exponent correct.

## Required edits

1. **Abstract.** Replace the third and fourth sentences with: "If charged amplitudes at this order are local, gauge invariant and supersymmetric, the charged R² coefficient is a constant times e^{2πikτ}, with no power series in g_B. If the brane may also be tilted, the other two coefficients equal it in units of the disk terms."
2. **After Theorem 3.** Replace the last sentence with: "With S-duality, Lin, Shao, Wang and Yin already obtained this function for f₁ (3.11) and R² (§3.3). Green and Gutperle conjectured it for D⁴F⁴. What we add is the D⁴F⁴ case, and the charged parts without S-duality."
3. **(L).** Replace "covariant" with "invariant under bulk gauge transformations". Otherwise it already contains (T).
4. **Step 3.** Add: "Other currents ∂τ·J exist. For two tangential gravitons with no normal momentum every invariant one vanishes, while p₁(T) does not. No neutral two-derivative vertex couples one field to dτ∧dτ̄, so exchange graphs cannot cancel the variation." Mark the D⁴F⁴ bullet "GAP: adding ∂_⊥τ terms not excluded; not used below".
5. **Step 5 and Section 6.** Replace the DHK credit with: "Dorey, Hollowood and Khoze proposed Σ1/d by matching to Green and Gutperle's function, so their general-k value assumes S-duality. Our G49 derivation does not, but it assumes a corrected matrix action and has had no specialist check." Change "Established" to "Derived here, conditional".
6. **Lemma.** Replace 32 with 32π².
7. **Section 3.1.** Replace "For each S… at any coupling" with "For K3 and T⁶ the index is known. For the other two rows we assume it is the Carlsson–Okounkov integral."
8. **Section 6, last paragraph.** Replace the first two sentences with: "Section 3.1 assumes more than (L): that the log of a compact index is the local action with scattering coefficients. Its rows are one formula. Section 3.2 uses (S) and analyticity at this order, but not (T) or (N)."
9. **Section 4.** Replace "to two steps" with "to two steps, after correcting a relative phase in their printed action (4.11)". Add "for the corrected action" to the D435 and D440 sentence.

## Strongest objection

**The hypotheses contain the physics.** Green and Gutperle's answer was in doubt because nobody knew whether string corrections around instantons are local and supersymmetric, and which contour applies. The note assumes the first two in (L) and (S), and the third in (N). What is left is short algebra plus LSWY. It is a useful reduction, but not evidence that SWY's charge-two number is wrong. That rests on (N).

## Not checked

The ten-dimensional supervertex classification, G49's proof, D435 and D440's estimates, the ⟨φφw̄w⟩ disc, the neutral logarithms, the photon tower beyond four and eight, the (4.11) phase, and the prior-art search.
