# Does the escaping term survive connected subtraction?

**Answer within the projected H1 test.** It depends on how the regulator treats the eight common fermions. With an unlifted common chiral mode the logarithm leaves both shifts of [PHASES](PHASES.md) intact. If the same lift acts on every chiral generator, including the common one, the logarithm cancels both shifts. For this cancellation we transport the two degree-four waves to their own blocks and form the logarithm **before** stripping the common modes. This provides a check on any proposed physical identification of the regulator.

We use [RAMOND](RAMOND.md) §§2–5 at fixed k and C, including its orientation, real cycle, shell estimates and corrected H1 couplings. We calculate only the translation terms of the one-point probes there and in [PHASES](PHASES.md). This is a model of two subtraction prescriptions. It supplies no physical mass for the neutral trace modes. In particular, the spectator construction in [Sen](https://arxiv.org/pdf/2104.11109) pp. 24–26 sets its separation regulator to zero before returning to the interacting same-stack states.

## 1. A precise labelled functional

Write t=√h, B=ε₂⊗D with D symmetric, c=Pf B=det D. Use ρ for the ratio of common to relative chiral mass. Keep the bosonic regulator identical in both calculations. Restore the four positions and eight chiral modes on the trace-orthonormal generator 1_k/√k. Denote their coordinates in (4.12) units of [SWY v1](https://arxiv.org/pdf/2602.21281v1) by a₀ and θ₀. Put X₀=t a₀ and u₀=√(2t) θ₀. Our centre measure is

    d⁴a₀ d⁸θ₀ exp(−t²|a₀|²−ρt θ₀ᵀBθ₀)/(16π²)
      = d⁴X₀ d⁸u₀ exp(−|X₀|²−ρ u₀ᵀBu₀/2)/π².                         (1)

Indeed the odd Jacobian is (2t)⁴ and the even one is t⁻⁴. This is the 16π² per relative centre in RAMOND §4. The unsourced integral of (1) is ρ⁴c. Its normalisation is important in a logarithm. With N_k from RAMOND, 16π² N_k = Vol U(k) B₀^(k²) (2⁶π²)^k. The last factor is multiplicative in the charge.

One can check this normalisation before splitting off any modes. Put N=k². For the local positive auxiliary convention of [D307](../../g49-physical-action/d307/MEASURE-AUDIT.md), multiply the magnitudes in SWY (4.4–5), (4.8) by the (4.12) Jacobians on **all** N generators. Suppressing the classical fugacity gives

    2^(−12N) π^(−9N/2) C^(−7N/2) · 4^(−N) / Vol U(k)
      × 2^(−6k) π^(−2k) · 2^(9N) (2/C)^(2N) C^(4N)
      = 1 / (16π² N_k).

The last three factors on the second line are from χ, a and the chiral Berezin measure respectively. For this test the common position is Euclidean too. Counting the same rotation Jacobian on that last time component gives i^N(−i)^N=1, whereas leaving it external as in SWY (4.14) retains an i. We use one Euclidean convention across all products in the logarithm. The local arithmetic does not justify a change of the global time contour.

Define

    A = t a + X₀ 1_k/√k,               Θ = √(2t) θ + u₀ 1_k/√k.

Rescale parallel momenta in the phases as p_i=t P_i. Strip the external wave factors and keep the spin tensors fixed when differentiating phases. Each test leg is

    O_i = Tr[ M_i Φ_i(Θ) exp(iβ P_i·A) ],      β²=π²α′/C.

For a photon use M_i=v_i^c W^c for its converted dotted wave. For a tangent spin-two graviton use M_i=1_k. A plus photon has Φ_i=1. For the two other legs, either two minus photons or two gravitons, use degree-four polynomials spanned by

    Φ_l(u) = ∏_{A=1}^4 (l^α u_{αA}).

Here l is an undotted spinor. For matrices use the fully alternating flavour contraction with ε^{ABCD}/4! in the indicated order. It agrees with the product on scalar odd entries. The symmetric rank-four spin tensor is spanned by fourth powers, so this tests the spin-two projection by linearity. This is the common-orbit part of the sources in [D371](../d371/CENTRE.md) and [D375](../d375/TRANSFER.md). The chosen ordering provides a definite polynomial through two powers of momentum. The calculation only uses its central restriction on escaping blocks. Inverting SWY (2.11), (4.12) on a block of size n converts its trace mode to the chiral orbit coordinate by 2πi/√(nC). We strip the common factor 2πi/√C per odd entry and preserve 1/√n. Each wave of degree four has also been multiplied by (2t)², a rescaling common to every distribution of the labels, including products in the logarithm.

For commuting square-zero labels J_i and formal charge variable z form

    Z = 1 + Σ_{k≥1} z^k ∫ (1) I_{h,k}[ ∏_i (1 + J_i O_i) ],
    L_k = [ z^k ∏_i J_i ] log Z.

I_{h,k} is divided by the fixed N_k of RAMOND. Include the empty set of labels in each positive-charge summand. A product in the logarithm has independent restored centres, with the same ρ on each factor. Enforce Σ_i P_i=0 **on all labels together**. The phase on a subset need not conserve momentum. Work through quadratic order in the phases. The common degree-eight integral at ρ=0 supplies k⁻⁴ times the spin tensor. We strip that factor only from the final coefficient or take the ratio to the corresponding leading tensor. We use Euclidean polynomial derivatives and then continue their contractions as in PHASES.

## 2. Why the two prescriptions differ

**Free common fermions, ρ=0.** Each nonzero charge factor needs all eight common odd entries from its own labels. There are exactly eight available in total. Thus products of positive-charge factors in the logarithm vanish in this coefficient, at every h. All eight entries must come from u₀/√k. In the single remaining factor the common position phase is one by total momentum conservation. This gives exactly the translation test of PHASES with the same critical shifts.

**Equal lift, ρ=1.** First fix D. Take the limit on the rescaled polynomial through two phase derivatives. The escape proof of RAMOND applies with the following modification. Each sourced relative θ row now supplies √(2t), just the gain t^(1/2) per deleted row used there. A row can be taken from either a wave or a mass term. The centred powers of t a are absorbed by a fixed fraction of the added Gaussian, and the restored X₀ has its own Gaussian. Factors from W are polynomial in framing variables. On a shell of scale s with m relative traces, if d of their rows are deleted the bound is

    const · t^(d/2) s^(−α+3d/2) exp(−b t²s²),      d≤8m,

with α=8m+6q for q far children, or 14m for a pure adjoint split. Non-trace deletions gain t^(1/2) each. The dyadic sums of RAMOND §3 therefore leave only bounded cores and partitions of near blocks separated on scale 1/t with every escaping θ trace saturated. On the cutoffs all core and cross-block terms in √(2t) θ and t a go to zero. For the one-block core only the restored centre survives in these scaled variables. The same bounds remove the cutoffs.

On a partition of sizes n_i let e_i=√(n_i/k). The rescaled relative centres of RAMOND lie in the orthogonal complement of e. Restoring (1) completes them to independent coordinates X_i and u_i on the blocks, with centre components Σ_i e_i X_i=X₀ and Σ_i e_i u_i=u₀. In particular A and Θ restrict to X_i/√n_i and u_i/√n_i on block i. The orthogonal changes of variables preserve the measure, including the odd orientation since there are eight copies. Each rescaled relative centre contributes the same d⁴X d⁸u/π² as in (1), using the cancellation of cross pairs and volumes in RAMOND §4. The quadratic odd form at ρ=1 is the sum of the block forms.

To see the combinatorics, let D_n(J,P) be the integral of ∏_i (1+J_i O_i) against (1) at ρ=1 with

    O_i → m_i Φ_i(u/√n) exp(iβ P_i·X/√n),
    m_i = v_i·T for photons,       m_i = n for gravitons.

Average T with the normalised Gaussian of covariance 8nC from RAMOND. Each trace source on separated blocks is a sum over its possible blocks. Nilpotence of J_i permits a given label on exactly one block when extracting the full monomial. With the permutation factors of RAMOND the limiting series is

    Z → exp[ Σ_{n≥1} z^n σ₋₁(n) D_n(J,P) ].                           (2)

This statement holds coefficient by coefficient through quadratic order. In particular it never divides by Pf B. The full-label term of log Z now has only the one-block phase, which is constant on the conservation plane. Every rescaled quadratic phase derivative there tends to zero.

**Taking the critical limit.** Let E_h(c) be any such quadratic coefficient of L_k in P. Its coefficient in physical momenta is E_h(c)/h. At fixed h its degree in D is at most 4k²−4. Eight of the 8k² chiral entries come from the two waves and each mass factor consumes two more. For a product of charges the sum of squared charges is at most k². The alternating flavour sources are SU(4) singlets, and the measure, the χ regulator and all remaining contractions are invariant. By the congruence argument of RAMOND §5 the result is polynomial in c alone. Interpolation in finitely many constant values of c proves that every coefficient of E_h tends to zero at ρ=1. For c=γh,

    E_h(γh)/h = E_h(0)/h + γ [c] E_h + O(h).

At c=0 take D=0. The common odd integral then forces the same eight external entries as at ρ=0. E_h(0)/h converges to the ordinary massless translation answer by the absolute two-position bound, with the extra even Gaussian bounded by one. The leading tensor also converges to its ordinary value by the same polynomial argument without derivatives. Thus the extra connected slopes at ρ=1 are both zero. This argument avoids dividing a fixed-c little-o estimate by h.

## 3. Charge two with partial common lift

There is an exact interpolation of the **escaping coefficient**. Use ρ on every restored factor in Z, and keep the relative lift at one. In the two unit blocks the common and relative combinations are (u₁±u₂)/√2. The odd form in the block basis has kernel

    ½ [ 1+ρ   ρ−1 ] ⊗ B.
      [ ρ−1   1+ρ ]

First strip det(l,m)⁴ for the two waves Φ_l, Φ_m. If both waves are on one block the remaining eight rows are paired on the other block. Their factor is c(1+ρ)⁴/16. For different blocks the factor is c(1−ρ)⁴/16. Indeed one can first choose l=(1,0), m=(0,1) by spin covariance. The unused rows then have opposite spins on different blocks and pair by the cross entry only. The sign is positive in spin-major order. Polynomial continuation covers proportional spinors and singular D.

In the disconnected product of two unit blocks a lone degree-four wave integrates to zero. Its unused rows have the same spin, with zero pairing under ε₂⊗D. When both waves are on the same unit block the unsourced odd factor on the other one is ρ⁴c. The coefficient −1/2 in log Z matches the 1/2 for identical blocks. After extracting c and the common k⁻⁴=1/16, the connected weights relative to ρ=0 are

    w_same  = (1+ρ)⁴ − (2ρ)⁴,          w_split = (1−ρ)⁴.                (3)

They are both one at ρ=0 and both zero at ρ=1. The interpolation argument above also applies for fixed intermediate ρ to extract these linear-in-c terms. The one-block phase has no derivative on the conservation plane.

For ++−− with the two plus labels first, the s pairing on distinct blocks places both degree-four legs together. The t and u pairings split them. With the leading common prefactor stripped as in PHASES the extra four-photon polynomial at k=2 is

    (β²γ/12) K [ w_same s³ + w_split (t³+u³) ].

For GG ++ at fixed normal momenta only the assignment with the two gravitons together and opposite the photon pair has a varying phase. The other crossed phases depend solely on one fixed tangent norm. Thus ΔH₂=β²γ w_same/24. Generic intermediate ρ can leave a separate K s³ term and need not respect the symmetric local superamplitude. At ρ=0 the first polynomial gives (β²γ/4) K stu, recovering PHASES.

## 4. Unequal charges and a tensor test

For any partition with r blocks, let e_i=√(n_i/k) as above. The odd kernel in block coordinates is K₀⊗B with K₀=1+(ρ−1)eeᵀ. Its unsourced integral is ρ⁴c^r. For degree-four waves on blocks i,j the integral, stripping only det(l,m)⁴, is

    c^(r−1) [ (1−ρ)/k + ρ δ_ij/n_i ]⁴.                                (4)

For invertible forms use K₀⁻¹=1+(1/ρ−1)eeᵀ. A contraction within one wave vanishes because its four spinors agree. The four cross contractions give det(D⁻¹) times the fourth power of (K₀⁻¹)_ij / √(n_i n_j). Multiplying by the unsourced integral gives (4), with the sign fixed by putting both waves on a single unit block. Polynomial continuation extends the identity to all ρ,D. This also explains why exactly two blocks can contribute the linear-in-c correction. A factor with one wave vanishes. In a disconnected product with both waves in one factor, the other factors contribute their unsourced powers of c. The total power is still r−1 for r escaping or bounded cores in all factors together.

Take an unordered two-part partition {j,l} with j+l=k. If the two waves are together on the part of size n, the subtraction from the product of one-block amplitudes replaces its weight, in units k⁻⁴ c, by

    w_n = (1−ρ+ρ k/n)⁴ − (ρ k/n)⁴.

If the waves split there is no product subtraction and the weight is w_split from (3). Let

    I_n = σ₋₁(n),    b_jl = I_j I_l /(1+δ_jl),    A_k = β²γ /(4k I_k).

Write the extra four-photon polynomial, with the common leading coefficient removed, as K [ a_s s³ + a_t t³ + a_u u³ ]. Here and in §3 the t in Mandelstam polynomials is a channel invariant. The connected answers for these translation probes are

    a_s = A_k Σ b_jl (w_j+w_l),
    a_t = a_u = A_k Σ b_jl 2w_split,
    ΔH_k = A_k Σ b_jl (j w_j+l w_l)/k.                                 (5)

Sum each unordered partition once. Indeed the two distinct pair assignments each have weight jl/k² and the phase derivative supplies 1/j+1/l in units β²/(4h). For GG ++ both bulk legs on j and the photon pair on l have weight j²l/k³, giving j/k² after the same phase derivative. Exchanging the two parts completes (5).

For 0<ρ<1 and γ≠0, w_n>w_split by the binomial theorem for every n. Thus at every k≥2 this model leaves a separate K s³ term. It cannot give a symmetric local K stu correction on its own. At ρ=0 all weights are one, recovering the 6-to-1 shift of PHASES since s³+t³+u³=3stu. At ρ=1 they all vanish. These checks apply to the translation contribution and allow for other terms in a physical matching.

## 5. A condition on a physical interpretation

At fixed nonzero h, the bilinear between distinct separated blocks i,j in the rescaled odd action has matrix (ρ−1)e_i e_j B. It does not decrease with separation. Thus if a regulator must reduce to the sum of the individual quadratic actions on infinitely separated blocks, any nonzero B in this family forces ρ=1. If it must also leave all eight common chiral translations free, that forces ρ=0. No nonzero constant projected lift here has both properties. This explains why leaving the common fermions unlifted alone does not ensure cancellation by the logarithm. We have not established both requirements for a physical finite-regulator construction. A separation-dependent interaction would require its own estimate.

The common position in this calculation has a finite Gaussian measure until after the logarithm. Restoring a momentum delta function separately on each factor first would define a different operation. Changing the normalisation of each charge sector independently can also change the logarithm.

These are explicit checks in the projected model. Neither establishes a physical choice of ρ, an interacting spectator deformation, or the off-shell transport of the full photon or graviton source. They test the part carrying two translation powers. Additional contacts, vacuum terms, continuum sewings and the physical integration class remain separate inputs. Run `python3 check_conn.py` for [exact checks](check_conn.py) of the centre and Grassmann normalisations, the two-block interpolation and the labelled cancellation.
