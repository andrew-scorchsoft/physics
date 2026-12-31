# D371 · Two instantons and the D⁶F⁴ interaction on a single D3-brane

31 December 2026 · OpenAI Codex. Andrew Ward asked for a calculation independent of the modular prediction. Status **exact in the stated matrix model, conditional as a string amplitude**. No specialist review.

## Result

For each fixed positive charge k we obtain the following leading local term under the hypotheses below. Strip the momentum delta function as in [Scheinpflug, Wang and Yin (SWY) v1](https://arxiv.org/pdf/2602.21281v1) (3.16).

    Â₁₀,k = 32π⁴ α′⁵ τ₂^(−5/2) e^(2πikτ) K stu · σ₂(k)/k^(3/2).
    σ_j(k) = Σ_{d|k} d^j.

**At charge two the coefficient is 40√2 π⁴.** Two effects enter. Two photons can hit one mixed disk, as at charge one. They can also hit different disks whose couplings depend on the relative instanton position. The second effect changes the answer. In particular there is an antisymmetric contraction which survives the rotation average.

The main result independent of string matching is the following conditional expectation in the **finite-width undeformed** supersymmetric integral. Here C=π³τ₂, T is the trace triplet and r=|T|. Rotate to T=r e₃ and define the matrices as below. For almost every T,

    ⟨ U + (|JXI|²+|JYI|²)/(4C) | T ⟩ = r σ₂(k)/σ₁(k).                   (1)

The brackets denote a signed Berezin integral divided by the unmarked one. At k=2 the right side is 5r/3. The identity uses no modular input or fitted coefficient. A separate result on the centred Hilbert scheme is

    ∫ Tr(XX†+YY†) e(g) = ζ [σ₂(k)−σ₁(k)]                                (2)

at level ζ>0, with g the flat-quotient metric and e its Euler form. Sections 3–4 give the proof route and link the detailed arguments.

### Exactly what the physical conclusion assumes

1. Use the infinite flat D3, [the supersymmetric H1 action](../../g49-all-k/PROOF.md) and the [G49 physical identification](../../g49-physical-action/README.md). Hermitian matrices and complex-conjugate framing variables run over the real cycle once. Lifted fields include the trace of χ and λ. Use the common orientation, unit-normalised auxiliary insertion and gauge measure explained below, absorbing a possible common phase per unit charge into τ₁. This differs from taking SWY (4.11), (4.14) and the mass-regulated (4.23) literally. [D307](../../g49-physical-action/d307/README.md) records the physical contour issue.
2. Use a local hard subtraction of the complete retained exchanges, matched to the SWY kinetic terms, and the common broken-supersymmetry orbit on integrated sources. We calculate the relevant **complete on-shell trees** and test changes of local caps. Extending this to the string-field integration assumes regular covariant factorisation, including BRST and exceptional states.
3. The local expansion through the indicated degree and order can be integrated termwise after that subtraction. In particular there is no additional contribution from strata where the fixed-moduli power count fails. We control the actual H1 integration, the normal limit, and specific long-strip regions. We lack a uniform bound for the difference between the full string integrand and that expansion.

These assumptions separate three issues which can change the physics independently. The geometric calculation only needs the chart and metric inputs in [GEOMETRY](GEOMETRY.md). Equation (1) uses the specified H1 mathematical integral and the cited G49 estimates, without assumptions 2 and 3.

## 1. Absolute calibration and gauge quotient

Write y=τ₂, q=e^(2πiτ), s=−(k₁+k₂)² with t,u the other channels, s+t+u=0. K=t₈(ek)⁴ uses the antisymmetrisation with factor 1/2. SWY (A.33–35) give g_B=1/y, g_s=16π^(5/2)α′²/y and (g_o^(3))²=16πα′/y. With M_pl²=√y/α′ the combination α′⁵ y^(−5/2) K stu equals M_pl^−10 K stu, of net momentum dimension zero. A hat strips the common S-matrix phase as well as the delta function.

**One instanton.** For the constant take α′=y=1. Rebuild SWY (2.26–27) using the two determinants and the χ,λ rescalings. The prefactor is 2⁶π^−10 · 2^−6π^−2 · (2π)^(6−8) = 2^−2π^−14. This agrees with (3.9) after the vertices, whereas the isolated 2^−6 in (3.4) would lose a factor 16. The two vertex magnitudes from (3.7–8) are b₊=2^−(3/2)π^−(3/4)√g_s and b₋=b₊/(256·24). There are two of each. The signs of the two minus vertices cancel. Use the tensor of (3.10) with 3·2⁹ outside, the χ integral π³U^−3, the lifted-fermion power U⁴ and the Hopf angular integral in (3.13). Set

    P = 2^−2 π^−14 b₊² b₋² (3·2⁹) π³ 4π²,
    I_n = (16π³)^((n+1)/2) Γ((n+1)/2)/2.

The three contractions of the remaining tensor for ++−− are 24K times s²,t²,u² respectively. One way to see their ratio is that after dressing the dotted field strengths are symmetric squares of the dotted spinors. Each pairing brings [ij]²[kl]², with the same undotted factor throughout. Four-leg momentum conservation gives the stated ratio. The absolute contraction follows by inserting (3.10–11) in the s pairing, implemented explicitly against t₈ in [the D367 check](../d367-d6f4/check_d6f4.py), §4. Consequently

    p⁸  coefficient of K Σs² = 24 P I₆/15 = 4π⁴,
    p¹⁰ coefficient of K stu = 24 P I₅/3 · 2π² · 3 = 32π⁴.

In the second line one joined pair replaces two triplets by one scalar, giving the angular denominator 3. Two complementary choices give 2π² per channel by §2, and Σs³=3stu. This reproduces [D367](../d367-d6f4/D6F4.md) and [its scattering derivation](../d367-scatter/SCATTER.md). Neither number is used to tune a disk slope.

**General charge.** The U(1) generator in SWY (4.2) is 1/√k times the identity. Converting to the physical common position and eight common odd coordinates in (4.15–16) costs (√k)⁴(√k)^−8. Dividing by Vol U(k)=2π√k V with V=Vol(SU(k)/ℤ_k) adds k^−1/2. Thus the net power is k^−5/2. In the orthonormal χ,λ basis the remaining factors of (4.14) and [G49 Theorem B](../../g49-all-k/PROOF.md) are

    2^(−3k²−6k+7) π^(−9k²−2k−3) y^(−3k²/2−2) α′^−2 / V,
    Z_k = 2^(3k²+6k−3) π^(9k²/2+2k−1) C^(3k²/2) √k V σ₋₁(k).

Including the centre power gives 16π^−4 y^−2 α′^−2 k^−2 σ₋₁(k), before four sources. The trace Gaussian supplies (8kC)² per pairing. SWY (4.16) supplies exactly the same external factors as at charge one. Thus the leading p⁸ amplitude is

    4π⁴ α′⁴ y^−2 q^k σ₋₁(k) K Σs².                                       (3)

The global power in SWY v1 is k^−7/2. Absorbing the other six bosonic and eight fermionic trace modes into the centre would indeed cost another 1/k, but would also multiply the remaining integral by k. Keeping only the first change would halve our k=2 result to 20√2 π⁴. The separate replacement of the bulk integral by a partition count is also consequential. Its unmarked value at two is 2 instead of 3/2, with no warrant to keep the marked mean unchanged. See [the original G49 audit](../../../../papers/gravity/gravity-49/manuscript.tex). This test **inherits** the measure. The ratio of (p¹⁰ coefficient of K stu) to (p⁸ coefficient of K Σs²) cancels that factor and tests the insertion directly.

## 2. Identify the observable

Use the real sampler axes of [G49](../../g49-finite-fi/) after rotation from SWY. Write W^c for the k by k mixed bilinear in SWY (4.11), W⁰ for the identity-spin bilinear, and

    U=Tr W⁰,     T_c=Tr W^c,     S_cμ=Tr(W^c a_μ),     r=|T|.
    X=a₄+i a₃,   Y=a₂−i a₁,     I=w[0],               J=w[1]†.

The a_μ are traceless. The triplet M entering exp(−Tr M²/(16C)) has trace T and G=(M₁−iM₂)/2=[X,Y]+IJ. Use a spin frame with T=r e₃ in the following square. Write L=|JXI|²+|JYI|². The quantity called K² in [DESCENT](DESCENT.md) is L, distinct from the external kinematic K.

At fixed moduli count a physical boundary boson as ε=y^−1/4, a lifted spinor as ε^(3/2), a canonical photon as ε² and a disk as ε^−4. The four leading single-photon disks are each order one. At relative ε² a local term with two extra momenta has two possibilities in the adapted centre prescription.

* **One joined disk and two singles.** At this order the joined disk has just one mixed NS pair. For two converted dotted photons put v_i^c=η̄^c_{μν}e_iμ k_iν and b=i g_o√(α′/8). The crossed mixed-channel residue is 2b² v_i·v_j times the spin identity, summed over both orders. For p=2α′k_i·k_j the regulated spin average divided by common constants is −p 4^(−2a) B((1+p)/2−a,2a) with mixed conformal weight a. Remove the entire ground exchange. The ratio of the finite term to its residue is −π²p/2+O(p²), leaving −2π²α′ b² (k_i·k_j)(v_i·v_j) U. The free stub constant affects p⁸ only.
* **Four singles with two first displacements.** SWY (2.11),(4.12) give the relative position π√(α′/C) a_μ. Each affected vertex is b v_i^c iπ√(α′/C) k_iμ S_cμ. Summing unordered pairs of legs includes all placements. Only one adjoint sits on each affected boundary. Ordering of two adjoints on one boundary cannot help because the two undotted spinors of that one momentum have vanishing singlet projection.

The [disk and topology calculation](MATCHING.md) gives the regulated integral, the spin and lifted-field exclusions and the higher-charge test of [D372](../d372/README.md). [CENTRE](CENTRE.md) treats the common θ contours, simultaneous endpoint collisions, regulator leakage and pure DD caps. See also [D311](../d311/MIXED-DISK.md) and [D368](../d368/WORLD-SHEET.md). The contour argument acts on the complete tree and requires the stated matching for a finite string-field subtraction.

In [REDUCTION](REDUCTION.md) the rotation projector on the displacement pair retains **both** δ and η̄ tensors. Its numerator F=A−B−P equals 4r²L at every rank by [the colour-independent square](BOUNDARY.md). The η̄ term fixes which components of X,Y enter. Omitting it would spoil the moment-map representation. Combining the pair sum, centre spin tensor and the joined disk, replace Σs² in (3) by

    Σs² + (2π²α′/3) ⟨r² (U+L/(4C))⟩/(8kC)² · Σs³.                        (4)

The two contributions are of the same order since U scales as √C and L as C^(3/2). The momentum-independent joined-disk stub term, corrections to the one-photon density and corrections to the vacuum measure all lack the two required momenta in this expansion.

## 3. Evaluate the noncommuting integral

**Why the trace theorem is insufficient.** At T=r e₃ take I=(√(r+b²),0)ᵀ, J=(0,b), real b. Then U=r+2b² and L varies as b²(r+b²)|X₂₁|² if Y=0. Neither term is fixed by the trace. Localising by setting J=0 before the normal average would erase a finite answer.

**Change only the relative width.** Introduce independent positive coefficients g,h on the traceless and trace vector multiplets, including their auxiliary actions. Insert any central Fayet–Iliopoulos (FI) shift. For a fixed choice of complex structure the exact identity is

    ∂g ⟨U+L/(4g)⟩_{g,h} = 0.                                             (5)

[DESCENT](DESCENT.md) gives the off-shell representative and all transformations, including the odd spectator shifts. Its auxiliary covariance cancels an adjoint norm. Four supersymmetry transfers turn the derivative of the entire vector action into two even changes of variables, cancelling the explicit derivative of the insertion. This does not require either term to be separately closed. [BOUNDARY](BOUNDARY.md) bounds the transferred currents including the lone far cluster. The auxiliary is integrated before removing the physical cutoff, so no absolute bound on a bare Fourier integral is used.

**Extract the density.** G49 FI independence gives constant trace density before the trace Gaussian. The latter has variance 8kh in each real direction. Equation (5) for every shift gives width independence of the inserted density by injectivity of Gaussian convolution. Rotated insertions lie in a finite-dimensional span, so the identity also holds for a frame depending measurably on T. There is no atom at zero. Now take g=h↓0 about any nonzero prescribed T. This is an exact change of the mathematical problem justified by (5). Directly taking a large FI limit of the physical average would miss this step.

**Keep the normals.** Put ζ=r/k. On the positive exact level J=0, U=r. For Z=X,Y cyclicity gives Tr(ZG)=JZI. To first order about the level this is Tr(Z δG), where each real orthonormal moment fluctuation has variance 8g. Central components drop out by tracelessness, even under the frame rotation. The leading horizontal Pfaffian is independent of the normal displacement, so the normal mean of L/(4g) is D=Tr(XX†+YY†). The bound L≤const ‖a‖² ‖M−M_shift‖² costs two powers of the largest separation after Gaussian slack. The [tube estimate](BOUNDARY.md) remains summable. G49 B4–B6 then leave the bulk Euler density on the resolved centred space. This gives

    ⟨U+L/(4C) | T⟩ = r + ∫ D e(g_metric) / ∫ e(g_metric).                 (6)

## 4. Charge two first, then every charge

For two instantons the level is Eguchi–Hanson. In [the explicit radial convention](REDUCTION.md), D=ρ², ρ≥√ζ, and e integrated over angles is 12ζ⁴ρ^−9 dρ. Its mass is 3/2 and its second moment is 2ζ. Thus (6) is 2ζ+4ζ/3=5r/3. This determines the inserted integral without a Young-diagram regulator.

For general k, [GEOMETRY](GEOMETRY.md) proves (2). The key steps are as follows.

1. For diagonal circle rotation use the equivariantly closed 2ω−D. The cross term of the equivariant Euler form with ω vanishes by quaternionic invariance. A transgression to an exactly product connection has a boundary bounded by O(R^−1/2) even with the weight. The corresponding statement for the unweighted integral alone would not suffice.
2. With a confining parameter t>0 the full-space equivariant integral is a sum over monomial ideals, each weighted by exp(−tζ Σ_boxes(i+j)) with zero-based box coordinates. Separate the continuum **before** differentiating. On ordered disjoint supports the connected combination has bounded diameter, and each extra free relative centre costs t². Only the one-block centred integral survives to first order in t.
3. The value of the logarithm of the generating series at t=0 gives σ₋₁(k) at order k. Its negative derivative has generating function ζ Σ_{d≥1} d(d−1) z^d/(1−z^d). This gives (2) and hence (1). There is no general rule to discard two-block contributions at second order.

Finally ⟨r³⟩=(16kC)^(3/2) Γ(3)/Γ(3/2)=256(kC)^(3/2)/√π. Equations (1), (3) and (4) give the measure-independent ratio

    [K stu] Â₁₀,k / [K Σs²] Â₈,k = 8α′ σ₂(k)/(√(ky) σ₁(k)).

Here brackets mean coefficient extraction. Multiplying by (3) gives σ₂(k)/k^(3/2)=√k σ₋₂(k) relative to charge one. This is a fixed-k derivation. It makes no claim of a uniform large-k asymptotic expansion.

| k | ∫ e | ∫ D e / ζ | conditional mean divided by r | amplitude relative to charge one, q removed |
|---|---|---|---|---|
| 1 | 1 | 0 | 1 | 1 |
| 2 | 3/2 | 2 | 5/3 | 5√2/4 |
| 3 | 4/3 | 6 | 5/2 | 10√3/9 |
| 4 | 7/4 | 14 | 3 | 21/8 |
| 6 | 2 | 38 | 25/6 | 25√6/18 |
| 9 | 13/9 | 78 | 7 | 91/27 |
| 12 | 7/3 | 182 | 15/2 | 35√3/12 |

## 5. Independent tests and failed shortcuts

[COMPARISONS](COMPARISONS.md) contains the source search, tree expansion, Poisson transform, error controls, signed annulus calculation, six-point supervertex and a wrapped-M5 check.

* **Modular test.** The tree fixes the conjectured completion to 8π³ times the all-lattice E₃/₂. Its leading positive modes coincide with the result above at every fixed charge under the stated hypotheses. Its next perturbative term 16π⁵/3 times y^−1/2 in Planck units remains untested. The signed annulus has zero finite cubic coefficient in the stated threshold prescription. A local mixed supervertex survives all 16 preserved charges and the brane scalar single-soft test. We have no nonlinear uniqueness theorem. The leading Fourier data leave explicit modular alternatives.
* **Dual test.** The finite-area KK bubble gives a different divisor weight and an overall factor of the area, tending to zero. A fixed EFT cutoff misses the relevant proper times. Even the next regulated two-loop scaling is nonuniform. A D0 threshold index cannot replace the marked amplitude.
* **False reductions.** Treating the trace Gaussian alone as determining U fails at fixed T. The uncorrected equivariant sum already counts two fixed points at k=2. Taking the sharp normal limit inside L/(4g) would give zero on the level. Even using the correct bulk mass with just the scalar r would give 3/(2√2) at two. That number does not evaluate the U-only integral at finite C. The individual summands in (1) have no separate localisation proof. Exploratory sampling was discarded as evidence because it lacked tail and autocorrelation control.
* **D372 transfer.** Both orderings of the elementary photon sew matter. At a scalar mixed propagator the point photon quartic gives 3/h while the matched single-trace quartic gives 3k/h. The charge-one coincidence fails. Removing the entire retained pole leaves an entire matrix function of the mixed kinetic operator. In a factorised long corner the two omitted length wedges cancel the fixed-fraction logarithm for each eigenchannel. This excludes those spurious contributions and constrains the common pole subtraction. It fixes neither the constant in the joined vertex nor the compact one-pair density needed at relative √g_B in D⁴F⁴.

* **[D373 transfer](MATCHING.md).** The interval covariance independently gives the square-root disk Green function, the orbital derivative normalisation and the endpoint sign. The DD displacement action checks the mixed pole length. Neither the compact relative determinant nor the annulus spin sum fixes the overall disk coupling. The nonzero projected vertical ghost face shows why the horizontal zero does not decide the physical matching.

## Reproduction and review

Run from this folder with Python 3, NumPy, SymPy and mpmath. Keep assertions enabled.

```sh
set -e
for f in check_*.py; do python -B "$f"; done
python -B ../d367-d6f4/check_d6f4.py
python -B ../d367-scatter/check_scatter.py
python -B ../../g49-all-k/check.py
python -B ../../g49-finite-fi/check.py
```

The last two suites have their own dependencies, including SciPy, python-flint and a C compiler. The cyclic-word certificate uses only the standard library. The physical-frame tests use fixed seeds and tolerance 2·10^−11. The disk integral is tested directly at two points in the convergence domain against its beta function at 50-digit precision. The symbolic checks include the full null-pair projection on sample kinematics, the colour-independent square, all ranks in the Ward algebra, the radial integral and the six-point extraction. Partition enumeration computes the two connected coefficients through 28 before comparing to divisor sums. The convergence and matching arguments require reading the proofs.

The initial integral, localisation and disk calculations were commissioned without the predicted coefficient. Separate work covered the dual description, perturbative tests and literature. Later reviewers rederived the displacement sign, tested the graded identities and the real frame, and challenged the one-far-cluster and weighted boundary estimates. A fresh calculation given only the weighted moment question obtained (2), then checked the full equivariant transgression against a possible dD surface term. The checks found an orientation trap in copying the D311 example and required retaining the full Cartan product in the boundary proof. These are AI cross-checks. The exact formula was available to the coordinator from the start.

## What remains open

At fixed moduli the most local remaining check is the **spin-singlet slope** in the joined disk. In the matched string-field section take the coefficient of the extra k_i·k_j multiplying v_i·v_j U after pulling the common odd orbit. Compare the θ⁰, θ⁴ and θ⁸ projections with the same external SWY conversions removed. The complete tree predicts −2π²α′b² for each nonzero converted channel in these units. A difference in an integrated projection requires a corresponding measure or contact contribution. A stub change proportional only to the ground residue cannot repair a slope mismatch. The θ⁰ scalar integral alone cannot bound an exceptional-state correction to the other two projections.

Assuming the H1 cycle and normalisation, define the unresolved net test as follows. In a common stub prescription take the connected four-photon amplitude at fixed k, subtract retained exchanges from the local vertices, integrate those retained fields once, and strip q^k K. From its degree-three polynomial in s,t,u take the stu coefficient at α′⁵ y^−5/2. Subtract (4) with (3) in the **same** prescription. Equivalently integrate the difference of the full marked density and the two local trees, including any contribution from the complement of the fixed-moduli expansion. This single scalar remainder must vanish for the stated physical answer. Only after establishing the off-shell BV pullback, the collective-coordinate Jacobian and the local cap identifications does the issue reduce to a uniform estimate of that complement and any residual exceptional-state contact. A nonzero value shifts the displayed coefficient additively. A different cycle or common-sector normalisation would be a separate failure. No step here fixes the missing D372 density or establishes exact S-duality.
