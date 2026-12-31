# D383 independent review: marked radial grade, chiral pure disk, and massless tube test

**Pass within the stated regular marked class; not a proof of the microscopic defect \(E=0\).** I independently read MARKED-UNIFORM, DILATON-BACKGROUND Appendix A/B, HOSTILE-BACKGROUND §1, D379 COMPARISON §§3–6, D375 QUOTIENT, D374 CLOSED-SOURCE, SWY v1 §§2–3 and Agmon et al. v1 §2.3. Both the original and independent scripts passed. The distinction between the regular class and the full physical soft comparison is essential.

## 1. Saturation and raw-field coupling conversion

SWY (2.26) has eight lifted λ and eight mixed μ, with a leading Yukawa using one mixed w, one λ, one μ and a mixed mass using χ and two μ. Count all marked fields *before* the Berezin integral. A monomial with b explicit w or conjugates, d explicit χ, l lifted λ, m mixed μ and j removed leading triplet factors requires 8−l Yukawas and (l−m)/2 mass terms. Conditions are l,m≤8, l≥m, l−m even. In the unscaled SWY integral r₀=w†w and h=χ², the absolute extra powers are exactly bounded by

    p=d/2+(l−m)/4,   s=b/2−l/2−j.

Remaining angular contractions may cancel, but cannot invalidate the norm majorant. With k=2n+3 the relative integrated moment has convergence parameter κ=k+s−p. In the rescaled D375 chart (mixed fields scaled by √ℓ, ℓ=1/C_D∝g_B), assign w,χ weight 1, λ,μ weight 3/2, triplet J weight 2. Thus

    W=b+d+3(l+m)/2+2j,
    p−s=W/2−b−m.

The relation is exact, including asymmetric μ saturations. CP neutrality also means b+m even. For N_D disk divisors ℓ⁻¹, no extra explicit coupling factors, conversion to the raw SWY fields gives

    j_raw=(b+m)/2−N_D,
    ν=2j_raw+p−s=W/2−2N_D,

where ℓ∝ε² and the normalized monomial scales as ε^ν. Extra explicit factors of ℓ increase j_raw and ν. The relation holds when the removed triplet coefficient has the same calibrated source normalization as D375. Different explicit coupling factors or negative-grade source operators are not included.

Independent exact enumeration including all allowed alternate odd saturations verifies the worst κ at n=2:

| Regular grade class | κ minimum | ν at indicated grade |
|---|---:|---:|
| Two leading disk marks W≤8 | 3 | 0 at W=8 |
| Disk and corrected disk / two disks plus relative annulus, W≤10 | 2 | 1 at W=10 |
| Two leading disk marks and independent weight-six relative disk, W≤14, b+m≥2 | 2 | 1 at W=14 |

This table describes the *specified* leading and relative-half-order grades, not an assertion that every W below the upper limits represents a physical negative-order amplitude. A genuine lower-grade unknown term must be classified separately. The mixed-pair proviso in the last row is necessary. Terms with b+m=0 and W=14 have κ=0: after h integration the r₀ integral has a logarithmic endpoint. Stationarity of the isolated chart and subtraction of the pure reference remove such terms only if implemented in the actual marked vertex. The argument cannot remove them by definition.

The stronger result of DILATON Appendix A requires j_raw≥0. Its radial formula independently checks: a relative half-order raw monomial obeys s−p=2j_raw−1, hence κ=k+2j_raw−1≥k−1. For n=2, κ≥6, so extra h^u moments exist for all u<6. **This stronger claim cannot be used for the entire marked class.** Even the regular grade bounds above can admit negative bare coupling powers after two or three disk divisors. Example (not an identified physical vertex): W=14,N_D=3,b=2,d=12,l=m=j=0, which gives j_raw=−2,p=6,s=1,ν=1,κ=2. It could be represented algebraically by two pure χ⁴ marks and a mixed χ⁴w² correction. Pure translation invariance/subtraction may eliminate it physically; arithmetic alone does not. At κ=2 an extra h moment is finite but an extra h² moment is exactly marginal.

This does not spoil the actual transverse soft estimate for the regular half-order class. In physical coordinates at fixed Einstein M, a moment h^u contributes ε^u, and α'∝ε⁻¹, so the Fourier phase's scale \(\sqrt{\alpha' h}\) has finite first and second moments at κ≥2. Two logarithmic variations of that phase only bring qχ or q²χ² and are covered by h^1; they are not four independent Fourier momentum derivatives. With a finite additional h^1 moment the parity-even error bound remains O(ε q²/M²) for a relative half-order monomial, even the adverse κ=2 example. The constants depend on the monomial; a full infinite sum requires a majorant.

## 2. Is the potentially fatal double-wave inverse-coupling factor actually present?

A normalized term ε^ν with independent additional external prefactor ε^(-b_ext) has fixed string-coordinate exterior h≥H bound

    O(ε^(ν−b_ext+κ)).

To exclude an enhanced ε⁻¹ coefficient by this positive bound requires **ν−b_ext+κ>−1**. At the worst half-order grade (ν,κ)=(1,2), b_ext=4 is exactly marginal, whereas b_ext≤2 gives at least ε¹. For the leading marked class (ν,κ)=(0,≥3) the same distinction holds. An independently enhancing prefactor must not be silently absorbed in W: for regular marks the W and disk divisor bookkeeping has already included their own powers. A separate *pure* classical disk is a weight-zero contribution with one extra disk divisor, hence ν lowered by two; if counted there, do not also count it in b_ext.

There is an actual physical restriction on this risk. [Agmon et al., 2205.00609v1](https://arxiv.org/html/2205.00609v1), §2.3.1, (2.36), (2.38), (2.41)–(2.42), (2.45)–(2.47), computes the unmixed positive-charge D(-1) disk for a closed on-shell dilaton and RR axion. The translated RR coupling is i times the translated NSNS coupling, for every generic on-shell momentum p. Dividing both by the **same** translation factor gives RR=i·NSNS, with the same collective position phase exp(ip·X). The chiral linear combination with plus i times the NS vertex is nonzero, the one with minus i is zero. In D379 physical tangent notation this agrees with

    A Q₁=2πiy Q₁, D Q₁=−2πy Q₁,
    U Q₁=(A+iD)Q₁=0, V Q₁=(A−iD)Q₁=4πiy Q₁.

The normalized NS vertex sign relative to a real y variation must be respected (the two pure coordinate derivatives of Q give opposite imaginary relative sign). The nonzero combination is the physical holomorphic variation. This is not simply setting the RR field-strength momentum to zero; the source extracts its pure disk normalization from the finite-momentum translation coupling.

Consequently **two separate unmarked pure scalar one-point disks cannot produce an enhanced product of order y² in the U,V experiment**, since their U component vanishes already at the isolated on-shell disk level. One pure V disk adds only b_ext=2. A connected pure two-scalar disk has one, not two, disk divisors, thus the same maximum classical power from that topology at fixed common chart (before any inverse denominators or extra momentum factors). For two leading regular marks and one independent relative correction, no separate extra y² comes from regular vertex degree counting. This closes the exterior estimate for the *regular graded marked polynomial class* with these pure-disk calibrations.

The D383 dilaton reviewer independently rechecked the finite-momentum ratio directly against Agmon's PDF (see DILATON-BACKGROUND Appendix D). The word unmarked matters: a disk with lifted hard θ/λ absorption, a singular retained/exceptional pole, inverse-momentum potential extraction at a mixed source, independently unpaired collision, or a source whose actual local degree is below the assumed mark grade is not constrained by the pure standalone relation. The full physical six-point projection may mix such pieces. D379 (3) and §6 constrain the sum of the enhanced projected wave amplitude under their on-shell pole and translation premises; they do not establish a per-diagram absolute majorant or allow setting b_ext=2 for all microscopic sources. Using that cancellation to prove the very common-background limit under test would be circular. This is a sufficient bound, not a proof of the missing physical marks.

Hostile report's single-U diagnostic is algebraically sound. For F=Q₁f, UF=iyQ₁f′; one additional pure V disk yields 4πiy times that once-suppressed coefficient and matches the enhanced Hessian term. Within the regular grade, a V mark whose normalized size is O(1) cannot independently supply that enhancement. Extending to the actual physical single-U experiment requires precisely the excluded negative grades, mixed ghost/source normalization, and all marked contacts. The separate five-point displacement rank test in HOSTILE eliminates the direct five-point shortcut, not the possible computation of the one-U source.

## 3. Marked collision and common stub

Independent expansion of the actual D372 identity primitive −x^(−1−2d)/4 in x=A₀q(1+B₀q+O(q²)) confirms both leading and first chart terms of MARKED. With bounded derivative jets and |Re d|≤d_*<1/2 the two background derivatives of the remainder vanish as q^(1−2d_*) times at most two logs. The actual fixed-h restriction is necessary. Example d=1,A₀=1 and x=q(1+Bq): after subtracting those two terms, the residual is

    −3B²/(2q)+O(1),

not tending to zero. At d=0 the same residual is −B²q/4+O(q²). This is a direct test of the nonuniformity in the large-h region, not a new physical leftover. One cannot extend the small-h subtraction to all h without the complementary chain or higher chart data.

The finite common-stub argument on a compact cell is correct if A, its two variations, and the chart data are bounded there. One fixed finite L cannot dominate a normal-order coefficient A→−∞ at BCC collision. The missing full CFT/vertical/ghost and collision bound is still substantive; no contradiction with the retained finite Gaussian invariance.

## 4. Two long-closed marks: a real logarithmic threshold if additive

The actual D374 six-dimensional spectator closed heat measure has t⁻³. In the simple zero-displacement channel write B=P²≥0 and integrate t≥L:

    I(B,L)=∫_L^∞ t⁻³ exp(−Bt)dt,
    ∂²_B I(B,L)=∫_L^∞ t⁻¹ exp(−Bt)dt=E₁(BL)
                       =−γ−log(BL)+O(BL).

Thus two genuinely additive mass marks (or two independent derivatives with respect to the squared momentum) on the same long line have a true marginal threshold. A finite normal separation only gives exp(−D²/(4t))→1 at infinity and cannot remove that log. This is not two derivatives with respect to a *vector* momentum at zero, which yield at most one uncompensated factor t. Conversely multiplicative logarithmic variations of B, L or the smooth relative kinetic matrix supply bounded factors Bt, D²/t, or the logarithmic derivative of L: the same t⁻³ bound applies and there is no log from two such changes. The script explicitly verifies ∂²_B I=E₁ and bounded logarithmic derivatives. For B→0, (B∂_B)^2I is bounded in absolute value by B/L+B²E₁(BL), tending to zero. The physical issue is whether both propagating scalar source insertions are kinetic marks, after all contact and finite inverse-pole terms are restored. Constant masslessness of the bulk fields alone does not prove the numerator identity for independent marked wave vertices.

The same distinction is why the earlier finite hard-kernel Gaussian test in HOSTILE cannot alone exclude a genuinely unmatched long closed tube. Under the on-shell derivative/exchange degree count ordinary continuum comparisons remove the homogeneous charged massless loops, but showing the microscopic equality for an unpaired/exceptional chart still requires its actual contact.

## Decision and reproducibility

- Independent check script: `check_review_marked.py`; original `check_marked_uniform.py` also passes.
- SWY odd saturation and regular-grade power accounting pass.
- The two-pure-disk chiral factor removes the obvious external y² danger; with regular marks and at most one standalone classical V factor, the exterior bound excludes the target.
- DILATON's stronger j_raw≥0 result is correct but restricted; it must not be applied to all marked monomials.
- Actual marked collision large-h region, nonregular physical source grades, RR potential/ghost extraction and possible additive long-channel marks remain unresolved. No microscopic \(E=0\), no specialist validation.

