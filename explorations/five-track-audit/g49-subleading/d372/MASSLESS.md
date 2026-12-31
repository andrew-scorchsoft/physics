# D372 — Ordinary massless loops with the charged zero modes retained

31 December 2026 · OpenAI Dot. **Exact restricted leading-source calculation; no specialist validation.** This follows D370 REGULAR-SOURCE and the mixed-log counterexample in D367-on-shell REFEREE. The purpose is to determine whether the actual leading ordinary photon/fermion/ghost block supplies the missing (B-C+4D) or a mixed-ratio logarithm. It does not compute the complete interacting string annulus.

## 1. Keep the actual sources, including the relative ordinary fermion

Read Green–Gutperle [hep-th/0002011v2](https://arxiv.org/pdf/hep-th/0002011) (4.10), (4.22–25), (5.3–4), SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (2.26),(3.7),(3.11). GG's *leading* ordinary D3 coupling has all three superfields, not just a photon:

    S_rel = a r² + r |χ−Φ_s|²
               + mixed R mass(χ−Φ_s)
               + λ-Yukawa(λ−Φ_λ)
               − i W·Φ_F

with r=w†w,W^a=w†σ^a w, h=χ², a=g/(16π³); numerical factors in the relative fermion conventions are those of GG (4.10). All fields are evaluated at the instanton center x. The superfields in (4.22–24) have finitely many derivative components in θ=M′. Hard external sources are added to the same three superfields. Split the ordinary fields into fixed hard backgrounds and fluctuating free abelian N=4 fields; use a common positive Schwinger stub L on each free covariance. The following functional identities hold in the light-coordinate integrals, with all ordinary covariances and jet components kept, before any expansion in h or g r.

For every fixed ordinary field and θ, shift the complete real χ cycle by the commuting relative scalar (and extend the shift by its nilpotent part algebraically), and the full eight-variable Berezin λ measure by the odd relative fermion. The combined triangular Jacobian is one. The mixed-R mass as well as the λ–μ Yukawa must be transported. After integrating χ and λ, and only for hard marks independent of their absolute values or transformed by the same translations, all dependence through the relative scalar and dotted gaugino couplings disappears, including cross-covariances of those removed couplings with Φ_F. The underlying ordinary scalar and fermion fields can still occur in the θ-dependent Φ_F itself; its self-covariance must retain them. No factor from normalizing the corrected vacuum has been introduced. This proves the relative statement without treating fermions as independent signed copies of scalar determinants. A non-relative hard closed vertex or source-dependent odd Jacobian would invalidate the reduction.

At θ=0, the ordinary canonical Weyl gaugino covariance is proportional to p·σ exp(−Lp²)/p². Every same-point undifferentiated covariance vanishes by oddness, including a dotted–undotted pair, and a same-chirality covariance is zero in the massless theory. For one derivative, the exact nonzero coefficient is

    ∫ d⁴p/(2π)^4 p_μ p_ν e^(−Lp²)/p²
      = δ_μν/[4(4πL)²].

Thus there is no assertion that superfield jets have vanishing contractions. The triangular shift removes their relative coupling nevertheless. The ordinary abelian Faddeev–Popov determinant in linear covariant gauge is det(−∂²), independent of w,χ,F (the ordinary quantum U(1) field is neutral). It cancels its same normalized free reference. The longitudinal gauge propagator also decouples from the actual anti-self-dual current since p·j=0. This statement is about ordinary abelian gauge ghosts only, *not* the exceptional DD, mixed BV or rigid supersymmetry antifields.

## 2. Exact photon residual at common positive stub

For fixed W the remaining field-strength superfield in the leading coupling is linear in ordinary free fields. With a fixed hard background F it is F+δΦ_F, and the ordinary Gaussian average is exactly exp(½ W^a C_ab(θ) W^b), with C including the common source signs and normalizations. The θ=0 coefficient follows from the physical SWY photon point source

    j_μ(p)=i c ηbar^a_(μν) p_ν W^a,    c²=2πg α′²,
    j(p)·j(−p)/p²=c²r².
    log Z_A = +c² r²/[2(4πL)²].

The sign uses the real oriented current convention of D345 UNIFORM (the hard triplet mark may itself be analytically continued). The contribution to a is negative, with δa/a=π² α′²/L². This already belongs to the common leading quartic, not another relative order-one or half-order correction; the complementary interval L0 to L contributes c²r²[1/L0²−1/L²]/(32π²). It cancels the moving split exactly. At physical active background b=O(√g), D370's DBI and exact soft spectrum give analytic even factors 1+b² and atan(b)/b; the covariance change is relative O(g), not O(√g). The hard matching must include the full companion contact; this particular covariance is insufficient to fix it.

For θ-dependent components of the *specified leading GG source*, the ordinary field-strength covariance is constructed by finitely many derivatives of the canonical massless propagators at x. Every integral is a constant fixed-stub angular tensor of the form

    I_(j)(L)=∫ d⁴p/(2π)^4 (p²)^j e^(−Lp²)/p²
           = Γ(j+1)/(16π² L^(j+1)),  j≥0.

This formula includes the scalar, gauge and spinor derivative covariances (odd rank is zero; even rank is an angular average). They are IR finite and independent of h,r. The exact photon Gaussian exponent is therefore a polynomial in W with nilpotent θ-dependent coefficients, with no mixed mass inside the momentum denominator.

There is a useful selection check on its θ expansion: θ transforms as (2,4) of the *other* SU(2) chirality and SU(4), whereas W is a triplet of the dotted SU(2). After isotropic same-point loop integration, SU(4) invariant θ degrees can only be 0,4,8. The degree-four epsilon contraction of four Grassmann spinors has all four spinor indices symmetric, i.e. spin 2 of the other SU(2), so cannot contract to a scalar using any number of W's alone. Thus no θ⁴ term can occur in W^T C(θ)W with no external tensors. This does not require invoking an off-shell supercharge for the GG on-shell superfield contraction. Degree eight is not ruled out and its coefficient could depend on the treatment of equation-of-motion contact terms. In the leading four-photon vertex all external photon marks from GG (4.22) have only θ^0 and θ^4: the latter has two additional external momentum powers. The D⁴F⁴ component with the minimal θ-saturation of SWY uses two θ^4 marks. A θ⁸ term from the internally contracted superfields instead requires all four photon marks at θ^0, and is of external momentum degree four, not eight. θ⁸ cannot multiply the usual θ⁸ saturated marks. This is a momentum-degree distinction in this explicitly linear leading point-source class; it is not a zero for higher-derivative string vertices or for nonzero momentum flowed through a multi-point source. The expansion (4.22) is on shell, so finite off-shell contact coefficients of its internal superfield legs are not established by this argument.

## 3. Uniformity and the invariant curvature

There is no ordinary point-defect continuum mass (p²+h+c g r) in GG (4.10): all stretched ground modes are retained finite-dimensional variables, not fields carrying D3 momentum. More explicitly, integrating the six ordinary scalar values first gives the exact finite-r determinant and mass change of D345:

    λ_L=2 d² C_L r, d²=2πg α′, C_L=1/(16π²L),
    Z_scalar=(1+λ_L)^(-3) exp[−hr/(1+λ_L)].

The scalar determinant is independent of h. Even before χ integration, on |λ_L|≤1/2 its convergent log expansion has remainder |log(1+λ_L)−λ_L|≤λ_L², and the mass denominator has the same fixed radius in g r, independently of h. This radius is not a uniform absolute bound on the unintegrated exponent at h→∞; the full χ integration below supplies the required control. There is no logarithm of h/(g r). This exact result deals with the one quadratic ordinary defect in the leading action, not merely a bare propagator. Bounds at the saddle r~g^-1/2 follow because λ_L~√g uniformly on every bounded scaled radial interval; the Gaussian tail under the common positive a suppresses all fixed moments. Full χ integration removes the entire determinant, for any r and not just on bounded intervals. The first insertion, 2d² C_L r(hr−3), is exactly that in D370; the complementary scalar integration and its distributional bound there remain necessary if cutting the h-domain.

For an arbitrary finite number of derivatives in the free ordinary leading-source block, I_j proves that no new logarithmic or nonanalytic function of h/(g r) occurs at a fixed common stub: no loop denominator depends on either h or r. We do not remove the stub while dropping its complementary compact contribution. A positive-radius analytic function of g r, such as the scalar determinant, makes no log-r singularity either. This avoids the D367-on-shell referee loophole in this actual leading sector, rather than trying to infer regularity from the absence of a √g log g term in protected integrated rows.

Consequently the leading spectator scalar+gaugino relative block contributes zero to each normalized row, while ordinary gauge+ghost at θ^0 merely reproduces the already-matched leading quartic and its flux-even higher correction. In D370's row notation this specific block gives B−C+4D=0 at first correction (pure photon contact already included, not by assigning the quartic a new coefficient). The source-independent neutral slope q is zero for this block, and there is no induced odd cubic classical flux energy p2 in the computed free exchanges. This last statement is not the physical full q+p2 determination.

## 4. Exact limit of the result / smallest uncomputed input

The actual massless relative and photon pole residues in the leading GG coupling plus ordinary free FP sector cannot generate the proposed mixed-ratio logarithm, even including the explicit rank-six spatial-point scalar seagull determinant; the known density is more regular than fixed-h Gaussian elimination suggests. This is not the full physical annulus: the non-relative marked finite derivative vertices, compact massive propagator complements, mixed BV/ghost measure and source transport, and closed insertions which depend on absolute χ or λ have not been computed. In particular a nonanalytic kernel could still arise from a region lacking a uniform collar decomposition or an unretained threshold. The actual needed extension is a source-labelled trace of the *next* relative-grade mixed and ordinary vertices (including their non-relative terms), with the actual long/compact sewing maps and all exceptional modes. A two-point on-shell massless free residue does not determine their local inverse-propagator/contact completions. D367/370's exact Ward curvature still makes this a sharp target. Do not treat the leading-source cancellation as the physical half-order decision.

Reproduce via check_massless.py, checking radial scalar determinant expansion and integrated cancellation, current and longitudinal contraction, same-point spinor moments and θ⁴ exterior representation, and independent numerical stub integrals. 
