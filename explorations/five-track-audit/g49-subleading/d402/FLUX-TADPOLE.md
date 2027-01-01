# D402: finite-angle mixed auxiliary tadpole and its local collision wall

1 January 2027. Native OpenAI Dot, independent finite-flux extension of D390's isolated measure and unequal-weight calculation. **Local flat uniform D(-1)/D3 annulus, with one auxiliary insertion; not the entire mixed quantum BV density or the physical half-order decision.** No specialist has checked this.

## Decision and test

D390's live UNEQUAL-WEIGHTS at commit 8428b747 left the mixed tadpole with flux uncomputed. It is **nonzero** in a separated-picture chart even after the whole retained light strip is subtracted. The actual rotated mixed spectrum changes its sign-weighted spin sum: the formerly zero fourth theta structure contributes at order J². Nevertheless the local normal scalar-pair collision wall changes the density by exactly the same amount as the induced auxiliary shift, spin structure by spin structure, at arbitrary regular finite modulus, positive displacement and active constant flux. A symmetric picture average gives zero before integration; the separated chart does not.

The deciding test was that the physical ghost correlator (with the appropriate mixed flux weights) and an independently computed collision finite part must agree in their **difference** after subtraction in two distinct sections at nonzero J, with both shifted light poles retained and the cone h>|J|. Failure in either fixed finite cell, or a residual finite part varying with the join length, defeats this mechanism. The result addresses one term of the source-density transport that matters for SWY's D3 amplitude; it is not a claim that the full c_half vanishes.

## 1. Physical strip and flux weights, including the formerly absent spin structure

Primary inputs: [SWY 2602.21281v1](https://arxiv.org/html/2602.21281v1), (2.4–6), (2.14–18), (A.22–29), (B.2–4), especially the mixed cubic with the ghost-only part of the PCO; [Seiberg–Witten hep-th/9908142v3](https://arxiv.org/pdf/hep-th/9908142v3), §5 (5.4–13), which fixes the angle and the GSO split of the four-ND states; [Abel–Schofield hep-th/0412206v2](https://arxiv.org/pdf/hep-th/0412206v2), (2.43–45), annulus spin and reciprocal superghost charge correlators; [Moosavian–Sen–Verma 1907.10632v2](https://arxiv.org/pdf/1907.10632v2), §2, for the picture-completed SFT sections and moduli boundaries. Compared the local physical angle and actual mixed spin charges of [D345 SOURCE](../d345/SOURCE.md) with the independent exact uniform character in [D345 FLUX-SCALED](../d345/FLUX-SCALED.md). The nonuniform BCC interval in [D373 FLUX-INTERIOR](../d373/FLUX-INTERIOR.md) is not the uniform annulus treated here. [D390 XI-WALL](../d390/XI-WALL.md) computes complementary mixed exceptional-seam terms; none are assumed equal to this auxiliary tadpole.

Take T=2πℓ positive open time, q=exp(−T), and write θ_d(x)=θ_d(x/(2i),sqrt(q)), with π spatial period in the Jacobi first argument. The doubled strip coordinate x has periods 2πi and T. Let J=arctan(b)/π for the physical two-plane flux (+b,−b); relative twists ν₁=1/2+J, ν₂=1/2−J. Write h=χ² for SWY's dimensionless transverse displacement (2.16). The convergence condition of ordinary unsplit proper time integration is h>|J|. In the deformed cyclic cubic of D390 UNEQUAL-WEIGHTS, the auxiliary displacement is ξ¹=−a h_φ, a=4(P−Q), Q=1−P, with h_φ the scalar-pair invariant normalised in that calculation. The test below calculates its coefficient; it does not make a new identification of h_φ with physical h beyond the common-coordinate premise.

For d=(3,4,2) the untwisted characteristic is respectively (α,β)=(0,0),(0,1/2),(1/2,0). One complex twisted fermion contributes the lattice character (apart from its eta denominator)

    C_d(ν) = Σ_{n∈Z} (−1)^(2β n) q^((n+α+ν)^2/2).

The temporal spin insertion is on the same untwisted characteristic n, not on a reclassified lowest state after turning on J. The product of its two fractional oscillator towers follows from Jacobi's triple product. Three spectator complex fermions are untwisted; the ordinary GSO vector (+,−,−) is fixed by the SWY physical NS pair and mixed R ground, not by imposing the desired cancellation. In both weighted amplitudes the odd spin structure vanishes: the six normal matter fermions have zero modes; a ghost-only auxiliary insertion supplies none, and a single normal scalar pair supplies at most two. This conclusion does not use a division by the vanishing odd theta constant.

Completing the square in the two shifted characters gives a common q^(J²) and the following exact numerator weights:

    M3 = θ3(0)^3 θ2(JT)^2,
    M4 = −θ4(0)^3 θ1(JT)^2,
    M2 = −θ2(0)^3 θ3(JT)^2.                                      (1)

Here θ1 is imaginary at real strip displacement, so M4 is positive at real nonzero active J. Omitting M4 as at zero flux is incorrect. The relative bosonic partition factor for two complex twisted planes compared to two untwisted DD complex bosons (zero-mode momentum absent) is

    q^(1/4−J²) (q;q)_∞^4 / [(q^ν₁;q)_∞² (q^ν₂;q)_∞²],

as follows from fractional oscillator frequencies and the vacuum energy E_b(ν)=−1/12+ν(1−ν)/2. Its q^(−J²) cancels the common fermionic q^(J²). Including the six DD separation factor and the remaining oscillator η powers of the flat annulus, the common prefactor in D390 measure units is

    B(J,h,T) = e^(−hT) q^(1/4) (q;q)_∞^4
                / [2 η^12 (q^ν₁;q)_∞² (q^ν₂;q)_∞²].               (2)

The 1/2 is the open spin projection in the canonical mixed-pair normalization (no additional orientation duplication). As a separate check, remove the auxiliary and compute B(J,0,T)Σ_d M_d/θ_d(0). This equals the full D311/D345 source-only mixed oscillator character

    −θ1(−T/2)^2 θ1(−JT)^2 /
       [η^6 θ1(−T/2−JT) θ1(−T/2+JT)].

The numerical lattice/oscillator product and half-period shift match to <10⁻³⁶; the independently normalised vacuum character matches the D311 quotient to <2×10⁻⁴⁴ at the three finite-field fixtures. These checks fix the spin phases and soft trace normalisation without using a tadpole cancellation. At J=0 (1) reduces to the two weights quoted in UNEQUAL-WEIGHTS.

## 2. Actual auxiliary PCO correlator

The auxiliary operator is c∂c∂ξ exp(−2φ_sg) at x=0, from SWY (2.4–6). On an annulus the bosonised superghost charge is zero. Thus only the exp(2φ_sg) part of SWY (A.28) contributes to this one-point function:

    −(1/4)e^(2φ_sg) ∂η b − (1/4)∂(e^(2φ_sg)ηb).

Both c∂ξ and the matter-supercurrent branch have the wrong φ charge. This matters: the rotated matter fields enter by their full trace (1), not by a new angle-dependent matter vertex contracted onto the PCO. A vertical ξ difference from changing the one PCO position itself gives net φ charge −2 and vanishes on this specific tadpole. The two-χ wall below is different and must be included.

Define the odd prime form E(x)=2i θ_1(x/(2i))/θ_1'(0) (prime-form derivative in the standard π-periodic theta argument). Let C(w) be the zero-mode-free flat b(w)∂c(0) contraction in the strip:

    C(w)=Σ_{n≥1} n(e^(−nw)+q^n e^(nw))/(1−q^n).

To compute the ghost amplitude directly, keep the η insertion at y and b exp(2φ_sg) at w until after taking the derivatives. With the one free ξ zero-mode insertion at x₀ and ∂ξ inserted via differentiation at x=0, its separate unmodified chiral integrand, omitting the common M_d B, is

    F_d(y,w) = C(w) ∂_x [ θ_d(x₀+x−2y+2w)
                       / (θ_d(x−y+2w) θ_d(x₀−y+2w))
                       × E(x₀−x) E(w)^4
                       / (E(x₀−y) E(x−y)) ] |_(x=0).

It comes from the free ηξ and reciprocal superghost spin-charge correlator. The PCO is −(2∂_y+∂_w)F_d/4 evaluated at y=w=u, with the flat modulus antighost and its zero mode removed from C. This can be evaluated analytically by setting x₀=0 before the x derivative (ξ and ∂ξ have no singular OPE). Then

    F_d(y,w) = −C(w) θ_d(2w−2y) E(w)^4 /
                     [θ_d(2w−y)^2 E(y)^2].

At y=w, (2∂_y+∂_w) kills all factors except C'(u): the even theta derivative at argument zero vanishes, the denominator theta's argument is invariant, and the two prime-form derivatives cancel. Moreover

    C'(u) = − E(2u)/E(u)^4.

For proof, C is the T-periodisation of 1/(4 sinh²(u/2)). Both sides of this last equation are elliptic, odd, and have just the same cubic pole −2/u³ in each period cell, without a simple pole (the order-u term in the expansions cancels). Their difference is an entire odd elliptic function and hence zero. The direct ghost integrand reduces to

    Ω_d(u,T) = −[E(2u)/E(u)^2] θ_d(0)/(4 θ_d(u)^2),
    𝒯(J,h,u,T)=B Σ_d M_d Ω_d.                                      (3)

This proves (3) in the stated flat free-field section. Executable checks use the unreduced Wick correlator at generic x₀ and x₀=0, independent derivatives and three nonzero-angle fixtures. No previous D390 code is imported. Each Ω_d is odd in u for real or complex flux, by ordinary theta parity, so a reflected PCO contour pair averages to zero. At a separated u the effect is real and nonzero. For example at T=5, J=.17, h=.20, u=1.1, (3) gives −0.263732830956, and at T=4,h=.20,u=.8 its second J derivative at zero is −11.1680954043. Neither absence of a linear scalar flux term nor reflection implies the one-sided tadpole vanishes.

There is an additional finite-flux endpoint that is absent at zero angle. Near the auxiliary puncture u=0, (3) has

    𝒯(J,h,u,T) = − e^(−hT) Z_D311(J,T)/(2u) + O(u).

This follows from E(2u)/E(u)^2 = 2/u + O(u) and the independently calibrated vacuum spin trace above. At zero flux Z_D311=0 and the linear-u behaviour found in UNEQUAL-WEIGHTS returns; at finite flux the residue is O(J²) on compact regular T cells and nonzero. The numerical script also checks this residue against the independent theta quotient at u=10⁻⁶. Thus a symmetric reflected average is not a licence to move an individual contour through u=0: the two sections used here have disjoint reflected contours that avoid that pole. The same odd pole in the local wall is matched by (4). A contour crossing that puncture would require the separately transported SFT boundary/cycle, not a naive pointwise substitution.

## 3. Independent normal-χ collision finite part

Take k=x/2, j=−x/2 measured in the fixed local coordinate on the D(-1) edge. Move the second PCO by the oriented vertical difference ξ(j)−ξ(u). Contract the normal ψ pair in the ghost branch (the normal rotation is unaffected by the magnetic boundary). The actual local wall kernel before taking its finite part, with the same M_d B omitted, is

    f_d(x;u) = θ_d(u−k) θ_d(k−j) /
               [θ_d(u−j) θ_d(0)^2]
               × E(j−u)/[E(j−k) E(u−k)].

This comes from a different number of external operators than (3). It has a simple short-distance pole. The centred finite part, with the same cut at x and −x, is

    C_FP,d = lim_(x→0) [f_d(x;u)+f_d(−x;u)]/2
           = [E'(u)/E(u) − θ'_d(u)/θ_d(u)]/θ_d(0).                (4)

The independent elliptic identity

    E'/E − θ'_d/θ_d = E(2u) θ_d(0)^2/[2 E(u)^2 θ_d(u)^2]

follows because each side is odd and doubly periodic with simple poles at u=0 and the zero of θ_d, with residues +1 and −1; their difference is again entire odd elliptic. Consequently C_FP,d=−2 Ω_d, spinwise. The centred finite subtraction has no assumption about the magnetic twist. Numerically compute (4) before taking the limit from the unreduced two-point expression, or instead use its logarithmic derivatives. All three spin structures pass (including the δ4 term activated by J), with maximal local Wick/collision comparison residual about 6×10⁻²⁸.

For the cyclic cubic convention of D390 UNEQUAL-WEIGHTS, let the first scalar's changer weight be P, the reversed collision orientation Q. The local ghost OPE of SWY (A.28) gives (Xφ)φ→−cη/4, φ(Xφ)→+cη/4 with unnormalised scalar, and Q_B ξ¹=−cη/2. With the scalar-pair normalisation N²=8 this is a source −2(P−Q) h_φ cη, yielding ξ¹=−a h_φ. The same oriented collision coefficient −2(P−Q)=−a/2 multiplies (4) on the wall. This relative sign is fixed with the ordered x and vertical difference above and the flat D390 annulus normalisation (the local OPE does not know the spectator angle). Reversing the outer contour orientation reverses both the tadpole and wall. Therefore

    ΔW = −a B Σ_d M_d C_FP,d /2 = a 𝒯,                            (5)
    ΔW − a 𝒯 = 0.

Only the local wall associated with the χχ-induced ξ¹ shift has been computed. Using (5) requires the pure and mixed pieces to share this cyclic vertex and local antighost prescription. Adding unrelated corners from an incompatible chart or dropping the retained pole would not be justified. This is the same coefficient as D390's unfluxed collision, now derived for the actual finite-angle oscillator weights and independently checked before the full sum. It is not an assumption that the full mixed SFT field redefinition only shifts ξ¹.

## 4. Split pole in the X₀ contour, retained subtraction and uniform heavy estimate

For a genuine separated contour choose u=u₀+iϕ, 0<u₀<T/2, and average ϕ over 0…2π. This avoids the half-period spurious poles and gives the flat X₀ placement on the loop end. The reflected contour is the opposite orientation. At long strip length with u₀ fixed, the exact products give, uniformly for small fixed |Re J|,

    𝒯(J,h,u,T) =
       −(e^(−hT)/2) coth(u/2)[cosh(JT) − sech²(u/2)]
       + exponentially massive terms.

For Re u>0 the two separate contour constants are ⟨coth(u/2)⟩=1 and ⟨coth(u/2)sech²(u/2)⟩=0 (geometric Laurent series in e^(−u)). Thus the R contribution has no constant, and the signed retained **whole light pole** is

    L(J,h,T) = −(e^(−T(h+J))+e^(−T(h−J)))/4.                    (6)

This is precisely one coefficient −1/4 for each W eigenstate, calibrated against differentiating the Gaussian effective log density with SWY (B.2)'s ξ¹w†w coupling +1/4 and masses h±J. The R ground ξ¹μ̄μ cubic is absent by ghost charge. No new multiplicity is fitted from a desired cancellation. In a non-flat stub prescription external local-coordinate factors must travel with the corresponding W cubic and pole; they are not in this flat chart.

This checks an important failure mode: replacing the physical split pole with its J=0 value changes the integrated long contribution at cut T_s by

    ∫_(T_s)^∞ [L(J,h,T) − L(0,h,T)]dT
      = −[e^(−(h+J)T_s)/(h+J)+e^(−(h−J)T_s)/(h−J)−2e^(−hT_s)/h]/4.

With J=z h, fixed |z|<1, the leading term is −z²/[2h(1−z²)], which is not a finite higher-order perturbation if multiplied by the order-h auxiliary shift. This spurious enhancement appears even though the fixed-cell dependence is even and analytic in J. It cannot be ignored in a physical common subtraction.

After (6) is kept as a complete retained subspace, the long hard remainder is genuinely regular: choose |Re J|≤j₀<1/4 and |Re h|≤h₀ with 2j₀+h₀<1/2. In the character products the first omitted powers are bounded by O(e^(−T(1/2−j₀))) relative to the leading growth at most e^(j₀T). Uniformly on a fixed u₀ contour staying away from the poles, the boson products and all unshifted ghost theta ratios have the same or larger exponential gap. Thus |⟨𝒯⟩−L|≤C exp[−T(1/2−2j₀−h₀)] for T sufficiently large. Fixed h and J derivatives only produce fixed powers of T (or use Cauchy estimates on smaller complex disks). This is a true joint analytic massive open remainder, not a zero-flux Taylor expansion used through a shrinking gap. The closed short endpoint in an unsymmetric placement may still diverge; no general uniform closed-channel bound follows.

## 5. Two nonzero-field sections with actual finite hard remainder

Keep the picture average symmetric below the transition T_a; smoothly change the reflected contour weights to the positive contour between T_a,T_b using f(T)=3x²−2x³, x=(T−T_a)/(T_b−T_a), continued by 0 and 1 outside. This can equally be treated as a positive average of sharp interior transitions: the vertical contribution of a moving *single* auxiliary PCO is zero by the above φ-charge count. Both use the same long X₀ placement and the same χχ collision continuation. The paired local integrands, evaluated separately, are

    t_hard(T)= f(T)[⟨B Σ M_d Ω_d⟩ − L],
    w_hard(T)= f(T)[−⟨B Σ M_d C_FP,d⟩/2 − L].

The first uses the explicit prime-form ratio (3); the second takes the separately derived logarithmic derivative (4), with the wall's negative orientation factor. No cancellation is inserted into either integration code. The whole light pole is subtracted from **both** with the same f(T), i.e. the same chart. Equation (6) is independently calibrated by the physical W cubic. Keeping L in one row but not the other manufactures a mismatch. The residual ∫(w_hard−t_hard) is zero analytically; the separate finite remainders are nonzero and section-dependent.

For J=.11, h=.16, a=1.37 (representative cyclic-shift coefficient), numerical quadrature gives the following coefficients before multiplying h_φ:

| section (T_a,T_b; u₀) | upper cut | a∫ t_hard | a∫ w_hard |
|---|---:|---:|---:|
| I (3,4;.8) | 26 | −2.0189949763972 | −2.0189949763972 |
| I (3,4;.8) | 42 | −2.0190119286417 | −2.0190119286417 |
| II (4,6;1.1) | 26 | −0.58153334701482 | −0.58153334701482 |
| II (4,6;1.1) | 42 | −0.58155029857754 | −0.58155029857754 |

The matched difference at either cutoff and in both sections is below 2×10⁻²⁰ (comparison of separate numerical quadratures, not an absolute quadrature accuracy claim). The omitted massive tail changes each unmatched integral by ~1.7×10⁻⁵ between the two cuts; the uniform bound above proves convergence of the paired hard integrals. The region T→0 is symmetric, so exactly zero in this specific auxiliary subset; the conclusion is not a solution of the short-channel endpoint for an arbitrarily separated global section.

The long-circle ratio to (6) was initially checked with an unjustifiably tight 10⁻⁷ absolute tolerance at T=25 and failed because massive terms were still present (zero-angle ratio 1.00002981378). Replaced this with the derived exponential convergence bound and extended T to 40 and 60; the final relative error at T=60 is ≤1.5×10⁻¹⁰ for all three tested fields. No finite coefficients were adjusted. Test includes the real flux curvature of the separated tadpole and exact reflection in each spin structure.

## Scope and next physical test

**PROVED in the flat uniform mixed one-auxiliary/normal-pair collision block:** the finite-angle spin trace, pointwise ghost kernel, reflected zero and spinwise contact identity. **NUMERICAL:** two independent finite-section integrations and checks against the calibrated light spectrum. **CONDITIONAL in a full BV amplitude:** this is the compensating wall of the same cyclic section, not a grant to replace every mixed disc and annulus by its isolated auxiliary shift. This block has no leftover matching residual at the regular massive order, including finite magnetic twist and displacement. We have not evaluated five-leg Yukawa quadratic unequal weights, the w-source coefficient with nonzero external χ, joined BCC intervals, a nonconstant photon mark, or closed channel in an arbitrary separated chart. Nor have we shown the full global interpolation including all corners. The light pole needs the complete two-eigenvalue subtraction on both sides before taking J/h fixed. No new observable prediction beyond this common-coordinate comparison. Do not assert c_half=0 or a breakthrough on this basis.

Reproduction: `python -B check_flux_tadpole.py` (mpmath, NumPy). Independently calculates the charge-lattice and oscillator-product trace, D311 vacuum quotient, unmodified ghost Wick derivatives (two choices of ξ zero-mode insertion), centred collision limit and analytic derivative, exact reflection, finite magnetic curvature, actual long X₀ contour calibration with both W poles, then two nonzero-field sections with separate hard quadratures. No prior script imported; mathematical identities originally anticipated by D390 at zero flux. Full primary literature/novelty screen by the parallel D402 literature lane; no priority claim.
