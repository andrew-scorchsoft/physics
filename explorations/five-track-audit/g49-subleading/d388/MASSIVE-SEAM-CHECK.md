# D388 — independent massive-neutral open strip and exact bosonic level sums

**Status:** independent oscillator/BRST and open-channel regular-cut check of [PHYSICAL-PROJECTION](PHYSICAL-PROJECTION.md) §5 and [NSNS-DISK](NSNS-DISK.md). Not a new summed physical two-soft coefficient; no specialist review. The compact PCO square determines only representative transport, not the finite amplitude of the ordinary gapped multiplets.

## 1. Matter projector and free BRST pairing of the candidate

The actual neutral state in PHYSICAL-PROJECTION is the pure D(−1) NS operator `c e^−φ G_N/2`, where `G_N` sums the matter worldsheet supercurrent over the four directions which are ND relative to the companion mixed disk. It is an off-shell level-one string field at zero momentum, **not** a physical massless state. With dimensionless normalized oscillator states, set

    |H> = H_IJ α^I_(−1) ψ^J_(−1/2)|0>,   H=H^T,
    <H|H>=tr(H^T H),
    H_N=P_N/2,  rank P_N=4,   |O_N,m>=|H_N>.

The positive matter norm of O_N is exactly 1. The trace basis in ten dimensions is I_10/√10, the descendant proportional to `G_(−3/2)|0>`. The projector of H_N onto it equals I_10/5, leaving

    H_TL = P_N/2 − I_10/5,
    ||trace||²=2/5,      ||H_TL||²=3/5.

Equivalently for G_N without the factor 1/2 the traceless norm is 12/5. These are matter oscillator norms, not independent spacetime propagating degrees.

Explicit N=1 free-mode algebra at k=0 gives `G_(1/2)|H> = H_IJ ψ^I_(−1/2)ψ^J_(−1/2)|0>=0` for symmetric H, and `G_(3/2)|H> = tr(H)|0>`, using `[G_r,α_n]=−n ψ_(r+n)` and `{G_r,ψ_s}=α_(r+s)`. Thus the traceless matter H is a superconformal primary of weight 3/2 at k=0, while the trace descendant is not. Its standard picture-open state `P_H=c e^−φ |H_TL>` has L₀=1. For this primary the positive-supercurrent poles are absent, and the free BRST contour in SWY conventions gives simply `QP_H=−C_H`, `C_H=c∂c e^−φ |H_TL>` (the −L₀ conformal defect). Since b₀ C_H=−P_H and Q²=0, this pair realizes `{Q,b₀/L₀}=1` on the two states. The trace direction instead needs the additional ghost/descendant partners, not a projection onto this two-state primary pair. This is the concrete BPZ/BRST reason that an ordinary massive complete strip is not a new exceptional retained propagator. The pure D(−1) open state has no physical nonzero worldvolume momentum with which to move it onto a massive shell. As a separate representation check only, for first massive NS on a D3 worldvolume with timelike momentum, one could go to a rest-frame transverse 9-dimensional space, the screened ND tangent rank becomes 3 and the traceless projection `P_rank3−I₉/3` has squared norm 2 (or 1/2 for the divided-by-two operator); that is not a physical D(−1) on-shell exchange argument.

Trivial off-shell Q cohomology does not set the finite exchange to zero. For a closed source J=QK at L₀>0, `⟨J,(b₀/L₀)J⟩=±⟨K,J⟩` can be nonzero. Gauge-exact changes of the source alter the companion contact; they do not remove the corresponding gapped contribution before the complete cell decomposition.

## 2. Independent traceless-source projection within the stated raw matter word

The explicit lower vertices in PHYSICAL-PROJECTION use O_N=G_N/2. Their matter tensor coefficients generalize at zero momentum to symmetric diagonal H (or its orthogonal projector contraction): the pure closed-source OPE contracts `H:e` in the pure D(−1) reflection frame, normalized to `A(H_N)=+i tr_N(e)/2`. For the companion mixed cubic, each of the four ND real directions has individual bottom matter weight 1/8 (1/16 bosonic twist plus 1/16 spin). The radial supercurrent Ward relation gives 2 h_i=1/4 per direction and zero for the other six directions at h=0. In recover's **raw ordered matter phase**, with its chosen PCO factor −1/2, the lower source is

    A(H)= i H:e,       B(H)= − tr(P_N H)/(8 p²).

For H_N=P_N/2 the latter is indeed −1/(4p²), independently reproducing the displayed mixed cubic coefficient before its ordinary bc/φ and CP phases. These formulas are statements about this projected raw αψ sector; no assertion is made that a single component equals its full BRST-complete disk or the physical real-dilaton phase. The actual local map of weight one and the common BPZ normalization must be paired on the strip. The TL orthogonal projection of their product summed over a Frobenius-orthonormal basis is consequently

    Σ_TL A(H)B(H) = −i/(8 p²) [tr(P_N e) − (4/10) tr e].      (1)

This follows from `P_TL(H)=H−tr(H)I/10`, not from an assumed massive-state cancellation. On a physical rank-8 screen, the ND trace is generically not 0.4 times the total. E.g. if the tangent trace is 2/√8, the bracket is `(2−3.2)/√8`; if it is 3/√8 in the different NSNS-DISK shared-screen choice, it is `(3−3.2)/√8`. Both are nonzero. A full metric trace makes (1) vanish, but changing physical screen off shell requires the compensating source/ghost change in the rest of the complete amplitude. The trace and other oscillator/ghost sectors are not fixed by (1); no net physical sign or coefficient is inferred from the raw i. The residue of this single gapped channel is valid evidence against deleting massive states by an index or by their trivial soft BRST cohomology, not evidence of an independent correction to E.

At fixed physical soft momentum after the local subtraction, the L₀=1 level's strip split is `b₀(1−e^−L)` plus `b₀ e^−L` in dimensionless length L. Each actual source product (including the omitted trace and ghost partners) has precisely these complementary scalar weights. Moving L changes the two endpoint contributions by exact opposites; no standalone fixed hard finite contact can be assigned to the one unpaired piece. D388 ordinary two-soft computation includes this tower through the exact disk integrand; its excluded collar must include its complete sewn realization through the same PCO, state map and local plumbing coordinate. The one-wave residue A and B do not determine their independently marked second-wave contacts.

## 3. Actual all-level bosonic OPE on a pure open arc of the mixed disk

This calculation uses the exact all-raised NSNS q=0 cross kernels of NSNS-DISK, not a hypothetical constant scalar contact. Put one mark z=s+it, t>0, away from the real axis and BCC punctures 0 and ∞, the other w=x+iy with y→0 on a fixed compact pure D(−1) or D3 real segment away from x=0. Define A=(s−x)^2+t². For one DD direction

    F_D(z,w) = [(s−x)^2+(t−y)^2]^−2
              +[(s−x)^2+(t+y)^2]^−2,
    F_D(z,x)=2/A².

For one ND direction (whose twist on the disk is exact)

    F_N(z,w)=|z+w|²/[4|w| |z−w|⁴]+|z+bar w|²/[4|w| |z−bar w|⁴],
    F_N(z,x)=|z+x|²/[2|x| |z−x|⁴].                           (2)

At either open arc, the **regular** boundary OPE of the closed bosonic current pair contains `:∂X_N(x)^2:` (weight two); the doubled direct/image cross Wick matrix element of this actual neutral oscillator with the other source is exactly (2), including the reflected sign and two possible pairings. This is the bosonic component of the neutral massive sector just discussed, not a BRST projection onto a single physical massive multiplet. The identity singularity is a distinct self-Wick term. On a fixed compact segment |x|>x_min>0, t>t_min>0, both kernels have a convergent even Taylor series in y with radius at least `min(|x|,|z−x|)`. In the ND case use the analytic branch `|w|→sqrt(x²+y²)` and the two rational direct/reflected denominators. Thus the band omitted when imposing `0<y<d` is **exactly** the convergent series of odd powers starting with `d F(z,x)` at fixed x; no independent arbitrary constant is hidden in this regular pure-arc OPE. This is a local statement excluding its simultaneous BCC/other closed collisions, not a substitute for their matched corners.

There is an especially useful quantitative **all-level** test in the common DD direction, where the entire x integral is elementary for fixed z and d<t:

    ∫₀^d dy ∫_{−∞}^∞ dx F_D(z,x+iy)
       = π/4 [(t−d)^−2−(t+d)^−2]
       = (π/t²) Σ_(m≥0) (m+1)(d/t)^(2m+1).                  (3)

The leading term `π d/t³` is precisely d times the integrated neutral regular OPE `2/A²`. This is the same finite band loss already identified in NSNS-DISK's common-domain formula; adding it *again* as an independent postulated massive correction would double-count it if the exact disc domain includes the band. Conversely cutting it away requires the common lower massive strip and matching cell. For a local coordinate plumbing `d=λ e^−L+...`, the first term is exactly level-one falloff e^−L, with the normalization λ determined by the inherited local maps. At a simultaneous outer limit t→0 the series is not uniformly small for fixed d; the matched nested choice d/t=β gives the homogeneous boundary function `(π/t²) β/(1−β²)^2`. This reproduces NSNS-DISK's correlated-band control, not an arbitrary absolute stub finite part. Nothing in this OPE forces the actual physical two-source remainder in a different cutoff to be identical without matching.

A different exact open-channel generating function from the same full disk is worth distinguishing. Radial quantization around the BCC at 0 gives `K_D(1,w)=Σ_(m=1,2,...) m w^(m−1)` and `K_N(1,w)=Σ_(m=1/2,3/2,...) m w^(m−1)` (choose the actual branch). Squared kernel angular integration projects equal modes; with the θ factor and radial inversion used in NSNS-DISK, the exact slab is

    I_D(δ)=2π² Σ_(m=1,2,...) m exp(−2m δ),
    I_N(δ)=2π² Σ_(m=1/2,3/2,...) m exp(−2m δ).

The first ND level contributes exactly `π² e^−δ` in this radial **mixed BCC open channel**, while the DD first term is `2π² e^(−2δ)`. These reconstruct the full geometric sums π²/(2 sinh²δ) and π²coshδ/(2 sinh²δ). The radial cut is not the pure-neutral open arc O_N channel: attributing the ND first radial term to that pure D(−1) neutral state would be wrong. Both are actual all-level expansions of the compact bosonic disk, illustrating why a subset of massive states can have a nonzero contribution even when one completed finite-part scheme gives zero. The complete physical multiplet, local coordinate PCO transport, exceptional and finite-momentum conversion still decide the matched two-source answer.

## Decision

There is a nonzero independently reproduced ordinary traceless αψ projected lower-source component, with a conventional gapped BRST pair and an explicit complete regular-band generating function in the actual NSNS disk. Neither off-shell contractibility nor exact QW vertical-square compensation sets its finite physical contribution to zero. Its *ordinary bosonic compact counterpart is already part of the exact disk*, so a lower-strip completion must add the complementary **excluded** domain with the full source-labeled states—not append O_N to an already integrated full cell. The actual two-wave marked residues, trace/ghost partners and common motion of all retained/exceptional/physical-source cutoffs remain undetermined. No full E or c_half determined.

Reproduce: `check_massive_seam.py`.

### Independent PCO-section reconciliation of the apparent factor of two

The level-one issue in recover's raw lower product is resolved in the actual common section. In the one-W-raised section use the same BCC normalizations and ND spin average as D313/SCALAR and D385/DISK-EXCEPTIONAL. Set `z=e^(iθ)`, `v=e^(−iθ)` and

    A=(z+v)/(2√(zv)),
    <J(z)J(v)>=(α′/2) A/(z−v)^2,
    <ψ(z)ψ(v)>=A/(z−v).

The matter supercurrent Ward variation in the stated radial word is `√(2/α′)<JJ> − √(α′/2)∂_v<ψψ>`. Differentiating the denominator cancels the first term, and `∂_v A=(v−z)/(4v√(zv))`, leaving precisely `+√(α′/2)/(4v√(zv))` in the recovered word. In DD A=1, so this contribution is absent. The two ordinary matter PCO factors in the chosen word multiply by `1/(2√(2α′))`, leaving `1/(16v√(zv))`; the bc angular factor `2izv` gives `+iz/(8√(zv))`. Averaging the reflected choice at the other closed half gives `i cosθ/8`. All displayed signs use the same ordered bc/cocycle word as the horizontal fully-raised calculation; an overall common phase is not being fixed anew.

For D,N the DD and ND screen ranks and common `/√8` polarization, the fully-closed-raised density in these units is `i(D−N cosθ)/(8√8 sin²θ)`, while the recovered raised-W component is `iN cosθ/(8√8)` (closed mark PCO on the other half, averaged). The difference is the exact derivative

    ∂θ { i [D cotθ − N cscθ + N sinθ]/(8√8) }.

This verifies the actual representative displacement, rather than inserting a mysterious symmetry factor in the massive propagator. Both angular finite parts vanish with the same endpoint/derivative prescription, but their regular densities in an open plumbing coordinate differ. To compare that coordinate precisely, SWY B.1 gives the neutral puncture f3(w)=(w−2α)/(2w); applying the Möbius map `f(s)=s/(1−s)` putting the mixed BCCs at 0,∞ converts f3 to `(w−2α)/(w+2α)` (neutral center −1, derivative b=1/α). In the pure lower disk use the given linear local open derivative a and closed point i; the inherited sewing puts w=i a q for real q. This Cayley map lies on the unit circle and gives exactly `t=tan[(π−θ)/2]=ab q/2`, not merely the first term of a coordinate relation. At the pure DD endpoint θ→π, the raised-W density has regular q^0 value

    −i g_s N ab/(8√8),

with the same scalar normalization g_s and sign convention of the angular word. For the mutual physical screen N=2 this is `−i g_s ab/(4√8)` (magnitude κab/(2π√8) with g_s=2κ/π), exactly the independently calibrated neutral O_N raw product and unit L₀ inverse in recover's same-section calculation. Comparing instead to the closed-raised coordinate density gave the apparent half magnitude, but that is a different PCO section with the displayed nonzero vertical derivative. There is no additional universal 1/2 in the propagator inferred here, and no independent massive finite term to add to the exact disk. This is a chosen regular one-soft massive matter component and its actual local-coordinate transport, not an evaluation of all second-source joins. The same vertical/contact transport is required before comparing separate two-soft finite prescriptions.
