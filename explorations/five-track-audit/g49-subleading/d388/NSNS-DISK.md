# D388 — actual all-raised two-NSNS / two-BCC disk and cutoff-dependent cross Wick term

1 January 2027. **Restricted horizontal soft calculation and exact cutoff comparison, not the full two-wave physical hard vertex.** The target is the independent W=2 two-mark connected disk in D386 SOURCE-CENSUS: if its complete physical U,V coefficient survives, it can contribute directly to the enhanced source row without a separate bare holomorphic disk. Related D313/SCALAR, D385/DISK-EXCEPTIONAL, D386/AUXILIARY-SOURCE-MATCH supply a normalized one-mark benchmark, the actual auxiliary and one-mark vertical check, and a different pure closed-end finite-cut issue. The source inputs are the RNS pictures and twisted NS ground states in [SWY 2602.21281v1](https://arxiv.org/pdf/2602.21281v1), (2.14), Appendix A.25–31, B.1–3, the scalar screen of [Agmon et al. 2205.00609v1](https://arxiv.org/pdf/2205.00609v1), (A.28–30), and the direct raised ghost-dilaton in [Mamade 2612.39804v1](https://arxiv.org/pdf/2612.39804v1), (4.1–5). No claim of novelty or specialist verification.

## 1. Physical soft chart and real measure

Take the two conjugate mixed NS ground states at 0,∞ on the UHP, D3 on positive real axis and D(-1) on negative, with fixed local linear chart scales. Take two labelled closed scalar marks z=e^(iθ), v=bar z, w=r e^(iϕ), u=bar w, 0<θ,ϕ<π, r>0. The residual real dilation was fixed by |z|=1; the three real moduli are θ, Re w, Im w. Use the same finite null rays as D313, with a shared physical screen consisting of five DD and three ND directions perpendicular to both rays and their reflected momenta. Such a shared screen is achieved by choosing both momenta in the same complex two-plane spanned by one DD and one ND direction; it is a restricted physical regulator, not an assertion of all-angle equality. In exact zero-momentum compact cells choose identical tensor e proportional to the projector on that screen; the common normalization e=Π/√8 is suppressed in formulas below. Set h=0 first. Terms in the ordinary raised vertex containing q·ψ ψ are O(q) on compact separated positions, so only the bosonic derivative pair survives. Ground-state matter spin/twist normalizations multiply all displayed terms identically.

The two −1 picture BCC states already supply the disk total φ charge −2. The four attached raised closed halves have matter branch c∂X of φ charge zero and ordinary ghost branch γψ of positive φ charge; the latter cannot occur in this horizontal charge sector. This follows from the actual X₀ raising on c exp(−φ)ψ (the OPE c∂ξ cannot leave c²; the b and exp(2φ) terms give exp(φ)η). No other picture operation is inserted. Thus the full ordinary compact attached horizontal integrand is the bosonic Wick sum with the ordinary bc determinant, not a matter contribution selected from other surviving ordinary ghost branches.

The three antighosts may be supported on their moving punctures. For the two w coordinates, their contraction with c(w),c(u) gives determinant −2i up to orientation. For θ, c(z),c(v) contract with z′=iz and v′=−iv. The remaining three-c correlator with the fixed external c(0),c(∞) is linear in the remaining closed coordinate; therefore z′v−v′z=2i, independent of θ. The net real measure is a constant times dθ dRe w dIm w=dθ r dr dϕ. There is no position-dependent Jacobian to compensate a Wick numerator below. The marks are labelled, so no identical-state 1/2 is inserted in these stripped ordered form units.

## 2. Exact bosonic Wick sum

Suppress the common derivative normalization α′/2 per contraction, the factor 1/8 from the two screen tensors, and the common disk/external normalization. In one uniformly DD coordinate the doubled chiral current covariance is K_D(a,b)=1/(a−b)² before the right reflection; in one ND coordinate at h=0 it is

    K_N(a,b)=(a+b)/(2√(ab)(a−b)²).

The second expression follows directly by half-integer oscillator modes at the BCC: for |b|<|a|, K_N=(ab)^(-1)Σ_{n≥0}(n+1/2)(b/a)^(n+1/2), summed geometrically. Branches in the open UHP are fixed continuously; the product with its conjugate has no residual branch ambiguity. The DD right reflection is −1 and the ND D3-boundary reflection is +1. With two right currents their cross-product sign is +1 in either block.

In the stripped units the disconnected two single-mark pairings are the product of the D313 one-mark angular factors (overall factors from the doubled distance are immaterial to its vanishing finite part). Their angular integration at fixed independent endpoint cuts, followed by symmetric finite parts, is zero since

    (5−3 cosθ)/sin²θ = d/dθ[−5 cotθ+3 cscθ].

The covariant trace version replaces 5,3 by 6,4 and obeys the same identity with those coefficients. The radial disconnected integral is logarithmic and represents the unfixed scale ratio; at fixed radial cut its coefficient is zero in this factorized angular finite part. An independent simultaneous closed-collision cut must still be transported at the angular corners; no expression of the form 0 × an unregulated infinity is used.

There are two cross Wick contractions per direction, from pairing the upper-upper and lower-lower or upper-lower and lower-upper currents. Their sum for DD is

    F_D(z,w)=1/|z−w|⁴+1/|z−bar w|⁴,

and for ND

    F_N(z,w)=|z+w|²/(4r |z−w|⁴)
             +|z+bar w|²/(4r |z−bar w|⁴).

Only a single same-coordinate contraction can connect the pair; the screen coefficient multiplies these by 5 and 3, not by their squares. The ground-state spin/twist factor is unmodified at q=0. For the covariant trace, the same computation gives 6 and 4. In particular the cross term is not pointwise zero, even though the single-mark finite part vanishes.

## 3. Integrated cross term: two exact hard cutoff prescriptions

### Symmetric radial slab

In the angular sum the upper-half w integration and its image yield π times the full angular cycle at z=1. Let t=log r, retain |t|≥δ, r₀=e^(−δ). Inversion r→1/r exchanges the two retained pieces with the same measure. For 0<r<1 the angular integrals are

    ∫₀²π dφ/(1+r²−2r cosφ)² = 2π(1+r²)/(1−r²)³;
    ∫₀²π (1+r²+2r cosφ)/(4r(1+r²−2r cosφ)²)dφ
          = 2π/(4r)[2(1+r²)²/(1−r²)³−1/(1−r²)].

Including θ and radial measure, the exact integrals are

    I_D^slab=2π² r₀²/(1−r₀²)²=π²/(2 sinh²δ),
    I_N^slab=π² r₀(1+r₀²)/(1−r₀²)²=π² coshδ/(2 sinh²δ).

These give finite parts −π²/6 and +π²/12, respectively, after subtracting their common leading π²/(2δ²). The physical screen cross finite part is −7π²/12, and the covariant trace cross finite part −2π²/3. These are exact nonzero values of this *radial slab* prescription; they are not a physical nonzero local source.

### Circular closed-coordinate separation

An independent computation with a closed local circular excision gives a different answer. The image sum can be integrated on the whole w-plane before taking θ: use a rotation around 0 setting z=1. The two summands' own excised disks are |z−w|<ρ and |z−bar w|<ρ. Under the image integration each term is excluded in its own circular separation; the full common moduli domain would also have the other-term exclusions near a simultaneous angular corner. The calculation here is the separate cross-term finite part, not that corner completion.

Then

    F_D → |∂_w f_D|²,   f_D=1/(1−w),
    F_N → |∂_w f_N|²,   f_N=√w/(1−w).

The second identity is exactly the ND oscillator covariance above. Since Δ|f|²=4|f′|² for either holomorphic branch, Green's formula expresses the integral on |w−1|≥ρ as one quarter of the circular boundary flux. The branch-cut contributions for f_N cancel because |f_N|²=|w|/|1−w|² is a single-valued function; puncture 0 has vanishing flux O(ρ) and infinity also vanishes. For DD, |f_D|²=ρ⁻² around the excision, so the result is π/ρ² exactly. For ND,

    average_φ |1+ρ exp(iφ)|/ρ² = ρ⁻²+1/4+O(ρ²).

The constant 1/4 drops from its radial derivative. The integral is π/ρ²+O(ρ²), again zero finite part. Including the θ factor π gives I_D^circle=π²/ρ² and I_N^circle=π²/ρ²+O(ρ²), with both finite parts zero. This is an explicit cutoff-dependent difference between radial-angular slabs and local circular excisions, not an arbitrary polynomial contact chosen to force zero.

A physical common subtraction must equate complete source/sewing changes when the excision shape changes; neither isolated untransported number is the canonical matched coefficient. In particular the nonzero slab number cannot be combined with a circular local seam to infer nonzero E. Independent corner diagrams, where the two collision images approach the same boundary mark, and the actual UU/UV soft polarizations still have to be included. The circular computation provides a completely evaluated zero result for the *separately excised regular cross Wick integral*, and a concrete finite shift for testing its missing completion.

### Common endpoint losses and uniform nested collar removal

The independent DD calculation in D388 (projection agent) checks the actual common domain with v=Im z, closed excision e=α v and open strip cutoff d=β v, α+β<1. For fixed z its cross integral is

    π/e² − π e²/(4v²−e²)² − (π/4)[(v−d)^−2−(v+d)^−2].

Thus for fixed collar ratios the subtracted DD remainder is a multiple of v⁻², has zero outer angular finite part, and checks independently the separate-image calculation above. The lower boundary circle at zbar is accounted through the same image term, not treated as a separate physical hole inside the UHP.

One can control the ND difference without assuming uniformity at θ=0,π. Pointwise, for each appropriate direct or reflected distance,

    ||z+w|²/(4r)−1| ≤ |z−w|²/(4r),
    |F_N^direct−F_D^direct| ≤ 1/(4r|z−w|²).

The first inequality follows by writing the numerator as the difference of (r−1)² and 2r(1−cos arg(w/z)), and the denominator as their sum. In the common additional image-loss disk |w−z|<α v, image distance is at least (2−α)v and r≥1−α, yielding the uniform loss bound

    π α²/[4(1−α)(2−α)²].

For the strip 0<Im w<β v, the r≥1/2 part of the difference is bounded after integrating the real coordinate by a constant times π log[1/(1−β)] for the direct term, and by π log(1+β) for the image. The r<1/2 part has distance ≥1/2 and integrable 1/r; its band integral is O(β[1+|log β|]) uniformly since d=βv≤β. These bounds hold independently of θ, including the angular BCC collision. The local-circle separate ND−DD flux difference was O(e²), also uniform because |z|=1. Thus after the explicit DD homogeneous endpoint subtraction, common domain image-hole and band losses in the ND−DD remainder vanish uniformly as α,β→0. This strengthens the circular cross FP0 to this nested shrinking common collar prescription, not an arbitrary fixed-stub prescription or a proof of the physical finite gluing terms.

For the disconnected pairing write P(w)=(D−N cosϕ)/(4(Im w)²), D,N=5,3 or 6,4. With symmetric |w|<L and y_w>d the cosϕ term is odd in Re w and integrates to zero. The inner integral is exactly

    D/4 [2√(L²−d²)/d + 2 arcsin(d/L) − π].

After subtracting the explicit 2L/d open band divergence at fixed θ, the constant −Dπ/4 multiplies the zero angular finite part of P(z). The extra common hole loss |w−z|<α v can use cosϕ=cosθ+O(α v²) uniformly for α<1/2: the gradient magnitude of x/r is |y|/r², bounded by O(v) inside that disk. The leading product loss is an α-dependent O(α²) constant times (D−N cosθ)²/v²; its angular finite part is O(α²) since cos²θ/v²=csc²θ−1 and the linear cosine term integrates antisymmetrically. The residual product loss is uniformly O(α³). Both vanish as the same collar ratios shrink. The disconnected calculation therefore has a controlled nested common-cut zero as well. A different absolute hard cutoff without the corresponding band/outer W∞ subtraction need not give that zero. The independent D388 tail Möbius collar calculation supplies another local closed puncture cut and explicitly tests its near-boundary scaling.

## 4. Covariant ghost-dilaton direct raised representatives

For a constant covariant trace mark the ordinary matter screen is the six DD + four ND trace. Its raised ghost-dilaton counterpart is the actual (0,0) state of Mamade (4.1),(4.5), checked in D386 EULER-ANNULUS. As already shown there, the non-bc remainder has positive φ charge and cannot contribute alongside other attached positive-φ branches with the two BCC fields at φ=−2. The bc portion is the difference of chiral c∂²c terms.

In the current chart choose every mark's regular local linear map with fixed slope and translating center. All position antighosts contract c but not ∂²c because the Schiffer vector is constant in that local coordinate. If the ghost mark sits at z, θ removes its c and the other two antighosts remove the ordinary w,u pair. The residual ghost correlator ⟨c(0)∂²c(z)c(∞)⟩ is ∂z²(const z)=0, and similarly for v. If the ghost mark sits at w, the two w-position antighosts cannot both contract the single surviving c in its chiral c∂²c; ∂²c gives no contraction and the other punctures are fixed under those variations. For two ghost marks at most two of the three position antighosts can contract. Thus both the mixed trace-ghost and double ghost horizontal forms vanish identically on this translating chart. This is the actual ghost-sector check at zero momenta, not a statement that ghost-dilaton globally decouples: nonlinear local germs, PCO transitions, and sewn lower primitive forms are exactly the mechanism computed in D385/D386 and are absent by construction here.

The constant-background kinetic check has canonical Euler exponent χ−N_open/2=1−1=0 on an isolated two-open disk at fixed h; at h=0 the quadratic action vanishes. With fixed M and relative separation, h varies and the first derivative agrees with the actual D385 linear-h source. A second constant variation at h=0 is likewise zero in that kinetic model, consistent with the separated circular finite parts above. This is a useful benchmark and not an identification of arbitrary propagating ordered soft vertices with constant-background variations. In particular the overlapping image-collision and lower-cell primitive terms must still be matched to the physical subtraction to make this a source theorem.

## 5. Normal DD stretched source check

At a compact separated point with equal stretched weights h=α′l²/4, normal DD exponential sources shift the normalized currents by mean m_a(x)=λ_a/x, Σ λ_a²=2h. In the screen of D385 l belongs to the DD projection. Wick expansion of the quartic insertion has four terms with a cross covariance and two means, and one product of four means. The first two types are O(h) and O(h²), respectively, after factoring the common chart multiplier. No bare W=2 term arises this way at strict coincidence. More explicitly the connected linear-h numerator in the normalized current units is

    2λ² Re[1/(bar z bar w (z−w)²)
             +1/(bar z w (z−bar w)²)],   λ²=Σ λ_a²=2h.

The image procedure reduces its integral to 2πλ² Re∫ d²w/[bar w(1−w)²]. With the symmetric slab, the angular integral vanishes separately at every r≠1 by the Fourier Laurent series of e^(iφ)/(1−r e^(iφ))². For circular excision at w=1, integration by parts uses ∂_w(1/bar w)=πδ²(w). The local boundary contour of 1/[bar w(1−w)] at w=1 gives zero: its Laurent terms have strictly nonzero angular mode after dbar w; the outer boundary vanishes. Thus the circular integral is −π and the linear-h cross FP is −2π²λ²=−4π² h in the stripped convention, while the slab value is zero. This additional explicit difference is consistent with local shape dependence, not a surviving half-order piece under a regular light-mode power count. The h=0 Wick constants, not this h correction, are the immediate W=2 two-wave candidate. Extending the h power count to inverse regulated momentum/source propagators or a nonuniform threshold region is not justified by this compact calculation.

## 6. Nonuniform ordered soft tests: actual closed collision OPE and open-source caveat

The q=0 chart alone does not authorize exchanging the ordered propagating soft limit with an integration over closed or open poles. Here is a direct check of the most immediate closed collision and the precise failure of a naive D3 strip inference.

### Regular separated closed collision

Use the actual chiral matter vertex of D313 in the shared transverse screen,

    J_i(p,z)=[i∂X_i+(α′/2)(p·ψ)ψ_i] exp(i p·X)(z).

Take the first wave p=t p₀→0 at fixed generic nonzero null k with p₀·k≠0 and p,k orthogonal to every screen direction. Work in a small circular local coordinate s=z−w with the common reflected collision simultaneously sbar=v−u; keep both marks away from every boundary and BCC point. Local ND twisted propagators have the same leading singular OPE as DD propagators and their square-root factors expand as 1+O(s²) for the bosonic covariance; they cannot produce an extra O(s⁻¹) term in that covariance.

In the holomorphic collision the derivative/exponential cross contractions vanish by screen transversality. The boson double contraction, including the derivative of the p exponential at w+s, has simple-pole coefficient proportional to δ_ij p·i∂X at w. The two-fermion-current single contractions are proportional to p·k times ψ_iψ_j or to δ_ij(p·ψ)(k·ψ); the cross contractions p·e_j and k·e_i vanish. Each is O(t). Their double contraction is proportional to δ_ij p·k; its Taylor simple-pole coefficient remains O(t) or smaller. There is no simple negative-power coefficient O(t⁰). The same holds for the reflected antiholomorphic collision with momenta Dp,Dk. Thus the massless closed singularity has numerator O(t²) in this chart. Since its denominator is proportional to α′ p·k=O(t), its contribution after the radial closed pole integration is O(t), as long as the lower mixed disk at total momentum p+k approaching fixed k is bounded.

More explicitly in the common analytic continuation the double-pole-squared radial integral has denominator α′p·k−2, regular near zero; the mixed simple/double products have nonzero angular spin and vanish on the small circular annulus. Taylor descendants which become massless singularities also carry one factor of p per chiral half, as just counted. The massless numerator suppression itself uses no integral of a fermion cross term at q=0. A common finite hard subtraction excluding the entire long massless strip preserves this conclusion for the isolated, separated closed channel. At the boundary or BCC overlap the local charts and lower amplitude can violate boundedness; no uniform global bound is asserted. A representative change with inverse soft momentum is also excluded from this power-count proof.

### Ordinary D3 open endpoint: the hidden physical-screen gauge defect

Previous D345 JOINED §3 derives a regular physical covariant transverse-open source V_a=q_a q_parallel² F(q_parallel²) through the genuine on-shell conversion selection rule and analyticity. Its retained 1/q_parallel² propagator leaves O(q). That is a strong result **in the regular gauge-covariant continuation** specified there.

The current shared screen should not simply be substituted into its off-shell proof. In the finite null ray choose a reference ℓ=Dp/(p·Dp), where D is reflection with DD sign −1, ND sign +1; p·Dp=2p_parallel². The screen projector excludes the two directions spanned by p,Dp, so tr(eD)=(-5+3)/√8=−2/√8. The tensor is finite along p=t p₀ but its reference description is singular on the generic p_parallel²=0 locus used in D345's analyticity inference.

Indeed compute the actual isolated lower D3 one-NSNS / one-transverse-open disk in the symmetric open-at-0, closed-at-i,-i convention, with the PCO on the open. The two -1 picture closed matter halves saturate φ charge; the raised open ghost branch is excluded. The reflected closed fermion trace is tr(eD)/(2i). The raised open derivative contraction for a normal direction a is

    (α′/2)[p_D^a/(−i)−p_D^a/(+i)] = i α′ p_D^a.

The open fermion-current contribution contracts an antisymmetric two-index structure with symmetric eD and vanishes. Thus the ordinary off-shell screen amplitude is proportional to p_D^a tr(eD), which is nonzero, with no additional p_parallel² in this chart. For a tangent photon the same exponential contraction uses the plus sign and is zero; a single Ramond external open state is excluded by fermion parity. This is a direct lower-vertex test and precisely explains why attaching this screen vertex naively to 1/p_parallel² would produce a singular source, rather than establish the physically regular D345 statement.

It is not a counterexample to the physical on-shell supervertex or evidence for a physical E correction: it comes from the singular-reference off-shell screen continuation. At one mark and h=0 the lower mixed scalar-open WW cubic vanishes (D314); with a second finite-k spectator it need not vanish solely by SO(6), because k supplies a normal vector. Consequently this particular ordered double-soft open corner must retain and project the massless D3 strip using its **full** source, or transport to the regular covariant field frame with compensating contacts. One cannot declare it zero from the q=0 circle finite part, the physical on-shell pole exclusion, or the isolated h=0 one-mark lower vertex. The physical distinction between the source normalization and the ordinary off-shell screen is real even if their compact zero-momentum circle finite parts agree.

For a pure DD open arc the translation is a retained zero mode, not a standard 1/L₀; the exceptional ξ¹ is algebraic as in D386 AUXILIARY-SOURCE-MATCH. At the BCC corner itself the intermediate stretched mixed NS ground state is also retained. The actual one-soft W-pair disk of D385 DISK-EXCEPTIONAL gives a regular source of the form (Q−2h)H(Q) Z_h. If both actual sewn lower charts share this fixed-coordinate continuation, their ordered q→0 source coefficients are O(h); a single 1/h strip would leave O(h), not an h-independent W=2 contact. This conditional product bound is not permission to propagate the retained W zero mode in the hard region. It identifies the minimal source matching needed at that corner, distinct from the dangerous pure D3 gauge transport.

### The same D3 vertex in an arbitrary physical dilaton gauge

A fresh independent D388 tail derivation supplies the full regular polarization identity; the signs can be checked directly. Let e=(η−p⊗ℓ−ℓ⊗p)/√8, p·ℓ=1, ℓ²=0. The actual open momentum in the doubled chiral exponential is −2p_parallel. For a transverse-open index a, the derivative and fermion-current Wick terms in the common normalization used above are

    V_a = α′ p_a tr(eD)/2 − 2α′ p_parallel^μ e_{μa}.

The second sign follows from the two fermion pairings: contracting k·ψ ψ_a with ψ^μ(i) and Dψ^ν(−i) gives −k^μ D_a δ_a^ν+k^ν D_ν δ_a^μ, which equals 2 k^μ e_{μa} after the symmetric e contraction, k=−p_parallel. The transverse momentum conservation and open doubling give the indicated coefficient. Since

    tr(eD)=−4 (p_parallel·ℓ_parallel)/√8,
    p_parallel^μ e_{μa}=−[p_parallel² ℓ_a+(p_parallel·ℓ_parallel)p_a]/√8,

one obtains the exact cancellation

    V_a = 2α′ p_parallel² ℓ_a/√8.

The singular shared screen ℓ=Dp/(2p_parallel²) returns −α′p_a/√8 exactly, consistent with the preceding direct contraction. A regular gauge does remove the transverse-open pole residue: after 1/p_parallel² the remaining ℓ_a is the coordinate displacement from the graviton's longitudinal component. It need not be small along an ordered radial soft ray (p=t p₀ requires ℓ~1/t to keep p·ℓ=1); it is a gauge shift, not a physical scalar source.

This can be recognized independently in the linear Einstein-frame D3 DBI action. Its variation linear in a transverse embedding X^a and in a metric perturbation h is proportional, in momentum space, to i T_3[p_a h_parallel trace/2−p_parallel^μ h_{μa}]. Substitution of h=p⊗ℓ+ℓ⊗p yields −i T_3 p_parallel² ℓ_a. Thus the open kinetic inverse yields precisely the compensating diffeomorphism of the embedding. The Einstein-frame physical constant dilaton has no separate D3 tension variation. The ordinary screen's nonzero strip is accounted as that coordinate displacement; it cannot be counted as an extra local scalar force.

To transport this identity into the two-mark mixed amplitude the same diffeomorphism must also shift the D(-1) position and all fields/sources. The difference of the endpoint displacements is proportional to ℓ_a[e^(i p·X_D3)−e^(i p·X_D(-1))], which is O(|X_D3−X_D(-1)|) on a fixed radial ray. At coincidence it vanishes, but at nonzero separation its derivative changes the collective coordinate frame and measure. The common translation can also act on the phase of the other finite-k mark or hard sources (and is not separately suppressed if the instanton center is held fixed). It cancels on a momentum-conserving fully transported amplitude, not by dropping the two endpoint diffeomorphisms before imposing the common source projection. The exact lower vertex therefore locates the remaining sewing term: the induced coordinate-source variation of the *other marked mixed disk*, including its hard-center phase and relative coordinate/measure variation. On a regular local one-mark projected source written A(k;X3,χ)=exp(i k·X3) f(k,χ), the simultaneous embedding diffeomorphism changes its center phase by +i k·ℓ exp(i p·X3) A and its relative part by δχ·∂χ A. The Lie derivative of the scalar spectator wave is −i k·ℓ times the shifted-momentum source A(p+k). The leading 1/p center variation then cancels at χ=0, leaving a difference of the form k·ℓ[f(p+k,0)−f(k,0)] after extracting the common phase. If the common projected off-shell continuation of f is regular with f(k,0)=O(k²), this remainder is O(k²) after taking p→0 first along its fixed ray, then k→0. The actual on-shell one-mark D385 QH(Q) has that quadratic bound; SO(4)×SO(6) also excludes a linear momentum scalar at χ=0 in a regular covariant continuation. But f(p+k) here is an off-shell BRST/source variation rather than the original on-shell vertex. Likewise δχ=O(χ) acting on a regular f(0,χ)=O(h) remains O(h), and a bounded linear-response measure change multiplying f remains of that order. These are explicit sufficient local transport tests, not their proof: the actual common D379 fixed-M projected chain may also have source/BRST descendant terms, and transverse momentum conservation is not available merely by holding a D3 embedding fixed. The exact induced wave-shift and collective-source variation has not been evaluated there. No independent physical U,V contact follows from the isolated pure D3 gauge conversion.

## Decision

The regular ordinary all-raised zero-momentum NSNS×NSNS sector has been calculated in an actual three-modulus W disk chart. Its compact horizontal cross integrand is nonzero; separate circular cross finite parts vanish in both the physical screen and the covariant trace, while a symmetric radial slab produces explicitly nonzero, computably different finite constants. The ordinary ghost branches are excluded by φ charge, and the raised covariant ghost-dilaton horizontal terms vanish in the translating local chart. The disconnected product has zero iterated one-mark angular finite part; the common cut losses vanish in a controlled nested shrinking-collar prescription. The isolated separated closed pole has a suppressed ordered physical-screen numerator, and the exact pure D3 open vertex is a pure diffeomorphism after its kinetic inverse. This does not complete the W=2 target: same-domain image collision corners, common closed-seam finite contacts, potential/physical RR and ordered finite-momentum wave limits, actual PCO transition chains and all exceptional auxiliary couplings must be transported before assigning either finite part to the physical local U,V coefficient. In particular the independent lower-cell source variations established in D386 cannot simply be pasted onto a different cutoff shape.

Reproducer: check_nsns_disk.py.
