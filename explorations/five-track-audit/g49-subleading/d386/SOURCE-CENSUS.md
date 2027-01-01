# D386 — physical enhanced-source census, pure connected disk cancellation and a projected cut test

1 January 2027. **New restricted physical exclusion and exact marked-cut identities, not a determination of the full E.** The main new result is that the actual *unadorned pure D(-1) connected opposite-chiral two-scalar disk* has a nonzero ordinary finite piece, canceled by its correctly matched Sen-gauge exceptional exchange. This closes a topology which cannot be removed merely by the vanishing of the isolated anti-holomorphic one-point disk. I also derive a concrete nonzero false half-order source contribution that would survive an endpoint-only or averaged-source test in the actual retained D379 strip. No specialist review.

## 1. Actual pure connected opposite-chiral disk: ordinary horizontal plus exceptional

Use the pure D(-1) calculations of [Agmon et al., 2205.00609v1](https://arxiv.org/pdf/2205.00609v1), §2.3.1 (2.36–47), §2.4.1 (2.53–70), §6.3–6.4 (6.4–10), App. A (A.28),(A.35). These sources calculate the real two-axion/two-dilaton/axion-dilaton disk correlations and the exceptional Sen-gauge exchange explicitly. Their main result in §6.4 is the **same-chirality** connected `δτ δτ` contact and the N-point MRV constant. The opposite-chirality cancellation below is a direct inference from those published real components and their separately computed real-dilaton exceptional propagator, not a claim of a new computation of all those integrals or established novelty.

Write a,d for the author's real axion and NSNS dilaton vertex labels, with pure disk one-points a=i d. Set

    N = g_c² C_D = 64π⁸ α′⁴/y = π κ² y,
    U_phys=(a−i d)/√2,  V_phys=(a+i d)/√2.

The latter is the nonzero holomorphic disk, `A_V=4π i κ y` in (2.47). Division by the common closed scalar normalization κ gives D379's tangent U,V coefficient units. The symbols U,V here label physical waves, not an equality between arbitrary off-shell vertices and coefficient derivatives.

For p²=k²=0 and nonzero z=p·k in Agmon's string units, denote

    A = e_μν(p) k^μ k^ν /(√2 p·k),
    B = e_μν(k) p^μ p^ν /(√2 p·k).

The real components of the ordinary horizontal two-closed disk, (2.56),(2.62),(2.65), are

    M_aa = 4N I(z),
    M_dd = −4N [I(z)+1−A−B],
    M_da = 4N σ[I(z)−A],   M_ad = 4N σ[I(z)−B].

Here σ denotes their common mixed-component phase. The printed (2.62) displays no i, whereas substituting that printed phase into their same-chirality (2.66) looks inconsistent. I do not solve that potential transcription/convention issue or alter their formula: the opposite-chirality projection in the gauge below is independent of the **common** phase. The closed real operators are spacetime bosons, so the exchanged mixed component has the same overall phase in a consistent common orientation.

Choose paired transverse screens e(p) and e(k) using null references ℓ_p=k/(p·k), ℓ_k=p/(p·k), as is permitted by the ordinary physical NS polarization in (A.28). Then

    e(p)=e(k)=(η−p⊗k/(p·k)−k⊗p/(p·k))/√8,
    tr e=2√2,  e:e=1,  e(p) k=e(k) p=0.

This is a regular polarization tensor in the *ordered* soft limit p=t p₀, with fixed generic nonzero k and p₀·k≠0: both factors of t cancel between numerator and denominator. Then soften k along its fixed direction. The reference vectors themselves need not stay bounded, while the physical tensor does. In the D379 tangent-null comparison these can be chosen for the two bulk scalar legs. This is a choice of representative for the pure disk, not a proof of gauge-equivalent off-shell mixed collective-source insertions in every chart.

With A=B=0 the real cross amplitudes are equal; the antisymmetric contribution to U(p),V(k) vanishes exactly. In particular the potentially problematic common mixed phase drops out. Combining the two diagonal real formulas gives

    A_UV^ordinary = 1/2 [M_aa + M_dd + i(M_ad−M_da)]
                  = −2N = −2πκ² y.                              (1)

The common retained-open logarithmic integral I cancels before taking the soft limit. This is not a zero from merely declaring a pure U disk impossible! The ordinary connected opposite-chiral finite coefficient is nonzero.

### Common lower-cut and upper-end continuation

One can verify explicitly that no arbitrary finite subtraction of I has been used. At lower angular cutoff δ in the Agmon disk, for the first term of (2.64) define

    Jδ(z)= z ∫_δ^1 du (1−u)^(z−1)/[u(1+u)^(z−1)],
    Iδ(z)= z ∫_δ^1 du (1+u²)(1−u)^(z−1)/[u(1+u)^(z+1)].

For Re z>0 the integrable upper-end difference is

    Jδ−Iδ = ((1−δ)/(1+δ))^z,

by differentiating that ratio with respect to u. The e(p)kk part is zero in the mutual screen. The total derivative term in (2.64) is evaluated by the same analytic continuation at the closed endpoint as in their formula, and the lower endpoint is proportional to `δ(1+δ)^(z−2)/(1−δ)^z` (e(p):e(k)=1). It tends to zero uniformly for z in a compact neighborhood of zero. Thus the ordinary U,V amplitude tends to (1) at a common lower cutoff and common closed-end continuation. There is a consequential **closed-end order-of-limits diagnostic**, independently supplied by another agent. If the upper end is instead cut at u=1−δ_c, the same elementary identity gives

    J_{δ,δ_c}−I_{δ,δ_c}=r(δ)^z−r(1−δ_c)^z,  r(u)=(1−u)/(1+u).

Taking z→0 first at fixed both cuts makes this difference vanish, whereas taking δ_c→0 first at Re z>0 retains r(δ)^z. At z=0 the DD total derivative integrates to 4N[G₀(1−δ_c)−G₀(δ)] with G₀(u)=u/(1+u)². Shrinking the cuts after that compact soft limit gives +N in DD, hence an ordinary opposite-chiral value **+N/2**, not −2N. The difference of the full analytic prescription minus compact-soft-first is −5N/2. Thus even this pure result requires the same physical closed-channel endpoint/massless-pole finite quotient as Agmon's analytic continuation. The κ¹ correction is separately the open exceptional term +2N in this gauge; it cannot be used to erase that missing closed-end contribution in a different prescription. The cancellation proved here is for the complete ordinary Agmon prescription plus its own exceptional term, not the bare compact local disk or a generic finite hard subtraction. For fixed positive string cutoff one must include its corresponding massive sew; no independent additive finite counterterm is implied. Agmon §6.3 explicitly sends the open propagator region's join cutoff to zero by rescaling the common local coordinate, with massive exchange tending to zero while the auxiliary exchange remains. The exact cancellation of I means the ordered soft limit of this *pure* component has no retained translation logarithm hiding an additional y factor.

### Genuine exceptional cancellation

Agmon §6.4 (6.4–8) uses the open exceptional state `e^−2φ ∂ξ c∂c` in Sen gauge. It couples to the **real NSNS dilaton only**, not the real RR axion. In their conventions the real-dilaton vertex is (g_c C_D,\mathrm{tr} e=2\sqrt2,g_c C_D), before multiplying the external scalar combination coefficient. Its kinetic inverse is 1/(2C_D). The induced real DD component is therefore

    M_dd^(κ1) = (2√2 g_c C_D)²/(2 C_D)=4N,  all other entries zero.

Their explicitly calculated VV auxiliary exchange (6.9) is `−2πκ²y=−2N`, because each V contributes the factor i/√2 for the real dilaton. Replacing one by U changes exactly that one factor to −i/√2, giving

    A_UV^(κ1) = +2N = +2πκ² y.                                  (2)

Equations (1) and (2) cancel **exactly** at the enhanced classical scale in the common mutual-screen chart. The source sign is fixed by the author's real vertex, kinetic inverse, and their actual (6.9) check; it is not an arbitrary use of an inverse zero kinetic matrix. κ1 is the exceptional propagating algebraic pair in their Sen gauge, unlike the retained translation mode. No scattering source with a vanishing kinetic inverse has been introduced. The required two-closed ghost-picture prescription is precisely the one used in §6.3: one PCO on each NSNS bulk puncture where present, sewn with the same coordinate and no discontinuous PCO placement. The RR pair is already in total picture −2; the NS/RR pair has the indicated one matter PCO.

An independently hostile native agent read the same primary formulas and confirmed: the common mixed phase drops in the opposite combination; the ordered screen tensor is fixed for generic directions despite reference-vector scale; the common regulated ordinary value is −2N; the NSNS-only κ1 term flips sign under one conjugate scalar and is +2N. They likewise caution that the apparent printed phase issue in the same-chirality sum is immaterial here. Our executable check independently constructs the real 2×2 source matrix and the κ1 exchange; it tests the physical screen, common lower-cut identity and normalization. Thus this is not a new postulate of anti-holomorphic pure-disk decoupling. It excludes a genuine candidate for an independent classical y connected contribution in the same chart. Arbitrary gauge/finite-subtraction changes without their induced collective contacts, hard insertions on this pure component, or the mixed-brane analogue are **not** shown equal to it.

An ordinary pure one-closed annulus also vanishes for the real NSNS and real RR source separately, as Agmon (2.71–77) and its following axion calculation show: even-spin NSNS sum uses the Jacobi identity and ordinary axion gives p²=0. This isolates the bare one-point cylinder, not all effective one-point corrections from the pure gauge/collective-measure pushforward; their §6.3 and App. C explicitly distinguish those. No universal fugacity shift should be inferred from the latter on the mixed branch.

## 2. Which topology grades can enter the enhanced row?

Let ε=√g_B, and suppress common powers of π in the weight bookkeeping. The D375 regular rescaled collective fields w,χ have weight 1, mixed and lifted odds μ,λ weight 3/2, E and hard triplet J weight 2, g_B (or 1/C_D) weight 4. Under the leading SWY saddle a monomial of weight W is O(ε^(W/2)). At fixed M the closed canonical soft wave carries no additional y: g_c∝α′²/y is constant. A *new independent* regular connected worldsheet with Euler χ_s therefore has physical scalar-wave multiplier

    power ν = W/2 − 2χ_s.

This formula counts its explicit disk/annulus divisor once. For a source inserted **on an existing leading hard component**, count the difference of its degree and topology to the hard vertex after factoring the same hard canonical external normalization; adding a regular soft leg to that same component does not automatically add a new bare disk factor. The following table concerns connected components carrying a D-instanton boundary/relative fields; bulk spheres sewn along closed legs are included by the additive total Euler weight, not as separately multiplying disconnected vacuum factors. A source propagator pole canceled by its numerator must be assigned to its final connected topology in the common subtraction.

| New distinct regular soft component | Weight | Absolute multiplier | Status for the enhanced pair |
|---|---:|---:|---|
| Pure U bare disk | 0 | ε⁻² | Exact zero (Agmon one-point, D383). |
| Pure V bare disk | 0 | ε⁻² | Exact nonzero 4πiy after canonical scalar conversion. |
| Separate one-soft mixed disk | 2 | ε⁻¹ | Possible negative grade from wbarw or an exceptional/source component. Ordinary separated NSNS/RR checks exclude the coincidence constant in the specified regular chart; full inverse-momentum RR/retained source must still match. |
| One-soft leading mixed disk | 4 | ε⁰ | e.g. h u, quartic u²/g after rescaling, mixed mass/Yukawa, E covariance and hard label; physical leading source and correlating correction require common transport. |
| One-soft corrected mixed disk | 6 | ε | Direct target one-U mark multiplied by bare V. |
| Separate one-soft annulus | 0 | ε⁰ | Ordinary pure one-point zero; relative/source and exceptional/measure pieces need proper matching. |
| Separate one-soft mixed annulus | 2 | ε | Direct target one-U mark; D385 ordinary compact W closure excludes a specified component, not the full physical marked annulus/seams. |
| Higher regular one-soft topology, χ_s≤−1 | ≥0 | ≥ε² | Cannot yield target through one bare V without additional singular grade. |
| Directly connected pure U,V disk | 0 | ε⁻² | Ordinary −2πκ²y plus exceptional +2πκ²y: zero in §1 chart. |
| Directly connected U,V mixed-pair disk | 2 | ε⁻¹ | **Independent target**, not reducible to bare V times an already computed one-U amplitude. |
| Directly connected regular two-soft disk, higher W | ≥4 | ≥ε⁰ | Below target unless nonregular enhancement. |
| Directly connected regular two-soft annulus | ≥0 | ≥ε⁰ | Below target unless nonregular enhancement. |

For a new one-soft disk, W<2 non-pure would require a single charged mixed entry, which is ruled out by CP closure, or a single pure transverse vector from a direction not present in the regular zero-momentum scalar. The pure translation/coordinate and isolated reference conditions still matter for pure W=2 terms, e.g. h or linear E, and must not be imposed by fiat on independently propagating waves.

The W=2 ordinary one-scalar mixed disk check is physical in the narrower regular chart: D385 DISK-EXCEPTIONAL derives at Q=0 the real NS response relative to pure real disk (-g_B hR/(4π)). Since A_NS,pure=2√2 πκ y, the absolute mixed real NS response is (-κ hR/√2). With ordinary RR field-strength counterpart vanishing in the displayed transverse screen, the physical U combination yields (+i hR/2) after stripping κ, matching the fixed-M derivative of e^−hR. Its h factor raises the W=2 candidate to W=4. This is a tree kinetic-source check, not the physical higher weight-six source or two-soft contact. In particular the ordinary RR degree at finite momentum does not itself exclude a potential contact reached through a singular extraction. No local picture-section comparison establishes all the missing quantum marks.

For two distinct soft source components, exponents can sum to −1 through (−2,+1) i.e. bare V times a suppressed U, or (−1,0),(0,−1) if uneliminated negative-grade mixed sources exist. Adding a subleading hard correction can further bring (−1,−1) or (−2,0) into the target. Thus treating all independent V interactions as O(1) is justified only after the potential/exceptional W=2 negative grade is excluded; otherwise even higher hard corrections could be amplified. Joined two-soft insertions **on** a leading hard component are O(1) or smaller in the regular difference grading. The new connected two-soft disk with one mixed pair, however, is a separate W=2 source at ε⁻¹ and still merits an actual computation; elimination of a one-soft W=2 coefficient at all vacua is not a proof of the propagating two-wave contact without the very source equality under investigation.

If all negative single-wave grades are absent, the pure connected disk cancellation in §1 removes the most obvious competing disconnected-pure subleading hard enhancement. The remaining direct two-wave competitor in this regular bookkeeping is the W=2 two-scalar mixed disk and its retained/collision contacts. Separately, the same scalars on a pure disk decorated by odd collective sources are not the *unadorned* disk in §1; pure scalar hard saturation and additional momentum suppression have to be applied before reducing those to this census. Hard-momentum, exceptional and nonuniform failures are not assigned regular exponents here.

## 3. Exact enhanced-response projector separating the two tests

At charge one write Q=e^(2πiτ), F_norm=Q(1+c ε+...), ε=y^−1/2. D379's exact scalar differential algebra is

    U F_norm = −i c Q ε/2 + O(ε² Q),
    (V+i)U F_norm = 4π i y U F_norm + Q y² f″,    F_norm=Q f(y).

The last term is below the enhanced Q√y power for a regular half-order expansion. Use the *actual* source-normalized one-U amplitude A_U^phys in the same hard projection and matched cutoff. Define

    δ_U = [Q ε](A_U^phys − U F_norm),
    C_join = [Q√y](G_UV^phys − 4π i y A_U^phys).

The second definition deliberately includes every failure of the universal bare V factor, and any directly joined two-wave source or contact. Then for the D379 E normalization there is the exact decomposition at the selected coefficient,

    E = 4π i δ_U + C_join.                                     (3)

If the regular bare V dominance and absence of the directly joined competitor were proved, C_join=0 and the smallest microscopic target really would be the single U source. Section 1 sets the pure unadorned connected disk contribution to C_join zero in its common physical chart; it does not establish the whole C_join. The remaining W=2 two-scalar mixed disk and forced NSR/exceptional/retained or singular contacts are explicit reasons to keep the residual. Conversely a proof δ_U=0 alone cannot force the Hessian without C_join. The formula is a diagnostic projection, not a redefinition of E or assumed factorization.

## 4. Actual retained-strip source adjoint: a nonzero interior mark with zero boundary test

Consider the exact leading SWY radial light row of [D379 SEWING](../d379/SEWING.md): at fixed h=χ², p_r=4+2n, R=w†w, a=g/(16π³), set F_r(R)=R^p_r e^(−aR²). Leading radial density including h is h² R e^(−hR) F_r. The first-order genuine NS short-plus-long transport is

    δρ_NS = L h² ∂_R[e^(−hR) R² F_r′(R)].

This identity incorporates both actual Hopf photon orderings, Yukawa contractions and the matched exceptional covariance, not a hypothetical scalar inverse. The unmarked integral of δρ_NS vanishes for every h. If an external mark S(h,R) is inserted but not transported with the light-source map, integration by parts instead gives the adjoint discrepancy

    δ⟨S⟩_NS = −L ∫ dh dR h² e^(−hR) R² F_r′ ∂_R S / I_n,

where (I_n=2\int_0^\infty R^{p_r−2}e^(−aR²)dR). The compensating source term is exactly the opposite integrand (for finite cut R*, keep its shared signed endpoint as well). This is a direct projection of the actual D379 retained strip, not an extra physical source added to its amplitude.

For the normalized Gamma variables X=aR² and Z=hR, take the monomial (S=X^m Z^j), m,j nonnegative integers. At fixed h, (∂_R S=(2m+j)S/R). Do the h integral and integrate by parts in R once more. The full untransported normalized discrepancy is

    δ⟨X^m Z^j⟩_NS =
      L√a (2m+j)(m−1) Γ(3+j) Γ(n+m+1) / Γ(n+3/2).            (4)

All boundary terms vanish for these m,j and p_r≥4. Formula (4) is an exact finite first-order half-grade source-adjoint algebra for the specified leading retained operation, not the full nonlinear annulus.

The especially relevant physical source score is the fixed Einstein-versus-string chart difference (S=(Z−3)/2), from D383 Appendix C. Its mean vanishes in **every** leading row. Even taking S=Z−3 with no 1/2, the signed radial endpoint itself is identically zero at *every* finite R*, because

    ∫₀∞ h² e^(−hR*) (hR*−3) dh = 0.

One could therefore pass an endpoint-only check for this mark without transporting it at all! Yet (4) gives

    δ⟨Z−3⟩_NS = −6 L√a Γ(n+1)/Γ(n+3/2).

In D379 units divided by (L√a m_n), (m_n=Γ(n+2)/Γ(n+3/2)), this is (-6/(n+1)), with second difference −2 (the Einstein chart half-factor gives −1). Thus the omitted transport would leave a genuine wrong **half-order** marked row, despite both zero leading moment and zero signed cut endpoint. It is canceled by the actual source transport ∂_R S term, not by assigning an arbitrary finite endpoint. The other score X−ν has zero integrated discrepancy in (4) because m=1, though its finite-cut endpoint need not vanish. The formula shows explicitly why merely comparing normalized leading source averages or endpoint sum rules is insufficient.

For the D379 displaced mixed R split, (D²+(1−D²))⁴=1 exactly for the **fully saturated** λ trace at given h and combined NS coordinate. A subsequently inserted even S(h,R) commutes with this identity; the R short and long contributions cancel before radial integration. This does not prove the identity for a source that changes the odd kinetic states, Γ numerators, source antifields or saturation itself. Use the actual displaced operator (Q(c U)=(1−D²)K) and complementary boundary in D379, with both signs and the BRST image of the raised Ramond ghost retained. Discarding that image is not the identity tested by (4).

## 5. Same issue in actual paired scalar-loop and seagull

Use the genuine D370 scalar current and its seagull (D385 CHANNEL-TEST, §3). At fixed dimensionless stub they generate

    B_pair = 2η g R(Z−3),        η = d_c² C_L/g,
    ⟨gR⟩_n = 4π^(3/2) ε m_n.

The unmarked correction has zero normalized mean for every row. The leading Einstein-vs-string score increment ((Z−3)/2) alone would produce a spurious nonzero first response,

    ⟨(Z−3)B_pair/2⟩ = η⟨gR⟩ Var(Z) = 3η⟨gR⟩,

since Z~Gamma(3,1) and independent X,R. The actual fixed-Einstein coordinate variation (D Z=−Z/2) of the correction itself adds (-η gR Z), whose mean is −3η⟨gR⟩. These cancel exactly. For an unrelated radial correction gR, the same leading score gives zero cross term (Z independent), whereas the X-shape mean shifts by +1/2. The known paired correction therefore provides an unusually sharp test of the specific χ-source transport, rather than of an arbitrarily chosen normalized row.

The identity makes the scope of a putative single-U result precise: even an actual leading physical source discrepancy with zero average in all rows must be tested against the genuine paired corrections and cut transport, with its marked interactions. The nonzero false results above do **not** indicate a physical error in SWY or a nonzero E; they identify exactly how an incomplete prescription would produce one.

## Decision

The ordinary pure opposite-chiral connected disk and its exceptional exchange give a new finite, matched cancellation at the potentially enhanced classical grade. The independent actual retained strip/source adjoint and scalar pair show where otherwise invisible mark mismatches would survive. These sharpen the remaining microscopic targets to the direct W=2 two-soft mixed disk, the W=6 one-U disk/W=2 one-U annulus, leading source marks correlated with relative corrections, and the actual forced retained Ramond/exceptional/PCO/closed seams and inverse-momentum RR potential transport. None has been assumed zero just because the ordinary compact ghost W form closes in one chart.

All checks in [check_source_census.py](check_source_census.py) pass. Agmon's real source components and opposite-chirality inference were independently challenged by a second native agent as noted above. The physical common-source E and half-order coefficient remain open.

## 6. Concrete direct two-soft W² scout at coincident mixed NS ground states

This is a **new nonzero compact matter component** and a precise next full vertex, not its entire physical sum. The D385 one-scalar h suppression cannot be applied to this ordinary connected two-scalar disk component.

At h=J=0 the two mixed NS ground W, Wbar are BRST closed with picture −1 and matter weights 1/2, using SWY (2.14),(A.36–40). Place W at 0 and Wbar at R→∞ in the UHP, with D3 on the positive boundary. The residual positive dilation fixes the first bulk puncture radius to one:

    z=e^(iθ),  v=zbar,   w=ρ e^(iϕ),  u=wbar,
    0<θ,ϕ<π,  ρ>0,  all distinct and away from degeneration.

The three real moduli (θ,ρ,ϕ) are the entire disk (n_o,n_c)=(2,2) position chart; fixed linear local coordinate germs can be taken about all distinct points on any compact subdomain. Take both bulk scalar momenta tangent-null, mutually cross-transverse screens as in §1, and send the two momenta to zero in the specified order at fixed chart. Because the common DD subspace is orthogonal to both tangent momenta, the six-dimensional normal block of each symmetric dilaton polarization is (δ_{ab}/\sqrt8) with Agmon's normalization. For the ordinary double NSNS matter allocation, raise both chiral halves of both scalar vertices to picture zero (four PCOs total; the two mixed NS states stay at −1). The common-DD stretched displacement at h=0 is zero. The raised matter factors at vanishing bulk momentum are just (-i\partial X^a/\sqrt{2\alpha'}) on each chiral half in SWY A.28/A.26; the right normal reflection is minus, with the product of the two right reflections positive. There are no DD fermion fields in the unraised ND4 BCC pair.

In this branch the normal matter Wick product, before the four common raised-vertex factors and the spectator ND twist-spin pair, is exactly

    T_DD = (α′/2)² /8 [
          36/((z−v)²(w−u)²)
        +  6/((z−w)²(v−u)²)
        +  6/((z−u)²(v−w)²) ].

The three coefficients are rank(DD)^2, rank(DD), rank(DD), obtained by contracting the two symmetric polarization tensors against the three Gaussian pairings. For instance the first term has independent sums over the two current pairs (six each), while each cross term identifies all four normal indices (six). There is no `h` multiplying the cross contractions: they come from quantum DD oscillator contractions, not from a displaced classical profile. The four matter PCO normalization factors multiply T_DD by (1/(4\alpha'^2)), leaving 1/128 times the bracket. In the mutual screen both conjugate current pairings have denominators of type |z−w|⁴, and the first product of the two negative imaginary separations squared is positive too. Thus this selected scalar matter factor is strictly positive in the compact real domain. At θ=1.1, ϕ=2.0, ρ=.6 the dimensionless matter factor is approximately 0.20582235714. The canonical scalar coupling and the common C_D disk normalization remain as prefactors; each mixed W contributes C_D^−1/2, so those two factors cancel the disk C_D. At fixed M the remaining closed wave factors are fixed, and this selected term multiplies the actual unscaled R=w†w, of order ε⁻¹ relative to the normalized hard row. Equivalently W_rescaled=2 and the new disk divisor gives W_rescaled/2−2=−1. Do not confuse the radial variable R used to send a worldsheet puncture to infinity with the physical mixed-pair coordinate R in §4.

The bc factor is nonzero in this selected horizontal branch. Start with six c's in order c(0)c(z)c(v)c(w)c(u)c(R∞). Two local antighosts remove c(w),c(u); the remaining angular antighost contracts the position variations z′=iz,v′=−iv. It produces two three-c Vandermondes whose common magnitude after the R∞ limit is 2|zv|=2. The bottom pair's remaining e^-φ and ND2-point factors cancel the R∞² growth. The integration differential dw∧du=−2iρ dρ∧dϕ supplies the nonzero real-chart density factor up to global orientation. This is only the all-normal matter allocation; no claim of an invariant absolute superstring amplitude normalization follows from that stripped branch alone. In U,V opposite chiral combination, the two NSNS real coefficients contribute the common factor (−i)(+i)/2=+1/2.

Consequently an ordinary compact two-soft W² term is not automatically h-suppressed merely because the **one-scalar** mixed screen has no constant at Q=0,h=0. The matter component above may be canceled by other contractions, pure reference subtraction or the sewn finite contacts; it is not evidence for a nonzero physical E. The actual full vertex requires the following finite tests:

* **Remaining compact ordinary correlators.** At h=0 the two-NSNS matter vertex has ND longitudinal block as well as DD block. Compute its four-current twisted Gaussian and all mixed DD/ND two-point products with the actual BCC spin/twist cocycles and image assignments, and include the other raised NS ghost/matter branches. Before softening, there are also terms (q\cdot\psi\psi) in picture 0 and contractions with momentum exponentials, which can survive singular corners even though they vanish on a regular compact cell. For two RR scalars ordinary symmetric pictures total φ-charge −4 including W,Wbar, requiring two PCOs. For one NSNS and one RR the total picture is −5, requiring three. One may choose both halves of each NSNS scalar at picture zero and, for each RR scalar, raise one half from −1/2 to +1/2. The ordinary RR field-strength insertion is proportional to its momentum at fixed separated points; compact suppression in that picture does not evaluate the potential/retained or inverse-momentum extraction. The U,V sum needs AA,DD and both mixed orderings after the same subtractions, not just a DD computation.
* **Separating open seams with same-type endpoints.** One disk side can carry both W's and either zero, one or both scalar legs, with one neutral open end; the other pure boundary side carries the complementary scalars and corresponding open end. In the tangent-null scalar chart, all pure and mixed factors with one *normal* translation/scalar end have no normal vector to contract at χ=0, since the NS BCC pair is SO(6)-singlet; relative transverse displacement cubic −χ/√2 from CHANNEL-TEST confirms this for W,Wbar,neutral only. A D(-1) tangential position end can carry tangent momentum, and must be treated as a retained translation source, not a propagating 1/0. D3 massless vector/embedding and hard momentum conversion still require their physical currents and finite quotients. For the auxiliary state κ¹ (or its SWY ξ¹ normalization), keep the actual mixed cubic (j=-Wbar W/4) and its covariant BRST pair. The two explicit new subvertices needed are the pure `(κ¹; U,V)` disk (one open, two closed), and the mixed `(W,Wbar,κ¹; U)` and `(...; V)` disks. Sew them with the actual auxiliary inverse and the compatible complementary contact; the pure `(κ¹; a)` is zero for real RR and `(κ¹; d)` is Agmon §6.4. Merely inserting the pure connected κ¹ cancellation of §1 into the mixed disk would miss these additional source vertices.
* **Separating mixed ground seam.** One W lies on each side and the propagator changes boundary type. The new mixed kinetic state is discrete; at coincidence the NS ground must be retained. At finite scalar momentum the lower one-scalar BCC disk has nonzero ordinary form factor (D385/D348), so remove its entire retained inverse with D379's NS contact prescription before taking the physical soft limit. The closed scalars here are NSNS or RR with even number of R spin insertions, and the exterior mixed states are NS. Thus an individual separating **single R open edge** has odd total R parity on each disk and is absent in this all-bosonic source sector; this does not permit dropping the Ramond components of separate annular nonseparating sewings.
* **Closed-end seams.** The three-closed sphere with U,V and one neutral closed state can attach to a mixed disk containing W,Wbar and one closed end. It carries the ordinary Einstein metric/scalar pole; keep the finite quotients and all lower mixed current terms before the ordered limit. Conservation of a complete matched hard metric current in D379 does not by itself establish offshell constituent current conservation. The D385 spectator formula covers the corresponding exceptional *one-closed disk*, not this entire two-bulk-mark mixed source.

The sharp follow-up is therefore to calculate the **relative** compact (U,V;W,Wbar) disk against its common physical source derivative in this fixed chart, using the above two new κ¹ subvertices, the complete retained mixed NS subtraction and the finite closed-end pole prescription, and then take the ordered soft limit at fixed y and h=0. This would decide the direct regular two-wave W² component of C_join in (3). The computation still requires all three moduli, full DD+ND and ghost/PCO completions, the potential-source transport and compatible local coordinates. A result for h=0 with a controlled regular analytic h remainder would suffice to remove this topology at half order; the separate nonuniform projection must be bounded, not assumed absent. The selected normal Wick component and its coefficient above are a finite reproducible starting point, not a calculation of those missing pieces.

The added [check_source_census.py](check_source_census.py) block independently checks the three free Gaussian contraction counts and a generic compact numerical evaluation, as well as the closed-end order-of-limits diagnostic.
