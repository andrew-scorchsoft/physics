# D385 — closed-channel ghost-dilaton on the exceptional spectator disk

31 December 2026. **Actual compact NSNS spectator-disk ghost/PCO representative and a finite mismatch with an exact collar primitive; ordinary full-odd-spin exclusion on the two-BCC annulus.** The complete mixed type-II quantum source and physical E are still open. No specialist review.

This calculation addresses the otherwise unstable e=0 channel left out of the D383 relative Euler proof. It uses the *closed* factoring of the physical two-BCC annulus, not a derivative of its vacuum partition function. The source-marked annulus has both mixed BCC vertices on one boundary and an ordinary D3 or D(−1) spectator on the other. The following chart treats the spectator disk into which the closed tube ends; the mixed-BCC disk and all projected closed-channel state sums must also be transported.

## 1. The exceptional unmarked disk has a nonzero ghost overlap

For reference, [Sen–Zwiebach, 2405.03784](https://arxiv.org/pdf/2405.03784), (2.8), (2.23)–(2.28), (5.28), (5.35)–(5.42), treats the exceptional disk closed one-point form with its residual CKV (the normalization includes an extra η_c, not the stable moduli prescription). The annulus closed sewing uses the actual boundary state, b₀⁺ and a strip/tube convolution. Their (5.42) relates the closed length s to open circumference t by st=2π². Their normalization derivation is performed in bosonic theory; its generalization of topology weights does not compute the superstring BCC correlator.

An independent primary superstring boundary state is available in [Giusto–Russo–Turton, 1108.6331v2](https://arxiv.org/pdf/1108.6331v2), (4.3)–(4.4), (B.1), (B.7)–(B.9). Their BRST-closed covariant physical dilaton contains a metric trace and, after anticommuting η with c and the reflected c with η, precisely Mamade [2612.39804v1](https://arxiv.org/pdf/2612.39804v1) (1.3)'s ghost part. At the NSNS lowest mass level the boundary state of a static Dp has, apart from its standard tension/δ-source/c₀ and common ghost factors, the matter tensor −ψ R_p ψbar and the ghost combination

    A − B = γ_(−1/2) βbar_(−1/2) − β_(−1/2) γbar_(−1/2).

Both NS superghost pictures are −1. With [γ_r,β_s]=δ_(r,−s), and the reverse commutator negative, A and B have zero diagonal pairing and the two off-diagonal pairings are −1. Their BPZ factors cancel as a pair; use the common c₁ cbar₁ convention of (4.3) and (B.9) (reordering the latter's matter ψ past cbar contributes a minus sign). The displayed oscillator contraction of A−B with the same boundary ghost combination is +2 in this convention. This should not be identified with a positive relative Hilbert-space norm: the BPZ bra and matter ordering must be matched to the boundary state. An independent sign calibration avoids that issue: choose complex null k and ℓ lying in the common DD directions with k·ℓ=1. The ordinary finite-momentum symmetric dilaton polarization of (B.7) contracts the reflection matrix as (η−kℓ−ℓk):R_p=tr R_p+2, since R_p acts as −I on both null directions. By the covariant vertex equivalence (B.8) the ghost correction to the same matter-trace boundary overlap is therefore +2. This checks the relative boundary sign, irrespective of conventions for the abstract ghost-state Hilbert norm. The physical dilaton overlap is proportional to

    tr R_p + 2 = ((p+1) − (9−p)) + 2 = 2(p−3).

In particular D3 has matter −2 and ghost +2, whereas D(−1) has matter −10 and ghost +2. This agrees with the Einstein-frame DBI scalar charge proportional to (p−3)/4. The pure ghost piece is *not* zero on either boundary, even where the total physical dilaton coupling vanishes. Neglecting the ghost overlap merely because the D3 physical scalar tension is independent of the Einstein-frame dilaton would be a concrete wrong normalization of this exceptional closed endpoint. This check is the ordinary NSNS massless overlap, not a new evaluation of a BRST-complete marked two-point function with off-shell intermediate states.

## 2. Exact compact one-real-modulus mark on the e=0 disk

Use the UHP with ordinary boundary and fix a primary NSNS internal wave at (z,zbar)=(ia,−ia), a>0, in standard (−1,−1) picture, with matter part any regular nonzero spectator overlap at this point. Its doubled remaining fields are

    c(ia)c(−ia) e^(−φ)(ia)e^(−φ)(−ia) × matter.

Place the closed zero-momentum ghost-dilaton mark at (iu,−iu), 0<u<a, with fixed linear local coordinate neighborhoods small enough not to overlap the other puncture or the real axis on a compact interval [u₀,u₁]. The disk one-point surface has a residual rotation CKV; choose the ray to the boundary to fix the second insertion, leaving u as the real modulus. The disk with two closed punctures has total required picture −2: raise the mark to (0,0), with **no further external PCOs** in this chart. The local antighost for increasing u, derived as in Sen–Zwiebach (6.6), is (use unit-residue contour notation)

    B_u = −i [∮_(iu) b − ∮_(−iu) b].

All correlators here strip the common disk matter/superghost two-point factor, tension, string coupling and closed insertion normalization; equations below are exact worldsheet relative forms in the specified common orientation. Set C(w)=⟨c(w)c(ia)c(−ia)⟩=2ia(a²+w²) from the bc Vandermonde. Thus C′(w)=4iaw and C″(w)=4ia.

Mamade (4.1–5) writes unshifted D₀=−Q(χ_b+W) and shifted D′=D₀+QW=−Qχ_b, with

    χ_b = −[∂c(iu)−∂c(−iu)]/2,
    W   = c(iu)∂φ(iu)−c(−iu)∂φ(−iu).

In this chart the unshifted D₀ has leading −[c∂²c(iu)−c∂²c(−iu)]/2 and the shifted D′ has the opposite sign. The remaining terms of D₀ in (4.1) have at most one c (with possible additional b); the D′ remaining terms in (4.5) are pure superghost. They cannot saturate the three disk bc conformal Killing modes with the remaining two c's and the one b-modulus insertion. In particular this calculation is *not* the generic two-position-antighost argument on a stable surface; the exceptional disk has one antighost in this gauge.

The local OPE b(v)c(w)∼1/(v−w) and the constant translation vectors imply that the contour picks the c in c∂²c but not ∂²c. Therefore

    H′(u) = ⟨B_u D′ c(ia)c(−ia)⟩ = (−i/2)[C″(iu)+C″(−iu)] = +4a,
    H₀(u) = ⟨B_u D₀ c(ia)c(−ia)⟩ = −4a.                         (1)

The collar primitives are equally explicit:

    P_b(u) = −[C′(iu)−C′(−iu)]/2 = +4au.

Since ∂φ(w)e^(−φ)(±ia)∼+e^(−φ)(±ia)/(w∓ia), the W primitive, divided by the same superghost correlator, is

    C(w) [1/(w−ia)+1/(w+ia)] = 4iaw,
    P_W(u) = 4ia(iu) − 4ia(−iu) = −8au,
    P_0(u) = P_b(u)+P_W(u) = −4au.                              (2)

Thus H′=∂u P_b, H₀=∂u P_0 on the *same* chart. The finite horizontal representative shift is exactly

    ∫_[u₀,u₁] (H′−H₀) du = 8a(u₁−u₀) = −[P_W(u₁)−P_W(u₀)].   (3)

The oriented collar pairing for the shift is +[P_W] when the horizontal chain uses increasing u; reversing the collar orientation reverses both sides. The combination H−dP is invariant and vanishes on this compact one-modulus slice in either representative. The explicit cancellation is mandatory; the local horizontal mismatch is genuinely nonzero. In particular the shift cannot be disposed of before matching the two endpoints.

The CKV-fixed original spectator disk c₀⁻ normalization is

    N = ⟨[∂c(ia)−∂c(−ia)] c(ia)c(−ia)/2⟩ = −4a².

The c-proportional pieces of changing the local coordinate in c₀ vanish against the coincident c; this yields the same bc norm with the standard Möbius coordinate fixing the residual rotation. The stripped ratio for the horizontal shift is therefore −2(u₁−u₀)/a. As a concrete finite chart take u₀=a/5, u₁=3a/5: the shifted and original horizontal ratios are −2/5 and +2/5, difference −4/5, and the W endpoint ratio is +4/5. This is independent of the overall upper-half-plane coordinate scale a. All ratios here are before the common explicit conversion from an added closed vertex to a physical ∂Φ source. They are not a physical δe. Sen–Zwiebach (5.28),(5.37),(6.5–6.6) distinguish the disk one-point CKV normalization and disk two-point prefactor; this is why both must be kept rather than interpreting the raw bc ratio as an absolute scalar coupling.

For comparison with a closed-puncture collar use the radial variable λ=|(z−ia)/(z+ia)|=(a−u)/(a+u) of the standard spectator local disk about ia. Keeping the same affine marked germ and transporting it under this change of base parameter gives

    u/a=(1−λ)/(1+λ),  P_W/N=2(1−λ)/(1+λ),
    (H′−H₀)du/N=+4 dλ/(1+λ)^2,  d(P_W/N)=−4 dλ/(1+λ)^2.

Hence the relative primitive cancellation is unchanged in this collar parameter, including a finite puncture-local cutoff λ∈[λ₀,λ₁]. The explicit map also fixes the orientation reversal (λ decreases when u increases). This is the radial location of the mark relative to the spectator puncture, not the modulus of the entire annulus. The angular mixed-BCC disk chart in D385 CHANNEL-TEST is a different component with its own PCO and off-shell primitive: one cannot identify its boundary integrand with this spectator result by the λ map alone. Actual gluing requires transporting both local coordinate germs and the sewn state/source projectors.

The unmarked pure spectator disk with one closed puncture has e=2g−2+b+n_c+n_o/2=0. Fırat (21) explicitly excludes it. Nevertheless (1) shows why even an e=0 underlying sector can have a finite local marked form, and (2) computes the compensating term in *this* representative change. One can shrink the neighborhoods toward the two limiting degenerations, obtaining P_b(0)=0 and P_b(a)=4a² formally in this coordinate chart, but u→0 is the open-boundary collision and u→a the threaded closed-puncture collision. The local linear patches cannot stay of fixed radius there. A transport to the actual gluing local coordinates, source projectors, exceptional intermediate modes and the complementary chains is required; (3) proves equality for chart endpoints, not their absolute identification with physical sewings. A physical finite-momentum NSNS dilaton also includes the independently normalized metric part, and a generic closed tube propagates the full BRST state space, not only the displayed primary. This compact calculation therefore cannot determine the globally sewn spectator derivative or E.

## 3. Full odd spin structure: an independent exclusion for the ghost mark

In the actual flat D(−1)/D3 system SWY 2602.21281v1 (2.14–18)'s mixed NS ground BCC is e^(−φ) Δ S_dot, with twists and spin fields solely in the four ND directions. The six common DD matter fermions have identical gluing on *both* boundaries, including the mixed segments; a transverse displacement only changes the bosonic classical solution, and tangent flux acts in the ND planes. In the genuine full odd spin structure (periodic spin bundle around both cycles of the double), these six real free fermions each have one independent constant zero mode. No ND BCC spin field is a source for those six modes.

Use Mamade (1.3)'s pure ghost mark in (−1,−1), with the two BCCs in picture −1. Total picture is −4, so four PCOs are needed at annulus χ=0 in a regular stable NSR chart. Each PCO contains at most one matter ψ, through e^φ T_F. A vertical step replaces a PCO by a ξ difference and thus cannot increase the matter degree. There is a stricter count: let v be vertical PCO fibers, and n_j the number of surviving PCO terms of φ-charge j (j=0,1,2). The ghost-dilaton has φ-charge −2, the BCCs sum −2. Therefore n₀+n₁+n₂=4−v and n₁+2n₂=4, giving n₂−n₀=v and n₁=4−2v−2n₀. Consequently horizontal forms have ≤4 DD ψ; one-vertical forms ≤2, two-vertical forms none, and v≥3 impossible by φ-charge. The Berezin integral over six DD zero modes vanishes for every such term. Coinciding PCOs in regular chart limits cannot create more DD ψ than the pre-collision product; elementary contractions can only lower degree. This is a full-spin zero-mode argument independent of the ghost determinant or CP sign. It applies for compact regular patches in the stated original picture assignment, allowing all ordinary ghost PCO terms and all cuts of the ND fermions. It does not rely on discarding a BRST-exact representative.

This conclusion must not be confused with the nonzero **internal** odd spin contribution in CP 2011.13725 (5.8),(5.11),(5.23). Their compact orbifold distinguishes ν_int and ν_ext (see (5.11) discussion), and that internal-odd label is not the full flat ten-dimensional odd spin bundle. As an additional compact check, the symmetric NSNS matter part of the usual physical dilaton in (−1,−1) picture adds at most two DD fermions. To saturate six zero modes with the at-most-four PCO fermions, both added fermions must themselves be DD zero modes. Since reflection in the common DD subspace is −I, their coupling is proportional to H_ab ψ₀ᵃ ψ₀ᵇ with H_ab symmetric (for either the covariant trace in Giusto–Russo–Turton B.8 or the ordinary symmetric physical finite-momentum polarization). This vanishes identically in the exterior algebra. A term with one DD and one ND index adds at most one and also fails saturation. Thus the symmetric metric/dilaton matter piece, too, vanishes in this *same* full odd-spin regular chart, not an arbitrary boundary-changing or Ramond source. A genuinely antisymmetric tensor could saturate the zero modes and is not covered. Additional fermionic external fields, the exceptional BV complement, or a different degenerating surface with additional intermediate insertions must be treated separately and shown equivalent to this compact NS chart. In Sen 2607.12031 §§2–4 the nonzero odd–odd torus dilaton insertion has background-curvature saturation of matter zero modes. No such curvature interaction exists in the free flat common-DD sector here. Possible singular degeneration and actual physical-source matching remain to be treated.

## 4. Canonical closed-channel seam and physical stub differentiation

The unmarked two-BCC annulus e=1 has a closed-channel mixed disk with two NS BCCs and one closed end (e=1) and the above spectator disk with one closed end (e=0). Their weights sum to e=1, with no additional canonical power on the closed propagator. The exceptional spectator is the unique low-point end that cannot be replaced with a generic stable ghost-dilaton formula. Equation (3) demonstrates explicitly in its NSNS primary sector how matching the same coordinates and collars removes a representative mismatch. The full graded BV boundary states and the corresponding mark on the mixed disk and closed tube are uncomputed.

The long closed massless kernel at fixed physical closed stub length L>0 and separation r provides a separate uniform diagnostic. For a constant residue in d normal directions,

    K_d(L,r)=∫_L^∞ dt (4πt)^(−d/2) exp(−r²/(4t))
             =(4π)^(−d/2) ∑_(n≥0) [ (−r²/4)^n/n! ] L^(1−d/2−n)/(d/2+n−1).

There are d=6 for a D3 spectator and d=10 for a localized D(−1) spectator, with their actual momentum restrictions; arbitrary polynomial numerators use Gaussian derivatives. The expansion is entire in r² for L>0, with no retained 1/h in the closed long tube itself. For an inherited fixed *dimensionless* stub ℓ, L=const×α′ℓ moves under Φ=log g_B at fixed M (D383 DILATON-BACKGROUND: ∂Φ α′=−α′/2). Its moving-cut term is

    (∂Φ K_d)_(cut only) = +(L/2)(4π L)^(−d/2) exp(−r²/(4L)).

At r=0 its ratio to K_d is (d−2)/4: 1 for D3 and 2 for D(−1), notwithstanding e=0 for the spectator disk. A complementary short proper-time region has exactly opposite endpoint derivative, so a marked closed amplitude which moves only one cutoff exhibits a finite mismatch of the same general form as a missing source datum. This is a physical kinematics and cutoff test on an ordinary massless propagator with a constant residue, not an uncomputed claim that a particular mixed BCC residue is nonzero or constant. Once the physical cutoff convention and both source-labelled regions are fixed, the artifact cancels. The closed propagator kernel and the small-r derivatives are uniformly bounded at fixed L; the full noncompact relative-position/BCC endpoint integral still needs its own dominated estimate.

**Decision.** The unstable closed spectator disk cannot be omitted: its pure ghost overlap is nonzero, and its locally shifted/unshifted ghost forms differ by an actual finite compact term with explicitly matching W primitive. The full odd spin sector of the unadorned compact two-BCC ghost-marked annulus is excluded by unsaturated common-DD zero modes. The absolute complete even-spin, source-normalized BCC/mixed disk and exceptional closed endpoint transport are still to be sewn. Neither the chart ratio nor the cutoff endpoint derivative is a determination of δe or the charge-one D379 E. Reproduce with python -B check_closed_dilaton.py.

### Independent RR-track cross-check (31 December)

The independent D385 RR/source track verified the bc Vandermonde C, C″, CKV norm N, W primitive P_W and the radial λ orientation above. Its DISK-EXCEPTIONAL mixed two-BCC direct chart has boundary W insertions at 0 and ∞; the analogous three-c Vandermonde is linear in the moving argument, so C″ and the corresponding primitive differences vanish in that chart. This is not a contradiction: the closed spectator has a closed internal puncture (two remaining c insertions at ±ia) and a quadratic Vandermonde. Both computations require the PCOs moved onto the NSNS mark to be transported through open/closed collars and exceptional intermediate-picture pairings; the covariant trace-plus-ghost representative and a finite-q screen-gauge physical dilaton can differ by a BRST field-coordinate term for off-shell mixed W states. This independent check confirms the local component and its limitations, not a global source equality.
