# D469 follow-up — absolute first-word finite part in the same chart

**Scoped decision:** for the explicitly prescribed compatible oriented normal-spectator first-word tree chain (same hypothesis as D469), the additive constant of the chart-difference result vanishes:
\[
 A_0(\alpha)=P(\alpha)=\tfrac14(I(\alpha)-W(\alpha)),\qquad \alpha\ge3.
\]
This is the completed **first cyclic word** normal-spectator stripped coefficient, not the complete physical gauge-density/Jacobian. Second word, spectator parallel polarization, off-shell EOM/source chart and physical measure transport remain open. No fitting to the numerical finite-cut trend. Prove at α=3, then use the independent D469 exact chart-difference theorem.

## A. The common primitive and its double-neck behavior

Use literal raw one-b vertical transgression and attached primitive from D461/D463:
J=−t dlog a*/16−V_literal (normal spectator, s*=0,s=1,W=∞).
The actual Ω2=dJ with Sen's actual Schiffer sign. For each product of three cubic vertices near a compatible double corner, J is the **same one-form** upon exchanging the order in which the two independent nodes are sewn: local maps agree modulo global Möbius by associativity of plumbing (the local map at an unsewn puncture is just composed with the embedding of its ancestor); inherited product PCO weights are permuted; the reference attaches to the same labelled external W,Wbar,Y. Use the endpoint-additive Sen–Witten ξ prescription with a fixed labelled reference: a one-step ξ(p)−ξ(p0) telescopes identically upon splitting its path. Swapping two labelled moves changes the one-b transgression by the base derivative of the two-vertical fibre component (closed Ω2); that component is identically zero by φ (bare −6 and at most one X+2). There is no residual period/closed-one-form freedom because this is the algebraic endpoint prescription, not an arbitrary actual fibre loop. Thus J is literally the same at exchanged product seams, not just equal after differentiation. On a vertical PCO-only junction at fixed base, J tangent vanishes (reference local radii fixed, raw term would have two vertical ξs). This permits use of the base integrals on compact and both tail segments without dropping an unaccounted vertical junction.

Pick a finite root coordinate near a generic double corner avoiding all the finite set of root-limit marks. For distinct sites on a single child component, composition f_p(−q/f_child^{-1}(z)) yields pair difference q times a nonzero analytic unit: inverse local coordinates of different sites are distinct, including the site with inverse coordinate ∞ (whose reciprocal is0). If both sites are in a nested child, recur; sites in separate branches have nonzero difference at their least common ancestor. Orbit PCO sites are different from the external/node sites at each cubic. After reference attachments, collision factors are fused **exactly** by local residues; the remaining pair divisors are still of this type. After split differentiation and fused local residues the remaining auxiliary divisors are exactly products of these same pair differences and local-map determinants (the coincident factor has already been canceled by the local OPE). In homogeneous coordinates a pair difference is therefore a product of sewing monomials along its shared ancestor branch times a nonzero unit. Local radii have derivative monomial-unit factorizations as well. The reference t and a* are related to these via marked pair determinants (Möbius invariance); no reciprocal of an uncontrolled sum q+q' occurs. In the chosen normal-spectator sector matter is the rational ψ pair times the two-BCC pair; together with rational bc/ηξ and bosonized φ factors all differentiated terms in J are rational with only these monomial-unit denominators. Consequently near the corner
J=A(q,q') dq/q+B(q,q') dq'/q'
has a convergent two-variable Laurent expansion with finite lower exponent bounds.

The actual product Ω2=dJ has nonnegative q and q' powers in this dlog basis: canonical NS −1 GSO nonnegative spectrum, no R or 33, independent fixed-length sewing with PCO products on each component. This does not assume nonnegative powers of the reference primitive. From the **generic exact tangential limits on both incident seams**, proved in B–C below, B has no negative q exponent, A no negative q' exponent. For coefficient (m,n) with either exponent negative, canonical positivity gives mB_mn−nA_mn=0. Thus any negative q' power of B is necessarily m=0; any negative q power of A necessarily n=0. Pure one-coordinate poles/log residues can occur, but occur identically in the corresponding axis limit. It follows
B(q,q')−B(0,q')=q \widetilde B(q,q'),   A(q,q')−A(q,0)=q' \widetilde A(q,q'),
with analytic bounded tilde functions on a sufficiently small bidisc. On q' away from0, generic outer regularity and compactness give the same O(q) bound, chartwise including the finite seam transition. Setting q=q_c=e^{-T}, integrating the difference against dlog q' from q_c to1 gives O(q_c(1+T)) uniformly. This is a direct absence of a finite missed joint-corner term; merely observing fixed-ratio rays would not establish it. A reference primitive with a divisor q+q' could violate this argument, which is why the monomial-unit proof is necessary.

## B. Generic edge0: exact analytic limit

Let the parent node at0 have f(w)=a w/(1+bw), with x its next puncture, W at1,Wbar at∞. Write d=q_c/(2α). The daughter spectator punctures are s_−=−ad/(1−bd), s_+=ad/(1+bd). Normalize s*=0,s=1,W=∞. Then
t=(s_+−1)/(s_+−s_−),  r=t(x−s_−)/(x−1),
a_*norm=α^{-1}[1−(a−b)d]/[1+(a−b)d].
Here t,r~d^{-1}; the normalized daughter PCO p is O(1).

Choose move order parent PCOs→W,Wbar first, keeping the daughter X+2 on that daughter; then daughter PCO→Y. Exact split local ghost OPE of the first part, independent of daughter p, was checked in D469: intrinsic ordered bc residual
−1/(s*−b)+(s−s*)/(s*−b)^2+1/(s−b)
times (s*−d)^2(s−d)^2/(s*−s)^2, differentiated by (∂b+∂d)/4 at p, gives −1/4. Including the exterior raw ordering factor (same D461 calibration), the parent-only raw coefficient is +1/4. On varying invariant separation s=−log δ_s*s, the direct Wick factor gives −V ds/4; at fixed plumbing q, ds=−dlog a, hence +V dlog a/4. This is the D469 independently checked local sign, not a fit. The parent-only reference W,Wbar differs from W,Y by the last lower move Wbar→Y. Its raw lower primitive components follow directly from the once-fused D463 vertex:
U=−dlog a/(4x)+dx/(4x²)
(the finite q_PCO→∞ limits of −(q−x)^2/[4q x(q−1)] and (q−x)^2/[4q x²(q−1)]). Thus the first two moves give
V_parent=¼[(V+1/(4x))dlog a+(W−1/(4x²))dx],
where V,W are the actual parent PCO-pair rational functions of D469, not yet orbit averaged.

The third move is exact simple fused ghost algebra. In normalized coordinate W→∞, its radial and Y-translation kernels before the exterior raw minus are
R_rad=t(r−p)^2(t−1)/[16 r(t−p)(r−1)],   R_r=R_rad/[r(r−1)].
Hence V3=−R_rad dlog a_*norm−R_r dr and the attached primitive−V3 has limit
−[dx/x²+(x−1)/x dlog a]/16.
Indeed dlog a_*norm=O(d), d t→−1/(2a), d r→−x/[2a(x−1)] (here multiplication by small d, not exterior differentiation), d R_rad→−1/(32a), and R_r/d→ t_{−1}/(16 r_{−1}²). The first radial terms cancel at leading order and the translation term gives this limit. All these rational signs/limits, including alt parent switch, are asserted by check_absolute_edge0.py.

Combining with −V_parent gives the exact outer edge0 limit
\[
 E_0=-\tfrac14[W\,dx+(V+\tfrac14)\,d\log a].
\]
It applies before parent orbit averaging to every normal parent map, thus to central and both tails.

## C. Other edges: orbit reduction, generic exact tails

First compare changes of the **actual** daughter PCO while keeping the labelled reference fixed. Difference of J is the componentwise actual vertical transgression, because the two-vertical correction is zero. No PCO moves across the outer neck in this comparison, so canonical fixed-q BPZ factorization has no negative q powers. Its leading ground cubic has degree p=1 and gh g=4−G_c. For i0 (s*,s), V or c0Y φ sum −3/−4; i1 (s,Y), c0C φ−3; i2 (Y,W), mixed gh3 absent; i4 (Wbar,s*), mixed gh1 φ−3: the ξ-only daughter vertical move has wrong bare φ charge. Only i3 (W,Wbar) g2 C=cη is allowed (c0V has φ−3). With node at1, cubic ηξ difference proportional to 1/(1−p)−1/(1−p0); the common bc/matter/CP factor does not depend on p. The uniform daughter orbit p∈{1/2,2,−1} has mean 1/(1−p)=1/2, equal to p0=−1. Thus **representative p0=−1 gives the exact orbit-mean constant and generic tangential regularity propagates to every p** (the difference canonical finite). This is not replacing individual finite-q amplitudes by representative.

Parent PCO changes similarly give canonical componentwise vertical transgression on the outer fixed-q boundary, now with the degree-zero daughter cubic and lower transgression. In i3 representative p0=−1 maps to the midpoint under the Möbius frame W,Wbar=0,1 and node∞, so its c0Y/ξ¹ cubic is zero exactly, as is physical V; i4 has no gh0 mixed intermediate. Thus the leading J is independent of parent PCO choices in these two edges. For i1/i2 the degree-zero canonical daughter physical/dual + Y is the same normalized cubic and BPZ phase (D469 fixed-q sign audit); complementary lower4 fields are cyclic rotations of the same [s*,s,W,Wbar], with cyclic exterior parity + and same geometric families. Under matched parent PCO change their lower transgressions are identical as parametric one-forms, while the integrated paired orientations are opposite. Hence their paired difference is independent of the parent PCO choices. In both arguments the lower path may be chosen for fixed q'>0; we do not infer a uniform bound for that path across the inner neck. Outer tangential regularity alone transfers canonically, and the actual J product configurations are the ones for the joint Laurent lemma in A.

For each tail at α=3 choose parent representative p=p'=1/2 in its two cubic components. This is a genuinely matched configuration in both cyclic pairings: C²(z)=x(z−1)/(z−x) swaps M(p) with M G(p) for each of the three orbit sites, exact generic α,q' identity (check_absolute_pairing.py). Thus p=p' representative self-swaps; in the other pairing the right parent cyclic shift C is applied as constructed. Swapping the two parent PCO labels has no effect on J by the same two-vertical zero. The parent orbit reduction does not assume the individual E1,E2 parent-independent, only their paired difference independent.

The generic QQ(q') tail calculation check_tail_laurent.py uses tracked-precision Laurent expansions of the rational actual J in q_c, in the projective W∞ chart (removing exact infinity factors; η at infinity has leading 1/u term killed by the explicit ∂ξ derivative, keep the u^-2 coefficient). Precision of each series propagated by min cutoff, valuation and inversion; constant assertion requires known precision>0 and no negative powers. The eight representative calculations at α3, parent p=p'=.5 and daughter p0=−1 are exact rational identities:
- E1_L=E2_R=(-6t^4−48t^3−1152t²+62208t−373248)/(t^6−64t^5−560t^4+92160t^3−933120t²−11943936t−26873856).
- E2_L=E1_R=(t^4−16t^3+1824t²+20736t−62208)/(48t^5+384t^4−61440t^3−497664t²−995328t).
- E3_L=0, E3_R=(t+36)/(32t²−1152t)=[∂_t log a_R−∂_t log a_L]/32.
- E4_L=E4_R=0.
Here t=q' (not length). Each output is the coefficient of dt, with the right/left orientation imposed afterwards. All generic tangential limits regular in outer q_c; paired identities hold for the full parent/daughter orbit means by above reductions. These are symbolic QQ(t), not probabilistic or finite-prime spot checks.

For compact parent at α3 all five generic QQ(x) full-orbit axis functions are certified by existing check_compact_laurent.py in D469. E1+E2 is odd under x↔1−x; E3=1/[32(1−x)], E4=0; E0 agrees B. This completes all incident axis assumptions needed in A, at fixed α3.

## D. Axis integration gives absolute P3

By A, the full A(T) differs from the sum of q_c→0 tangential axis integrals (retaining inner cutoff q'≥q_c) by O(q_c(1+T)). These axis integrals are now all computed. E1 and E2 cancel exactly in the compact by x symmetry and in the tails by both paired identities with opposite orientations. E4=0. E3 compensates precisely the surplus logarithmic radius term in E0: compact E3 integrates equally to dlog a0/32 by the symmetric cutoff x0,1−x0, and tails E3_L−E3_R=(dlog a_L−dlog a_R)/32 with the two oriented q' integrals. This holds at the same finite inner cutoff, including the finite part of the radius derivative, not merely the leading log. Thus total
A(T)=−¼∫_{lower4 cut at q_c}[ W dx+(V+1/8)dlog a0]+O(q_c(1+T)).
The endpoint V+1/8=O(q'), W bounded averaged (D469 exact), so the full limit is P(3). There is no arbitrary additive constant; pure corner residues have canceled in the exact oriented axis integral and no extra constant in the controlled remainder. Apply independent chart-difference theorem to any α≥3 along compact intervals: A0(α)=P(α).

In particular absolute normal first-word values at α3/5/8 are now the exact F,G functions of D469, not fitted extrapolations. Their chart dependence is expected by this explicit source-sensitive marked coefficient, despite leading W4 physical calibration. The physical U(1) Jacobian still requires the second word (including its retained normal EOM subtraction), parallel spectator kernel and canonical BV/measure transport. No physical c_half or general S theorem is implied.

## Reproduction

`python check_absolute_edge0.py` generic local/cubic/third-move algebra and alt switch; `python check_absolute_pairing.py` exact compact antisymmetry, C² swap, radius derivative, daughter average. `python check_tail_laurent.py 1 L` etc for eight representative tail identities (1,2,3,4 × L/R; each tracked precision, α fixed3); existing `python check_compact_laurent.py 0` through 4 full-orbit compact identities. D469 exact antiderivative `check_transport_exact.py` evaluates P. The proof uses actual compatible oriented chains, no unverified assertion of globally degree-one moduli cover or of physical normalization outside the selected word. All reviews AI-only.
