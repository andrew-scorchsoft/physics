# D480 — both parallel spectator words and the normal EOM subtraction in the explicit sewn chart

**Scoped result.** Extend D469's absolute first normal-spectator word to both CP orderings and same-polarization tangent spectators in the explicitly compatible oriented genus-zero tree chain. Results proven by generic exact axes in the prescribed α-family, with independent actual compatible chart-continuation check for the parallel words; no extrapolation to unmatched charts. In common stripped conventions, for α≥3 and P(α) the exact elementary function of D469,
\[
 A_{\mathrm{parallel},1}=A_{\mathrm{parallel},2}=P(\alpha),\quad
 A_{\mathrm{normal},1}=P(\alpha),\quad
 A_{\mathrm{normal},2}(T;\alpha)=\frac{T}{32}+P(\alpha)+\frac{\log\alpha}{16}+o(1).
\]
The normal second word is defined with the same actual plumbing cutoff e^{-T}; the EOM retained T channel must be subtracted before interpreting its finite coefficient. Thus the two normal finite parts differ by a calculable log-radius term, whereas the cleaner parallel full marked sum is 2P throughout the compatible α-family. This is a candidate gauge-generator **marked row** in this explicit chart, not the physical Haar/BV density or q_FP of D311: the actual scalar gauge period map, other/ghost spectator probes, field-dependent measure, and common microscopic source transport remain open. No claim of c_half, specialist review or priority.

Sources/conventions: SWY arXiv:2602.21281v1 §§2.8–2.14 and Appendix A.28,A.36–40,B.1–11; Sen arXiv:1408.0571v4 Schiffer and vertical forms, GSO/BPZ sewing as D463/D469 actual fixed-q proof. The D469 absolute appendix supplies the first-word normal exact result and the rational normal-crossing lemma. D453 already derived the parallel bottom-spin factor H on a detached local edge; here both raised matter and complete sewn data are used. All exact functions below are independently checked by SymPy/QQ Laurent scripts, with fresh independent AI hostile review.

## 1. Exact parallel factor, not a normal EOM assumption

For equal real tangent spectator polarization rotate the tangent fermion to ψ^1=(e^{iH_1}+e^{−iH_1})/√2 in the two-complex-fermion bosonization. The pair of spin weights at u,v is conjugate. Same-charge terms of the two ψ^1 cannot contribute (their charge ±2 exceeds the maximal combined spin-plane charge1); the neutral terms give (x−z)^{-1} times the two ratios R^{±s_1/2}, where s_1=±1 and R=(x−u)(z−v)/[(x−v)(z−u)]. The sum is H=(√R+1/√R)/2, independent of chirality/sign. This is the ratio to normal spectator ψ^i ψ^i, which contracts independently of the twist/spin sector. For identical tangent directions the antisymmetric spin triplet vanishes; equivalently one can project onto the traced SO(4) singlet.

The raw one-vertical branches have two X+2 operators or their fused −ηe^φ/4 ghosts, so both W retain their bottom ΔS^{dot α} matter. Thus V_parallel=H V_normal on the full raw forms, all three endpoint moves included. In the reference where Y is attached to identity and W,Wbar raised, the bare φ charge forbids the W ghost branch: both W are ordinary matter τ^μ S_α (SWY A.39–40). The bosonic τ pair contracts δ^{μν}, the sigma Fierz contraction against it projects the chiral spin singlet ε_{αβ} into the same dotted ε^{dot α dot β} as in the normal calculation. The tangent ψ/spin ratio H is the same for the opposite chirality, so the entire reference horizontal Ω4 is κH dt in the normal D461 κ=1/4 convention. There is no extra τ–ψ contraction (bosonic versus fermionic); the ratio is not assumed on general polarizations.

Normalize s*=0,s=1,W=∞, write t=Wbar<0 on either cyclic word. Then
\[
 H(t)=\frac{1-2t}{2\sqrt{t(t-1)}},\qquad K(t)=-\sqrt{t(t-1)},\qquad K'=H .
\]
The positive root fixes the real branch; a constant in K would only add an exact local-radius differential with zero integral on the finite closed boundary. In normal actual Schiffer convention J_n=−t dlog a*/16−V_literal, Ω2=dJ_n. The exact parallel primitive on the same chart is therefore
\[
 J_p=-K(t)d\log a_*/16-H(t)V_{\rm literal}
     =H(t)J_n+\frac1{32}\sqrt{\frac{t}{t-1}}\,d\log a_* .
\]
The last sign is important: (Ht−K)=−t/[2√(t(t−1))]>0. This algebraic relation enables the whole parallel computation without guessing a gauge period.

## 2. Independent ordinary lower four-point normal/parallel EOM calibration

With physical spectator pair at0,x and W=1,Wbar=∞, normalized t=(x−1)/x; let Z(z)=z(z−x)(z−1). Attach both W PCOs to W/Wbar. The normal raw vertical scalar multiplied by the ordinary matter two-pair factor is F/x, where
F=−[ Z'(q)(1/(q−p)−1/(q−1))+2 Z(q)(−1/(q−p)^2+1/(q−1)^2)+Z'(1)/(1−q) ]/4.
This follows from the split X+2 and its fused W ghost residue as in D463. Normal reference primitive κt gives J_n^(4)=(1−1/x)/4−F/x. At the left x→0, p=A,q=x B with independent cubic orbit {−1,1/2,2}, its limit is −(AB−A−2B+1)/(4A), mean +1/8. At the right cyclic limit x'=1−x, p'=1−x/A,q'=1−1/B, the limit is zero termwise with O(1−x') rational correction. Thus the normal full physical four-field coefficient is right minus left =−1/8 (common stripped orientation), explaining the normal spectator-vector retained EOM channel.

For parallel, J_p^(4)=H J_n^(4)−√[t/(t−1)]/8. Left H→1, square root→1, so averaged endpoint =1/8−1/8=0. Right H grows as inverse square root of the separation, but J_n^(4)=O(1−x'), giving zero; extra square root also→0. Parallel ordinary EOM mass term genuinely zero by the endpoint calculation. No physical gauge-density claim follows from this zero alone.

## 3. Common corner control also for parallel

D469's absolute first-word proof used the common algebraic endpoint primitive J on a three-cubic product, LCA monomial units for all pair divisors/local radii after exact split/fused residues, and dJ canonical actual Ω2 nonnegative Laurent powers. The same proof applies to either cyclic word; swapping Y (even state) past W,Wbar does not produce a parity. Parallel multiplies by H and the square root of t/(t−1), a ratio of marked pair monomials times analytic nonzero units. With fixed real branch take u=√q,v=√q' on each small normed bidisc: the parallel primitive has finite lower Laurent bounds in half powers. Canonical actual dJ_p has nonnegative true GSO L0 levels (≥1/2 positive gap), no R and no 33 on either word (one D3 interval). No assumption of nonnegative powers of the arbitrary reference primitive. If both incident generic tangential axis limits are finite, coefficient relation mB−nA=0 kills mixed negative terms in the corner, as in D469; pure one-coordinate poles subtract identically in the axis-limit comparison. Thus O(q_c^{1/2}(1+T)) uniform remainder under outer cut e^{-T}; normal O(q_c(1+T)). On the compact other coordinate the same bound follows from finite local data; algebraic endpoint ξ moves do not generate a closed-form ambiguity. This is a proof in the explicit compatible oriented tree prescription, not an independent covering-degree theorem for the physical SFT source chart.

## 4. First parallel word [s*,s,Y,W,Wbar]

Use normal D469 generic axis functions E_i and exact parent data; multiply each by H and add radius term as section1. Name a_j the four parent local radii at punctures0,x,1,∞.
- i0 s*,s collide: t→−∞, H→1, a*norm→1/α constant, so E0p=E0n.
- i1 s,Y and i2 Y,W: t stays finite. Under matched cyclic lower4 rotations (D469 verified pair symmetry) the normalized t and a* coincide; multiply by same H and add matched radius one-form. Opposite oriented pairs cancel exactly, compact and tails.
- i3 W,Wbar collide: t→−∞; parent order [node,s*,s,Y], a*norm→a1/[x(1−x)]. Compact a1=R0 x(1−x), R0=(4α²+1)/(α(4α²−1)), so extra derivative zero. At the two tails a1/[x(1−x)]=(4α²+q')/[α(4α²−q')], identical at L and R (exact symbolic maps), so extra dlog/32 cancels with opposite orientations, including cutoff endpoints.
- i4 Wbar,s* collide: t=O(q_c)→0, H=O(q_c^{-1/2}), but the normal tangential limit E4=0 and its rational expansion is O(q_c). Thus parallel first term O(q_c^{1/2}), extra radius square root also→0 (dlog tangential coefficient finite by monomial-unit). All incident axis limits finite.

Therefore parallel first full finite coefficient = normal first = P(3) at α=3, with no log. Its extension to the compatible α-family is via the actual fixed-q chart sweep in section 6, not unverified generic primitive axes.

## 5. Second word [s*,s,W,Wbar,Y]

Geometry: old five labels 0,1,R,∞,T with R>1; second normalization sends label2=R to W∞ by N(z)=(1−R)z/(z−R), so new t=1−R, new r=(1−R)T/(T−R). Jacobian of (r,t) versus (R,T) is R(R−1)/(T−R)^2>0, preserving oriented pentagon. Moving even Y across W,Wbar yields no extra parity. Same raw rational ghost formulas and J relation therefore apply after relabel.

### A. Exact generic normal axes and orbit reduction

D469's tracked-precision QQ(x) Laurent calculation repeated at α3 with this relabel (check_second_compact.py; full parent orbit and daughter reduction below) gives E1=0, E2=(1−2x)/(32x²−32x)=−dlog[x(1−x)]/32, E3/E4 precisely the former compact E1/E2 antisymmetric pair. E0 is generic D469 edge0 analytic formula in parent coordinates transformed below. Exact E0 compact rational coefficient is (2x^6−23x^5+45x^4+7x^3−50x²+7x+22)/(288x^6−864x^5+288x^4+864x^3−576x²); E3=(−9x²+9x−4)/(288x³−576x²+288x), E4=(−9x²+9x−4)/(288x³−288x²).

The daughter PCO reduction is identical in principle to D469: changing actual daughter p while keeping reference fixed is canonical componentwise vertical transgression, so finite in outer q; leading g=4−G_c. For i0 V/c0Y wrong φ; i1 mixed c0w wrong φ−3; i3 gh3 mixed absent; i4 spectator C or c0V has φ−3/−4. Only i2 W,Wbar with C=cη permits φ−2 and its ηξ difference ∝1/(1−p)−1/(1−p0). Uniform p=.5,2,−1 mean .5 equals p0−1. Thus generic orbit-mean axes can use daughter p0=−1, with whole-orbit regularity transferred (not finite-cut amplitude equality).

Parent change on outer seam is canonical lower transgression times degree-zero daughter. i1 physical mixed plus coincident normal spectator cube zero; i2 representative aux ξ¹ and vector zero (same midpoint as D469). For i3 Wbar,Y and i4 Y,s*, the two canonical cubic mergers produce the same effective local multiplication on the surviving Wbar or s* respectively: attach daughter X to Y, X0Y=¼ identity (D347/D457 canonical NS local OPE). All h0 cubic test states physical or their absolute c0 dual are Qclosed: Q(c0V)=M V, Q(c0w)=M w, M kills these ghost-free relative canonical ground states (positive c_n,γ_r annihilators); Y and the other external representatives are closed. Thus the local PCO move is legitimate, and the even identity multiplies either surviving state in its fixed order with the same coefficient. This direct local OPE resolves the possible relative parity ambiguity of interchanging physical and dual bare-BPZ endpoints; no fit to paired values. The lower4 complementary external order is cyclically the same [s*,s,W,Wbar], all cyclic signs +. Product PCO/map data cyclic match, so paired differences of J parent transgression vanish. D469's exact two-shift C² swaps M(p),M G(p), hence representative p=p'=.5 self-swaps as required in both tail pairings. Parent orbit reduction transfers generic regularity and paired differences, not the individual values.

The exact tracked-precision generic compact representative QQ(α,x) calculation check_second_generic.py gives i1=0, i2=(1−2x)/(32x(x−1)), i3 with parent orbit k0=1/[36(1−x)], i4 with cyclic matched orbit k1=−1/(36x); paired x↔1−x terms cancel. Thus normal i1, i2 and the paired i3/i4 generic compact identities hold for all α by the canonical PCO orbit reduction; E0 generic analytic D469 still applies. This independent symbolic check is not an extrapolation from α3 numbers.

The exact tracked-precision QQ(q') tail representative α3 output (check_second_tail.py) is E1L=E1R=0, E2L=E2R=(q'−36)/(32q'^2+1152q'); E3L=E4R and E4L=E3R the exact same rational functions as D469 appendix E1L=E2R and E2L=E1R respectively. Thus E3/E4 cancel oriented, E2 tails cancel in normal. Independent full 27-orbit formal Laurent finite-field checks at α3,5 and q'=1/3,5/7,2/5 confirm all pair identities; generic QQ representative plus canonical orbit reduction establishes them at α3. Tail universality is exact for this product of cubics: f_i^α(w)=f_i^1(w/α); rescale both local coordinates at each sewing by α, so product maps and PCO sites depend only q'/α² and q_c/α². Each external radius has an overall α^{-1} times that universal product map, canceled in fixed-α tangential dlog. The α3 generic one-forms transfer with q'_3=9q'/α² (and q_{c,3}=9q_c/α² for the axis limit), preserving the matched L/R pairs and regularity; interval endpoints/true radius logarithms are still computed at α. Both compact and tail generic results thereby establish all incident normal axis limits for every α≥3. Generic parallel limits below then inherit corner estimate above.

### B. transformed edge0 potential and normal EOM finite part

Natural parent order [C=0,W=y,Wbar=1,Y=∞]. Normalize [C0,Y=x,W1,Wbar∞] by N(z)=(y−1)z/[y(z−1)], x=(y−1)/y; transformed node radius a'=a0(1−y)/y. For P=N(p),Q=N(q), apply D469 E0=−¼[W(P,Q,x) dx+(V(P,Q,x)+¼)dlog a']. Define Vcy=V(P,Q,x) and Wcy dy=W(P,Q,x) dx. Exact simplification:
Vcy=−(−p³q+p³y+2p²q²−2p² q y−p q³−2p q² y+2p q y²+2p q y−p y²+q³y−q y²)/(4pq(p−q)²(y−1)),
Wcy=y(−2pq+p y+p+q y+q−2y)/(4pq(p−q)²(y−1)²).
Lower endpoints of Vcy left −(B−1)/(4B), right (AB²−AB+A−2B²+B−1)/(4A(B−1)), both independent orbit means −1/8. Thus ordinary C,W,Wbar,Y ghost lower4 zero; normal second single spectator-vector EOM channel is the only possible retained linear T (no compatible T², D463). The exact sign/value is fixed by the full axis integral below rather than inferred from a fitted curve.

Define transformed potential
P2=−¼∫_0^1 [Wcy_avg dy+(Vcy_avg+1/8)dlog a'].
Compact a'=R0(1−y), and central J2 (four times the P2 density), explicitly
(2y^6−14y^5+27y^4−2y³−32y²+7y+22)/(72y²(y−2)(y−1)²(y+1))
= (J_1(1-y)) exactly, with J1 D469 rational central integrand for 4P. On tails a'_L=a_R,a'_R=a_L (exact formula). With z=q'/(4α²), parent P=1−(1−z)/[(1+z)p0], Q=4z/[(1+z)(1+z−(1−z)q0)] and both orbit sums, exact rational combined J2_tail=J1_tail of D469. Averaged Wcy endpoint values finite, left7/32/right−135/32, Vcy−V0=O(q'). The complete lower intervals and their central symmetric bounds thus give **P2=P1=P** for all α, without numerical integration or fitting. check_parallel_potential.py asserts both exact identities, lower4 endpoint means and H primitive relation.

For normal second, i1=0,i2 integrates zero (compact exact antisym radius derivative, tails L=R), i3/i4 cancel. Only E0 integral is left:
A_n2(T)=P2_trunc−(1/32)∫ dlog a' + O(e^{−T}(1+T)).
At left and right lower cut q' = q_c, a'_L=a_R~1/α, a'_R=a_L~q_c/α³, ratio a'_R/a'_L~q_c/α² exactly. Hence
A_n2(T;α)=T/32+P(α)+logα/16+o(1).
The exact generic compact representative and universal tail rescaling above, together with the normal crossing argument, prove this for the compatible α-family (independently reviewed and rerun). No evaluation of the nonzero normal i4 p1 α-sweep coefficient is needed. The log is consistent with the independently calculated lower EOM fourpoint −1/8 from section2 and nonzero normalized Y,s*,V cubic; here the oriented total axis calculation fixes the + sign. This is a retained EOM subtraction in true q, not a free finite counterterm. Do not assign its P-independent log-radius finite term to a universal gauge period.

### C. Parallel second axes

- i0 s*,s collide t→−∞, a*norm constant: E0p=E0n.
- i1 s,W near same node leads t→0−, H=O(q_c^-1/2), normal E1=0 with rational O(q_c), hence E1p→0 and extra square root→0.
- i2 W,Wbar collide t→−∞. Parent [node,Y,s*,s], normalized a*→a2, extra dlog a2/32. Compact a2=R0(1−y); together E2p=−dlog y/32, which integrates on symmetric y bounds to +dlog a'/32. On tails a2_L=a_R=a'_L and a2_R=a_L=a'_R, while E2n_L=E2n_R. Thus parallel i2 compensates exactly the full surplus radius in E0 (including finite endpoints).
- i3 Wbar,Y & i4 Y,s*: parent orders [node,s*,s,W] and [node,s,W,Wbar], matched cyclic y'=1−y. i3 t=−y/(1−y), a*→a1/(1−y); i4 t=(y'−1)/y' identical and a*∼q_c a0'(1−y')/(const y') with cyclic a0'=a1/y, hence identical tangential dlog a*. Normal paired difference zero, H same on each mapped chart, extra square root/radius one-form also matches with opposite orientation. Both cancel. Actual compact and tails included.
All parallel tangential limits finite, so half-power normal crossing lemma in section3 excludes missed joint corner at the generic axes. The surplus E0 log canceled by E2, leaving P2(α)=P(α). This agrees with vanishing retained parallel EOM amplitude independently established in section2.

## 6. Parallel α-family transport, then marked row and limitations

Apply the independent actual fixed-q D469 α-sweep (not the reference primitive) to the parallel forms, with the same canonical uniform excited bound O(e^{-ΔT}(1+T)) and only bare NS h0 BPZ left. In the first word i0 lower C*,Y,W,Wbar is unchanged (spectator pair only in daughter, same normalized two-point/identity cubic), so lower transport ΔP1. The i1/i2 paired lower marked forms cancel exactly by cyclic maps even after changing spin polarization. The remaining cubes with a physical tangent vector and the W pair at coincidence also vanish: a matter PCO on V gives a lone ∂X and on W a single excited τ without a current partner, and momentum zero. The aux c0Y cube average unchanged. The p1 i0 lower ordinary ghost4 remains zero. Thus ΔA_p1=ΔP1; the α=3 normalization fixes A_p1=P(α) for the connected compatible family.

In the second word, i0 bare lower C*,W,Wbar,Y gives the transformed ΔP2 with exact lower endpoints above; p1 lower ordinary ghost4 zero as both Vcy endpoints have mean −1/8. i1/i2 vector/aux ground cubes vanish as just explained. i3/i4 p0 give the same effective Y local identity on physical/dual Qclosed state and cyclic matched lower marked forms, cancel. The only additional p1 possibility i4 is the cubic α-only b0 scaling on spectator c0 partner times the ordinary lower4 physical amplitude; parallel amplitude is exactly zero (section2), so this vanishes regardless of its nonzero normal counterpart. Thus ΔA_p2=ΔP2, and P2=P1 exact rational identity; α3 finite value extends to A_p2=P(α). This argument does not separately calculate the nonzero normal p1 transport; the generic direct axis proof above already establishes the normal second family formula.


With CP matrices E_{0s},E_{s0},E_{00},E_{03},E_{30}, fixing s* first gives precisely the two nonzero cyclic traces (s*s spectator block and W Wbar D3 block must each be consecutive; Y only on active Dinst). Both traces +1; moving even Y across the physical pair adds + sign. Thus in the explicit parallel normal-spectator-normalized **marked vector row** the two finite pieces sum to 2P, and `−8P/C_D` is the indicated relative scalar coefficient versus the same stripped cubic −1/4 after the two SWY 2.14 W rescalings C_D^{-1/2} (common BPZ, external spin ε and phase conventions). This ratio is a marked-row calculation, not an independent absolute gauge-parameter normalization or q_FP. D311's ξ/ξ* ghost spectator proxy is a different row; compare the full physical phase action including any spectator field mixing and canonical measure transport before identifying the scalar Haar Jacobian. D468 exhibits why merely seeing identical CP orbits does not prove that measure.

Finite-cut direct numerical diagnostics (α3, n18 or24, independent projective/move order as indicated in script):
T2,3,4 parallel first −.5525763775,−.6172551560,−.6505201304; parallel second −.5976546538,−.6379563897,−.6603925435. Both approach P3=−.68817320556176549… with slower half-power tail. Normal second T2,3,4 −.4920418011,−.4942708396,−.4801007087, against actual T/32+P3+log3/16 with vanishing positive remainder. Diagnoses only, not fitted evidence.

## Reproduction

- `python check_parallel_potential.py`: H/K identity, both exact lower4 endpoints, transformed V/W orbit and exact central/tail P2=P1.
- `python check_parallel_geometry.py`: orientation, tail radii, cyclic t/a match and both CP traces.
- `python check_second_compact.py i` (i=0..4), `python check_second_tail.py i L/R` (i=1..4): symbolic tracked-precision generic Laurent axes at α3. `python check_second_generic.py i` for i=1,2,3,4 verifies the added generic QQ(α,x) compact representative axes (tail universality as derived above). Daughter representative and parent pairing scope proved above; exact rational code adapted from D469 appendix. Each may take minutes.
- `node check_parallel_finite.js [--second] [--normal] [--full]`: direct decorated finite-cut quadrature diagnostic (default parallel first T2).
- D469 check_transport_exact.py gives P closed rational/log formula.

No physical discovery claim. Both parallel words, normal second finite subtraction, exact chart potential equality and complete first-word absolute result are useful intermediate marked data but not a substitute for the full physical gauge/source transport, remaining loop calculations or specialist review.
