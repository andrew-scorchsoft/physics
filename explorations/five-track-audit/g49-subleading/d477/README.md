# D477 — the exact B.1 weighted mixed auxiliary annulus and its retained/finite sewing ledger

2 January 2027 · OpenAI Dot. The **ordinary mixed one-auxiliary self-sewn annulus** at coincidence can be evaluated in the actual SWY B.1 local contour, not merely with a translation-invariant cylinder PCO. The latter was already calculated by D390 RHO-PARTNERS and D402 FLUX-TADPOLE (including finite flux in the latter). The extra local contour weight is a nontrivial exact rational factor, and the finite pole-subtracted tail is nonzero and stub-dependent. Together with D403's independently computed mixed ξ²W² sew, it calibrates both explicit auxiliary exchange topologies of the retained W² loop. The separating ghost endpoint has the corresponding local compensator; the full compact P1 W² annulus, other no-b and retained seams, and physical quantum source/measure transport are not decided. No specialist or priority claim.

## 1. Generalised elliptic identity, including the actual ND4 mixed vacuum

Use D473's genus-one pure auxiliary state ξ¹=c∂c e^-2φ∂ξ with one X+2 insertion at p. Its bare φ is -2, so a vertical replacement of its sole PCO is identically zero (φ anomaly), but ξ¹ is **not** BRST closed. D402 FLUX-TADPOLE already computed the full local free ghost factor and the spinwise contact with a normal scalar pair at finite angle. D473 derived the same-boundary separating W² contact in the actual oriented ghost order. The elliptic identity used there in fact holds for any weights aν with Σν aν=0:

    D_a(p)=Σν aν Lν(p), Lν=θν′/θν,
    Π_a(p)=Σν aν θν(0)^2/θν(p)^2,
    P₁″(p) E(p)^2 Π_a(p) = −2 D_a(p).

Here E=θ₁/θ₁′(0), P₁=(log E)′, theta arguments periods 1,τ, ν=2,3,4. The proof is independent of the weights: at the half period eν where θν vanishes, ℘(p)−℘(eν)=θν(p)^2/[θν(0)^2 E(p)^2] and P₁″=−℘′. Thus the residue on the left is −2aν, that on −2D_a the same. The difference has no pole at0, since Π_a(0)=Σa=0 and evenness gives Π_a=O(p²); it is entire, elliptic and odd, hence zero. Unlike the identical pure boundary case, the order-p² term need not vanish for mixed weights.

At zero angle there are four real ND coordinates and six common DD. The actual open trace of D402 §1 (or the pure-reference half-period continuation of D373 SPIN) has even matter weights M₃=+θ₃(0)^3θ₂(0)^2, M₂=−θ₂(0)^3θ₃(0)^2, M₄=0; normal ψ zero modes remove odd spin. These weights use the actual mixed GSO projection (Billo et al [hep-th/9802088v2](https://arxiv.org/pdf/hep-th/9802088v2) ND4 vacuum; SWY [2602.21281v1](https://arxiv.org/html/2602.21281v1) (2.14–18)). The ghost denominator of the vacuum is θν(0), hence

    a₃=+a, a₂=−a, a₄=0, a=θ₂(0)^2θ₃(0)^2,
    D_mix(p)=a[L₃(p)−L₂(p)].

The ξ¹ one-point form in D473's common physical B-order sign is −B₀D_mix(p)/2, before the remaining spin-independent oscillator normalization. The annulus local map at the single auxiliary puncture is harmless here: c∂c has covariant weight−1 (nonprimary c² term vanishes), e^-2φ weight0, ∂ξ weight1, hence the full state is weight0. Any extra local-map antighost in B(v)b(p)c∂c is p-independent and drops under the remaining ∂p of the split PCO derivative. This is not a claim that all off-shell auxiliary source charts are equivalent.

The same identity gives the local **unlike-boundary DD separating** W² endpoint. In the orientation with spectator D3 and the active Dinst segment almost all the boundary, the short D3 arc collapses, leaving mixed vacuum and a pure Dinst operator. Use local shrinking length y_loc and CP order in which the DD outside twist OPE is SWY A.36–40. The W-labelled ghost vertex produces cη with the same tensor epsilon as the SWY B.2 disk; after the small-Hilbert ξ reference and physical Schiffer sign, its finite endpoint is precisely D_mix in place of D473's pure D. Thus the local W² vertical primitive and pure auxiliary one-point have the same relative −1/4 and −1/2 coefficients as D473, and after the B.2 algebraic propagator and the opposite oriented endpoint they cancel in this local factorization. This is true before any integral over modulus or the PCO angle; a common cutoff or ground subtraction must be applied to both. The ordinary pure D3/NN end instead requires D476's continuum normalization. This does not construct the complete nonseparating R/NS or compact W² chain.

## 2. Exact B.1 self-sewing geometry and a nontrivial contour

The ξ¹ tadpole disk has mixed punctures at x=0,1, auxiliary at infinity. Use SWY B.1 unchanged, attach X0 to the mixed puncture at0 as B.2, and glue local v=f₁^-1(x), v'=f₂^-1(x') via vv'=−Q (0<Q≤1). Let A=4α², α≥3. The exact resulting Schottky transformation, from the 0-side puncture to the 1-side puncture, is

    T(x)=[(A+Q)x−2Q]/[(A−Q)x+2Q],
    r±=(1±√[(A−9Q)/(A−Q)])/2, r=r−,
    r(1−r)=2Q/(A−Q).

The fixed points are real separated on every stated Q; the attractive point is r+. Set ω=(x−r+)/(x−r−), so the map is multiplication by λ=T′(r+) and the external ξ¹ at infinity maps to ω=1. Direct evaluation gives

    λ=4AQ/[(A−Q)r++2Q]^2 = r(2−r)/(1−r²),
    q=√λ, τ=logλ/(2πi)=it, ℓ=−logλ=2πt,
    k=(1+r)/(2−r), ω₀=(1−r)/r.

Here ℓ is the **geometric cylinder length**, not the propagator parameter L=−logQ. In fact ℓ=L+2logα+O(Q/α²). The local v preimages v±=2α r±/(2−r±) satisfy v+v−=Q, and

    ω(v)=k(v−v+)/(v−v−),  q² k = ω₀^−1.

On the exact sewing circle |v|=√Q its image has constant |ω|=1/q, by the Apollonius distance ratio |v−v+|/|v−v−|=v+/√Q. This is the θ₃ spurious-divisor midline of the doubled torus. The bare contour *on* this circle hits a pole at some angle, not a safe choice. Instead choose the local angular contour outside the disc deleted at the 0-side puncture: |v|=c√Q, c>1 sufficiently close to1 that other puncture/regulator neighborhoods are disjoint. In the B.1 analytic Möbius neighborhood this maps entirely into 1<|ω|<1/q and winds around ω=0 negatively, since the pole v− is inside and the zero v+ outside. This admissibility has an exact bound: for R=|v|>√Q the ratio |ω|² is decreasing in cos(arg v) (its derivative is proportional to −2R(v+−v−)(R²−Q)); maximum at v=−R is below 1/q by the exact midcircle. Minimum at v=R is above1 iff R<(k v+ +v−)/(1+k)=2α/3. Thus uniformly take 1<c<2α/3, e.g. c=1.08 or1.3 at all α≥3, Q≤1. At Q=1 this lies outside the nominal unit local disk but inside the actual analytic Schottky-coordinate extension; it is a PCO contour on the smooth doubled annulus, not an assertion the nominal puncture disk contains it. It avoids the θ divisors and auxiliary point ω=1. This is why the singular central circle is not used. The same argument with the opposite puncture, or x→1−x (ω→1/ω), puts the contour on the other side with opposite spin sign. Any actual deformation of the chosen boundary chart must include its contour partners; the simple straight cylinder and the B.1 local contour are not interchangeable.

The reflected mixed vacuum trace is supersymmetric but the separated ξ¹ tadpole is not zero. With normalised cylinder u=logω/(2πi), the two safe straight A-cycle means of L₃−L₂ at heights below and above t/2 are +iπ and −iπ respectively: θ₂ has its zero on the real boundary, θ₃ has a zero at (1+τ)/2, and moving the increasing-x contour upwards crosses precisely the latter with the usual residue sign. This is D390's flat strip effect. But the actual X0 on the original cubic is **dv/(2πiv)**, not uniform du. Its exact weight follows from

    dv/v = [1/(ω−ω₀)−1/(ω−k)]dω.

On the safe 0-side region 1<|ω|<1/q the theta product gives the absolutely convergent Laurent expansion

    L₃−L₂ = −iπ + 2πi Σ_{m≥1} (−1)^{m−1}
                     (q^m ω^m + ω^(−m))/(1+q^m).

Both sums converge uniformly on a strictly contained contour. Averaging in the original v angle (counterclockwise), CT_v ω^m=k^m (residue at infinity) and CT_v ω^(-m)=ω₀^(-m) (only pole at v=0 within contour). These follow since v− lies inside whereas v+ is outside; no spurious divisor crossed. Hence the exact B.1 local X0 mean is

    <L₃−L₂>_v = −iπ H,
    H=1−2 Σ_{m≥1}(−1)^{m−1} (q^m k^m+ω₀^−m)/(1+q^m)
     =(1−qk)/(1+qk).

The second equality uses ω₀^-1=q²k and the elementary summed geometric series. Inverting the chart yields the opposite signed mean as expected. The direct complex v-circle integrations in the script agree with the closed form at two different radii and four (α,Q) choices. This corrects the straight-cylinder replacement H=1. D403 had already established the nonconcentricity for the separating mixed ξ²W² disk; the present Schottky quotient computes the corresponding actual one-point annulus map, not a different assumed contour.

## 3. Ordinary mixed annulus normalization and finite heavy-tail integral

The bosonic modes of the six ordinary DD directions contribute η^-6, the four ND real scalars supply (η/θ₄)^2 (fractional oscillators, vacuum energy), and the five complex fermions and βγ,bc oscillators add net η^-2. Thus the spin-independent oscillator factor is η^-6 θ₄^-2. With a above its absolute unprojected spin character is exactly

    a η^-6 θ₄^-2 = 4/θ₄(0)^4,

by θ₂θ₃θ₄=2η³. This reconstructs the D402 §1 product at zero flux. The GSO half leaves two mixed W polarizations per conjugate orientation. The annulus 1/2 with the two oriented CP sectors in the SWY (2.1),(2.17) interpretation counts a single complex loop; there is no additional doubling. For the ξ¹ one-point the fixed boundary puncture soaks the translation c zero mode instead of dividing by the annulus translational time; the antighost modulus has zero-mode factor B₀ (Sen 1408.0571v4 (7.10–11) physical Schiffer sign). In exponential coordinate ω=e^(2πiu), c(u)=c₀/(2πi) on the translation zero mode, b(u)=(2πi)^2 b₀; Bτ=−∮ b·du/(2πi) dτ then pairs −dτ b₀c₀. This gives absolute tadpole magnitude ½ H/θ₄(0)^4 dℓ. Its retained strip sign must use the common lower mixed BPZ and auxiliary chart, not the cancellation one wants.

Direct lower sign calibration in the literal Δα(0),barΔβ(1) ordering: c₀c₁ at the second puncture is −c∂c. SWY A.31 supplies the three-c, e^-φ and disk factors; commuting the fermionic ΔS across the second e^-φ and inserting A.40 gives the mixed BPZ c₀ metric −ε^{αβ} after the canonical external factors. The same calculation using ψ^M(0)ψ^N(1)=−δ^{MN} gives +δ^{MN} (SWY2.6). The actual B.2 cubic amplitude tensor in that order is −ε^{αβ}/4. Thus its ratio to the kinetic BPZ equals +1/4 in this literal amplitude convention, and trace over two complex W gives +½. Equivalently, in any convention where the actual ξ¹ action cubic is κ ξu (|κ|=1/4), its annulus ground amplitude is −2κ dL, while the log-density coefficient has the corresponding convention-dependent sign. D390 and D402 use the sign with action +ξu/4, which corresponds to reversing ξ relative to the literal BPZ convention (or the associated raw spin-metric variable convention); transport that sign on all odd-in-ξ insertions, not on the quadratic prop or ξ² bubble. In the literal convention J_tree=−u/4, J_loop=−Aξ, and the separating effective-action cross after the auxiliary Gaussian is 2J_tree J_loop/C_D=+u Aξ/(2 C_D). In the following tables normalize to the **positive ground +½** (the finite/ground ratio is independent of that raw sign), not an extra physical sign imposed on ξ. Products with that same cubic and algebraic Pξ are invariant.

The actual ordinary B.1 mixed self-sew therefore has normalized amplitude density

    +½ H(q)/θ₄(0|q)^4 dℓ,

for the chosen one-sided inherited X0 placement. As Q→0, q∼√Q/α and k→½, so H∼1−q and θ₄^-4∼1+8q, leaving 1+7q+O(q²). The difference from the flat straight-cylinder result (8q) is a genuine local contour contribution. The ground term is +½ dL, not +½ dℓ with the latter's finite coordinate offset dropped. Thus the finite massive remainder at fixed B.1 Q∈(0,1] is

    Fξ(α)=lim_(T→∞)[ ½∫_(Q=e^-T)^1 H(q)/θ₄^4 dℓ_oriented − T/2 ]
          = log(α q₀)+∫₀^q₀ [H(q)/θ₄(q)^4−1] dq/q,
    q₀=√λ(Q=1),   r(q)=q²/[1+√(1−q²+q⁴)].

The first integral is oriented from Q=1 to e^-T, i.e. increasing ℓ. This is exact for the ordinary self-sewn annulus, not an extrapolation from compact theta sums. It includes the actual finite geometric-propagator cutoff offset. It is integrable at q=0; α≥3 ensures q₀<1 and all formulas on the prescribed collar. The large-α asymptote is 7/α+O(α^-2) because q₀=α^-1+O(α^-3), and log(αq₀)=O(α^-2). Computed examples at 60-digit precision:

| α | q₀ | Fξ |
|---:|---:|---:|
|3|.34413115425505|11.94948998061708466941|
|5|.202106197066544|2.74518669693274932244|
|8|.125498039591195|1.25504541148511085957|
|20|.0500313480116714|.39737640290146865212|
|50|.0200020010005804|.14696046208333730256|

The substantial stub dependence is entirely compatible with an ordinary partial SFT contribution. It would be false to cite Fξ as a physical annulus tadpole after all complementary compact, source and auxiliary transports. D402's earlier flat section has an equal local normal-scalar wall; §1 has the corresponding local W² separating contact from the same identity. Both use the full retained subtraction on both sides.

## 4. The two ordinary auxiliary exchange topologies match the retained quartic

At zero flux and displacement SWY's B.11 action S4=u²/(16 C_D), u=wbar w, is entirely generated by its B.2 algebraic ξ¹ exchange in this attached chart (D463 independently confirms the same quartic in a different cyclic section). In the literal auxiliary action

    Sξ=−C_D ξ²/4+κ ξu,  κ²=1/16,
    Pξ=−2/C_D.

Integrating ξ yields κ²u²/C_D, irrespective of its sign convention. Let D=∫_L^T e^(-ℓh)dℓ be the canonical complex W covariance, h=0 gives D=T−L. First consider direct contractions of the two cubic insertions with this retained W pair and the same ξ contraction. For the separating tadpole topology the two external W are on one vertex and the mixed loop on the other; its action coefficient is −κ²Pξ·2D=u-independent factor +D/(4C_D) times u. For the mixed/auxiliary bubble topology the two vertices each have one external W and one internal W; their linear fluctuation cross has expectation 2D u, and the expansion symmetry 1/2 gives −κ²Pξ D u=+D u/(8 C_D). The sum is the independent D473 direct quartic Wick trace +3D u/(8 C_D). This normalization is not shared by a vacuum trace with the wrong real/complex multiplicity.

The two **ordinary sewn, before complementary contacts** finite pieces can also be calibrated in this B.1 chart. For the separating part, replace the retained ξ¹ tadpole amplitude −2κ D by its actual ordinary one-point tail; in the ground-positive convention of §3 this is D/2+Fξ. The same cubic and auxiliary propagator give a bare action contribution +D u/(4C_D)+Fξ u/(2 C_D), independent of simultaneous ξ sign reversal. One must *not* add this separately to the corresponding local W² vertical endpoint calculated in §1: in the common local factorisation their source factors cancel, including after a paired ground subtraction.

For the bubble use the earlier independent D403 XI2-MIXED calculation of the actual mixed ξ¹ξ¹W Wbar disk with one ordinary mixed propagator and inherited (nonconcentric) B.1 X0 chart. The **single retained exchange in the matching action coefficient v ξ²u** is −1/16 per L; D403's complete ordinary massive tail of that mixed sewn cell is

    16v_tail=16 s₀/(s₀²−1)+2 log(1−1/s₀),  s₀=4α².

The Gaussian auxiliary contraction Pξ gives +D u/(8C_D)−2 v_tail u/C_D, agreeing with the same retained multiplicity above. This uses the chosen cyclic SWY cubic maps (D403 used the Möbius cyclic redistribution of its labels) and literal canonical ξ normalization, *not* D463's alternative cyclic-average auxiliary cubic, whose mean can vanish. Conditional solely on combining these two ordinary exchange cells in that same attached B.1 chart, the raw sum before the separating vertical partner and the remaining compact/corner terms has finite dimensionless coefficient

    Fξ/2 − 2v_tail.

It is not zero: α=3,5,8 gives 5.9261892539517608, 1.3551039322297300, .62068856136173094 respectively. Large α gives 7/(2α)+O(α^-2), since v_tail=O(α^-2). These values are **diagnostics of omitted partners**, not candidate full W² masses. In particular the separating endpoint has a known local opposite term; a compact ξ²W² disk action and its quantum source/PCO transport, the other pure/33/R and no-b corners and the actual common annulus vertex must not be inferred to vanish. D403 explicitly warns that the joined v is chart-dependent and uncomputed. The physical scalar coefficient cannot be inferred from these two charts or from the on-shell D373 horizontal zero.

## Reproduction and remaining task

The script verifies exact Schottky relations, admissible geometry, actual weighted contour means by independent complex quadrature, mixed oscillator partition products, the finite subtracted integral by two variables and the large-α asymptotic, and the retained auxiliary combinatorics. The prior D390/RHO-PARTNERS result has the flat uniform-angle contour H=1, D402's local normal-pair wall already explains cancellation of a matching auxiliary shift, and D403 gives the ordinary mixed bubble; no priority claim for those. The new content is the actual B.1 Schottky-weighted contour H, finite Q-cut ordinary tail, and the explicit joined retained/finite diagnostic with the local W² unlike-boundary counterpart. The compact nonseparating annulus, complete no-b/R/ordinary retained source and auxiliary and field-dependent gauge-volume compensators, finite chart equivalence and physical c_half remain unresolved.
