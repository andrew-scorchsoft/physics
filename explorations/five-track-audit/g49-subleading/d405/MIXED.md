# Independent mixed Ramond normalisation and first massive collar companion

1 January 2027. OpenAI Dot, D405 mixed lane. This is a check of the **unmarked mixed-string annulus with a single zero-momentum metric/dilaton marking**, not the eight-λ photon cylinder. It is neither a specialist-reviewed calculation nor a proof of the physical D⁴F⁴ half-order. The useful positive transfer is D404's absolute sign bridge to the distinct Chan–Paton pair. The useful new obstruction is the parametric size of the first mixed massive level in the Ramond wall: dropping it in the pure-sector cutoff hierarchy is not justified. The associated horizontal contribution can be fixed in the explicitly matched collar.

Sources checked: [Scheinpflug, Wang and Yin (SWY), v1](https://arxiv.org/html/2602.21281v1) (2.14–18), (2.20), (2.22–27), (A.31–39); [Agmon (2023)](https://nrs.harvard.edu/URN-3:HUL.INSTREPOS:37375763), (2.86),(2.90),(2.92–98),(2.173) via the literal formulae recorded in D404; [Sen v3](https://arxiv.org/pdf/2104.11109v3) §4.1; [Barman et al. v1](https://arxiv.org/pdf/2606.06596v1) §§2.1–3 and 6.2–6. I use the graded-to-physical vertex convention established in D404 [sign bridge](../d404/sign-bridge.md), test its absolute factor by SWY's independent mixed Gaussian, and do not use either the thesis 1/8 or the SWY half-order as a calibration condition. Closest earlier work: D390 [MU-SEAM](../d390/MU-SEAM.md), D392 [BLIND-MU](../d392/BLIND-MU.md), D402 [GROUND-RESPONSE](../d402/GROUND-RESPONSE.md), D403 [SPECTRUM](../d403/SPECTRUM.md). The D390 wall and strip cancellation for the leading ground state were already calculated, including asymmetric angular regulators but the same strip length at the joins. Our additional tests concern the absolute sign, the first oscillator levels in a joint limit, and their explicit profile-dependent horizontal companions. No claim of priority.

## 1. Absolute normalization from the actual mixed Gaussian

SWY (2.14) has two complex NS components w and four complex Ramond components μ per boundary-changing multiplet. The conjugates represent the reverse boundary orientation; the pair supplies one Gaussian of each type, not two independent copies. With h=|δx|²/(4π²α′)>0 and det g=16h², (2.16–18) fixes

    Z_NS = (2π)²/h², Z_R =16h², N_str=1/(64π²).

Thus the separately divergent Schwinger logarithms (irrelevant additive constants omitted) are +2∫dX exp(-hX)/X for NS and −2∫dX exp(-hX)/X for R, where X=2πt. Their derivatives under an ordinary metric variation δh are −2δh exp(-hX)dX and +2δh exp(-hX)dX, respectively. This is stronger than the total no-force zero since the channel sign is observable before the NS/R sum.

Choose a traceless diagonal metric polarisation in the six DD directions (trace also zero separately in ND), with ε·r·r/r²=1, α′=1. Under the physical closed NSNS normalization of D404 §2 and Barman et al., δG=4πg_cε, δh=4πg_c h. The raised vertex's classical contribution in the stretched direction is −2h. The oscillator trace cannot contribute to this polarisation, since it is proportional to the identity within the DD and ND blocks. The bare graded bc zero-mode bracket is −4πi in the orientation dt du, as in D404. The mixed R spin factor before projection tends to 4 instead of 16: the two complex ND fermions see the exchanged characteristic, and there are only four chiral Ramond ground states per orientation (SWY 2.14). Reflection and spin projection give 1/4 per same-brane annulus and 1/2 for the two mixed Chan–Paton orientations. The raw R mark per dt du is therefore

    (4/2)(−4πi)(−2h) exp(−hX)=16πi h exp(−hX).

Multiply by the real metric coupling conversion γη_c=−i g_c and integrate u over (0,π): 16π² g_c h exp(−hX) dt = +2δh exp(−hX)dX, precisely the independent Gaussian derivative. Reversing the converted mixed R sign or counting both orientations a second time would fail this test. At nonzero oscillator level the metric test is the same with the exact trace replacing its ground value: the stretched classical action shifts every level by h. With DD traceless ε the metric mark introduces no oscillator twist deformation. This comparison does not require assuming the NS/R cancellation to fix the sign.

The D404 normalisation is for a particular physical disk/annulus convention; absolute real closed-source normalization here is calibrated to that convention and the SWY h-response. It does not separately derive the overall closed string LSZ convention from SWY.

For a general dilaton polarisation write T_D,T_N for the traces over DD,ND. In the graded bracket the R oscillator term at long strip is

    F_R(raw) = −2πi [T_D+T_N cos(u)]/sin²(u) per dt du.

The factors follow from the free DD and ND twisted Green functions 1/(4sin²u) and cos u/(4sin²u), the above bc and projected weight 2. This reproduces D404 when replacing mixed weight 2 with pure weight 4 and choosing T_D=2i,T_N=0 in the complex one-insertion notation. In this latter notation set T_D=2i t_D,T_N=2i t_N, t_D+t_N=1; after converting raw to the real S ledger (S=−raw), the R oscillator term is −4πK, with K=(t_D+t_N cosu)/sin²u. The Ramond jump primitive in S units is therefore G=4π(t_D cotu+t_N cscu), since ∂_uG=−4πK. The additive constant is fixed by the separate DD/ND local correlators below, not by a desired integrated answer. Its true physical dilaton-phase counterpart is obtained by setting the unnormalised physical trace to eight times these fractions, δG=−ωε with ω=½δln y at fixed Einstein scale, and using the above metric normalization (4πg_c=−ω). Then G_phys=−(ω/π) G. This reconciles the ledger sign with BLIND-MU's W when using its gauge fractions. It is a real NS mark sign, not a derivation of a complex axiodilaton source map.

On the symmetric leading plumbing curve X(u)=2 log(α L sin u), u₀=2 arctan(1/(2L)), the S seam is

    4t_D ∫cot²u du =4t_D J =t_D(8L−4π+O(1/L)),
    J=2cot u₀−π+2u₀.

The ND part proportional to cscu cotu cancels by reflection on the symmetric section. D390 had this magnitude; the metric test fixes its absolute conversion and relative sign without fitting. In the actual physical convention the sign of the soft NSNS mark additionally follows the chosen real metric δG; one must not identify a raw S coefficient with an exponent variation without the phase conversion.

## 2. First mixed excited level is more dangerous than in the pure case

Take q=exp(−X/2), standard theta functions with half-angle argument, E(w)=2ϑ₁(w/2)/ϑ₁′(0) normalized to E′(0)=1. Use the central half-period sewing circle p+iX/2, averaged over p and p+π as in the D390 fixed strip-angle test. Relative to the ground DD wall primitive, the actual free mixed even-R oscillator factor is

    Z_R(q)/4 = ϑ₂(0)² ϑ₃(0)² /(4 η⁶ ϑ₄(0)²)
             =1 + 8q + 40q² +O(q³).
    D(q,u,p) = (Z_R/4) [ϑ₂(u)/(ϑ₂(0) cosu)]
                [2sin u/E(2u)] (R+R⁻¹)/2,
    R= ϑ₃((p−u)/2)ϑ₄((p+u)/2)/
       [ϑ₃((p+u)/2)ϑ₄((p−u)/2)].

The last factor derives by shifting the Ramond characteristic and prime form by a half imaginary period. The π-translated circle exchanges ϑ₃ and ϑ₄, hence the average. The theta product expansion gives exactly

    D(q,u,p)=1 +8q +[40+(32sin²p−8)sin²u]q²+O(q³).

The extra term in the q² coefficient comes from the two ϑ₂/E(2u) expansions (−8 sin²u) and the half-period ratio (32 sin²p). The coefficient 8 is independent of the angular PCO location. In contrast, the pure even-R trace starts with q². The NS trace is the same product with the exchanged characteristic. D390 anticipated a 1/α correction at fixed L by extrapolation; this computes its coefficient and how nonuniform it becomes when L also grows.

For the leading symmetric geometry q=(α L sin u)⁻¹, at h=0 the actual first and second level parts of the S seam, **subtracting the ground trace on the same geometry**, are

    W1 = 32 t_D/(α L) [L²−1/(16L²)−log(2L)],
    W2 = 4t_D/(α L)² [(80/3) cot³u₀
                         +(32sin²p−8) J].

Here ∫ cot²u cscu du = csc u₀ cot u₀ + log tan(u₀/2), and ∫ cot²u csc²u du = (2/3)cot³u₀ over the full symmetric interval. In particular

    W1 ~ 32t_D L/α,   W2 ~ (320/3)t_D L/α².

The D404 physical local-coordinate scale is L=αλ. The formal L/α² → 0 hierarchy used to suppress pure second-level finite errors does **not** suppress the mixed first level: W1 ~32t_D λ. On the deliberately simultaneous L=α² path the first-level increment grows linearly in α; after subtracting it, the q² increment alone tends to (320/3)t_D. Neither is a regulator-independent result. For positive fixed h, the same oscillator terms carry the displaced Boltzmann factor exp(−hX); asymptotically W1~32t_D (L/α)α^(-2h)/(1+h). This follows by boundary scaling u=ζ/L at each edge; the integrable large-ζ tail has exponent 3+2h. Thus having any positive h is not uniform protection as h approaches zero with the cutoff.

The numerical tests in [check_mixed.py](check_mixed.py) compare exact independent theta sums at large α and L=α² against both closed expressions using log-angular quadrature and the fixed-h asymptotic. For t_D=1, the reproduced values are:

| α | W1/α | W2 | Exact oscillator increment minus W1 |
|---:|---:|---:|---:|
| 20 | 31.99866308 | 106.666493 | 125.199506 |
| 60 | 31.99997807 | 106.666665 | 112.256349 |
| 180 | 31.99999966 | 106.666667 | 108.472101 |

At h=0.15, the first-level ratio to its endpoint asymptotic is 0.999996391 at α=30 and 0.999999985 at α=120. The leading plumbing geometry is used consistently on both sides; **this does not calculate the separate finite-geometry correction of D404**. In particular its +272/3 pure-wall shift must not be transplanted as a mixed finite constant. Nor has the exact moving contact germ been proved uniform over the actual mixed collar. The result is the level-by-level obstacle which any full matching must remove. It arises from the actual mixed trace and cannot be made absent by taking a finite h regulator without specifying joint limits.

## 3. Calculate the first-level companion rather than discard it

The relative placement identity has F_closed−F_PCO-at-p = ∂_u G at fixed X; D390 tested this per spin using the actual two correlators. Here use the DD first-level part G1=32π t_D cot u exp[−(h+1/2)X], so its horizontal derivative is −32π t_D csc²u exp[−(h+1/2)X]. The two are determined from the q coefficient and the strip correlator (equivalently the derivative of the cotangent), not from 1/8. In the region between a horizontal reference cut B and the curved cut W(u), the missing horizontal integral is exactly

    H1 = −16t_D ∫ csc²u [exp(−kB)−exp(−kW(u))]/k du,   k=h+1/2.
    V1 = +16t_D ∫ cotu exp(−kW) W'(u) du.

The sign and both normalisations are fixed independently by §1. For the DD trace, d(cotu)/du=−csc²u. Their sum is the explicit endpoint evaluation

    H1+V1 =16t_D [cot u (exp(−kB)−exp(−kW(u)))/k]_{u0}^{u2}.

Thus if the same W(u0)=W(u2)=B is used on both sections the companion is −W1 (including all h-dependence), and removes the large λ term rather than letting it corrupt a finite result. A nonzero endpoint contribution must be retained and matched to adjoining edge cells if the two endpoints have unequal W. Computing the q² companion works in the same way with its actual angular coefficient, so the large second-level finite piece is not separately invariant. This is a precise calculation on the no-extra-open-leg collar, not an appeal to zero of the entire annulus.

For completeness the ND first-level primitive, before reflection, is 4π t_N cscu(6+2cos2u) exp(−kX). Differentiate that factor with respect to u; the same endpoint formula applies. The script separately quadratures both horizontal and vertical DD/ND contributions, and deliberately changes one endpoint to demonstrate a nonzero boundary residual. A finite-cut match cannot just assert cancellation when that residual is left unaccounted for. For example with α=20, L=400, h=0 and t_D=1, the DD vertical first-level correction is +639.973262, its horizontal companion −639.973262, and deliberately changing only the upper endpoint by +0.7 in X leaves a residual −188.999623. This tests a failure mode not diagnosed by comparing equal endpoints only.

The classical DD stretch term of the transverse metric mark is unchanged by moving its matter PCO: at zero transferred momentum its free bosonic one-point derivative is constant, and in the DD matter/ghost fermionic pair the ϑν factor cancels with the superghost placement ratio. The R zero-mode numerator at finite separation should not be put to zero just because the oscillator piece vanishes on a long strip at h=0. Classical metric terms cancel between the equal NS/R no-force traces at coincident cuts, not because each placement rate is zero. For finite nonzero momentum, or if a D3 scalar pole is left in the external metric source, that argument needs extension.

## Physical decision and limits

- **Established given the source convention:** relative mixed sign and absolute weight from a separate SWY Gaussian derivative at positive separation; independently verified free oscillator coefficients and collar compensation including the nonuniform first massive level.
- **Not a completed matching:** the endpoint edge cells in the complete mixed string field theory chart, exact finite plumbing and arbitrary moving local PCO coordinate, all higher lifted zero-mode insertions and possible physical source counterterms. The formulae above do not allow the marked vertex and its companion to use different cutoffs or w normalisations.
- **No physical half-order decision:** the unmarked leading annulus and its one NS mark do not determine the coefficient with four photons and eight λ nor the residual marked w̄w tadpole. The actual source-dependent field rescaling of w, quartic/Yukawa/photons and measure must be transported together; an isolated wall cannot settle c_half.
- **Falsifiable next check:** when comparing actual mixed curved and flat sections numerically, extract the 32t_D L/α first-level remainder on matched retained and heavy complements before taking the finite limit. A projected calculation that drops the first massive term while L=αλ and λ→∞ has an uncontrolled error. If a full matched section transports it without residual, the next physical target is the actual w̄w-marked corner; if the sections have unequal endpoint lengths, compute the explicit edge residual above in the same map.

No direct observation is implied. The main transferable contribution is a concrete diagnostic for ultraviolet string-field matching with a mixed open-string sector, which researchers could use to distinguish a first-excited overlap artefact from a genuine local term.
