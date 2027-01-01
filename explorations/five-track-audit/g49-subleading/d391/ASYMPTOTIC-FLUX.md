# D391 — actual asymptotic Page-current channels and a no-neutral-flux bound

1 January 2027 · Third-wave OpenAI Dot follow-up. The normal-infinity diagnostic of PAGE-WARD is tested on the ordinary leading supergravity fields and the known separated long-cylinder hard four-photon response. **No additional neutral derivative flux in the bounded regular multi-tube class below. This is not a proof for the complete marked string cycle or an evaluation of c_half.** No specialist review.

Related in-repo results: D389 TAILS, AXION-POLES and RR-DUALIZATION (regular marked moments, ordinary moving cut census and external scalar amputation); D351 HARD (actual separated massless cylinder residues); D381 CHANNEL (physical absolute quadratic flux source and its long heat complement); D379 BOUNDARY (homogeneous fixed-background continuum exclusion); PAGE-WARD (Page variables and direct-source tightness). The aim is to decide whether a known ordinary long-range mode can furnish the escaped compensated polarization current, rather than infer its absence from the factor of soft momentum.

## 1. Pure backgrounds: exact linear charge and faster nonlinear current

Read Ooguri–Skenderis [hep-th/9810128](https://arxiv.org/pdf/hep-th/9810128) §3, (3.1–7) and Figueroa-O'Farrill [hep-th/9910086v2](https://arxiv.org/pdf/hep-th/9910086v2), §2, printed p.7. In the isolated charge-one classical Euclidean D(−1) solution, Einstein metric is flat, U=e^φ=g_s+A/s^8 for ten-dimensional distance s, and the analytically continued real instanton axion α=−1/U+const (reverse orientation reverses the sign). Therefore

    e^(2φ)dα=dU,
    J_res=(e^(2φ)−g_s²)dα=(1−g_s²/U²)dU.

The full charge flux is constant and comes from the ordinary massless pole with the bare calibrated source. The residual *after separating the linear kinetic current* is O(s^−17). At six-normal radius R with four tangent coordinates ρ integrated, its radial component is bounded by const⋅R(ρ²+R²)^−9. The exact integral

    ∫_(ℝ⁴) d⁴ρ (ρ²+R²)^−9 = π² Γ(7)/Γ(9) R^−14 = π² R^−14/56

gives J_res,normal=O(R^−13) and sphere flux O(R^−8). For comparison the linear field has radial component proportional to R(ρ²+R²)^−5; its tangent integral is π² R^−6/12 before the R factor, yielding R^−5 and a nonzero flux. The linear part is the bare charge, not a new neutral response.

For the classical flat D3 metric in asymptotic Einstein units,

    ds² = H^−1/2 dx_parallel² + H^1/2 dx_normal², H=1+L⁴/R⁴,

the dilaton is constant, B₂=C₂=0, and G₅ has norm O(R^−5). Most importantly,

    √g g^(IJ) = H^(1/2) H^(−1/2) δ^(IJ) = δ^(IJ),

for normal I,J. There is **no normal scalar-kinetic polarization from the D3 warp factor at any radius** in this unfluxed background. The tangent density is H δ^(μν), not flat. A constant shift of x therefore cannot create a new normal classical neutral flux in this geometry. The conclusion applies to the unfluxed pure brane background, not the excited four-photon field. The classical smeared D3/D(−1) solution of Liu–Tseytlin [hep-th/9903091](https://arxiv.org/pdf/hep-th/9903091) §2 has the same Einstein metric with canceling scalar stress and U∼g_s+A/R⁴; its residual nonlinear normal current is O(R^−9), flux O(R^−4). This is a cross-check on six-normal asymptotics, not the localized instanton measure.

## 2. Local ordinary current and external-wave qualification

Use Sato–Tsuchiya [hep-th/0211074](https://arxiv.org/pdf/hep-th/0211074), (2.1–3), transformed to Einstein frame and the consistent Page variables of PAGE-WARD. Variation by a local Page axion shift, holding P₂,P₄ fixed, produces the kinetic source density √g e^(2φ) g^(MN) ∂_N x, field-strength variations δG₃=−B dλ, δG₅=B² dλ/2, and the CS primitive checked in that report. After subtracting the linear kinetic/free LSZ term, this ordinary two-derivative bosonic current has the schematic terms

    (δg or δφ) ∂x,
    B⨼G₃,
    B²⨼G₅,
    (P₄−BP₂) H B−B³ dP₂/6.

The omitted background coefficients, Hodge stars and phase do not alter the large-R powers. The unfluxed vacuum has none of the required B,H,RR three-form or axion derivatives; in a common vacuum-subtracted source every nontrivial **internal** current thus has at least two decaying fields (three in the B²G₅ term). D3 WZ F∧F and the curvature characteristic descendants live at the brane; their field-theoretic external response is part of the known source/pole ledger, not an independently propagating normal polarization density. Fermion bilinears in the ordinary scalar/composite connection also require at least two decaying internal fermion fields; the same conservative propagator bound suffices if their hard polynomial numerators are controlled. No claim about a string anomalous measure is inferred here.

For fixed common lower proper-time stub T>0, and real Euclidean normal R,

    G_T(R;m²) = ∫_T^∞ ds (4πs)^−3 exp[−R²/(4s)−m²s],  Re m²≥0.

Its absolute value is ≤C_T(1+R)^−4 and normal derivatives ≤C_T(1+R)^−5 (different constants with fixed T). Proof: drop exp(−Re m² s), use the complete massless integral for R>0 and the positive T integral for small R, and differentiate the Gaussian. For real Euclidean tangent momentum, |m| exp(−m²s)≤C/√s also bounds its tangent derivative by R^−5; **do not use this latter improvement for complex null tangent vectors of finite components**. Such a bounded tangent derivative of a field can retain R^−4, rather than R^−5. Thus even with zero extra momentum powers two internal fields give R^−8, flux O(R^−3), and if one normal gradient or the real Euclidean tangent estimate is available they give R^−9, flux O(R^−4). Positive Re m² bounded away from zero supplies exponential suppression by splitting the heat exponent and applying the arithmetic-geometric mean inequality. These estimates are for the damped common chart, not arbitrary physical Lorentzian pinch directions.

A product involving an *external* plane wave is not a product of two decaying fields. Its potentially enhanced first-soft terms are the scalar connection, external photon/gravity emissions and singleton conversions already isolated by D389 AXION-POLES. The external free kinetic term must be amputated, and finite canceled-propagator quotients and known external-state transport must then be kept, including the soft scalar leg in the second-source experiment. At generic fixed remaining mixed scalar momentum the corresponding ordinary closed tube may be gapped in the damped normal chart, but that is not an independent proof of its whole finite matched response. Nothing here assumes that the actual D390 marked source has already satisfied these requirements.

## 3. Uniform relative-centre integration for regular multi-tube channels

A fixed-centre product bound is not enough: the D(−1) centre X is integrated over ℝ⁶ normal to the brane. Use D351 HARD's actual ordinary separated maximal massless cut census. For hard four photons with the degree-eight saturation in that report, the cylinder partitions are (0,0,4), (0,0,2,2), (0,1,1,2), (1,1,1,1). Thus at least m=3 transverse tubes join the common centre to D3 (the exceptional three-cylinder residue with all four photons vanishes in the specified generic continuation). This census includes the particular bottom-spectator comparisons of D351; it must **not** automatically be applied to every opposite-chiral mixed two-wave marking, whose Grassmann saturation may differ.

Consider one ordinary internal local derivative current inserted on one such tube. Its two parts run between a point z (the soft current insertion), the D3 plane at normal 0, and the common centre X. The remaining m−1 bounded regular tubes supply a factor D(X) bounded by C_T(1+|X|)^−s, s=4(m−1). Suppressing bounded tensor contractions and polynomial numerator derivatives, the normal current is bounded by

    |J(z)| ≤ C_T f_d(z) ∫ d⁶X f_s(X) f_e(z−X),
    f_a(X)=(1+|X|)^−a, d,e≥4.

This covers the regular bilinear bulk-current insertion on one tube wherever the phase has modulus at most one, both tube factors are present, and the centre measure has the stated bound after hard saturation. It does not cover two independent additional infrared convolutions, an omitted propagation denominator or singular off-shell centres. If a current instead attaches at the D(−1) centre, the same regular powers are multiplied at X with no extra convolution, so there is no worsening. A brane-local insertion on the D3 has no support at normal infinity.

Elementary uniform convolution estimate: with r=|z| large, split into |X|≤r/2, |z−X|≤r/2, the complementary region with r/2≤|X|≤2r, and |X|>2r. For s>6 and 0<e<6, these contribute respectively O(r^−e), O(r^(6−s−e)), O(r^(6−s−e)), and O(r^(6−s−e)); the final radial tail uses s+e>6. Hence (f_s*f_e)(z)=O(r^−e). For s=4,e=4 or 5, the first region integral grows r^(6−s), and every region is O(r^(6−s−e)). These bounds are enough:

| Remaining sector | Internal current bound, d=e=4 | At least one extra radial derivative | Flux even with no extra radial derivative |
|---|---|---|---|
| m≥3, s≥8 | r^−8 | r^−9 | O(r^−3) |
| m=2, s=4 | r^−6 | r^−7 | O(r^−1) |

This excludes the escaped constant normal flux for the regular m≥3 separated four-photon maximal-cut sector, and even for a regular two-tube sector of precisely the same type. The proof uses no positivity or charge quantization of the marked hard amplitude, only absolute regular Euclidean propagator and centre bounds. The constants are not controlled as T→0 or under arbitrary changes of the matching cut. D389's near-core regular marked moment estimates handle a different part, and the common finite matching is still needed to identify the exact full physical J.

For a current with one hard external factor and a single decaying internal segment, the bilinear bound is lost; at generic fixed hard mixed momentum an independently verified massive connector with m≥3 regular remaining centre factors yields a faster O(r^−8) convolution (use an integrable exponentially decaying kernel and the same regions). Do not apply this estimate unless both the internal connector and the remaining centre factors have been identified in the actual external/source transport. At m=2 its remaining s=4 alone is insufficient for this argument. Such configurations are excluded/subtracted only where the ordinary external/pole analysis explicitly applies. An unmatched collapse to one tube is precisely a place where a real residual could hide.

## 4. A genuine calibrated single-tube flux and its compensation

D381 CHANNEL (2–4) calculated the *actual* large-separation cylinder interaction with two same-active-helicity photons at fixed centre,

    [log Z_cyl]_(F²) = C/R⁴, C=32π⁵ k g_B α′⁴ (F^−)².

Its normalized six-normal scalar Green function is G=1/(4π³R⁴), so the known source pole coefficient before photon polarisation is 4π³ C. The gradient carries exactly the flux Ω₅R⁵∂_R G = −1, Ω₅=π³. This is the ordinary massless pole, not an extra marked neutral Page current. Polarising (F^−)² to 2 F^-_1·F^-_2 gives precisely D381's independent calibrated residue 256π⁸ k g_B α′⁴. Omitting this real pole can therefore produce exactly the type of apparent constant surface term the derivative-current test is designed to catch.

A sharper check follows from their actual common shortened heat kernel: G_short=G(1+z)e^(−z), z=2πδ h proportional to R², and G_long=G−G_short. Differentiating the cutoff profile as well as G gives the **exact** split normal flux

    Ω₅ R⁵ ∂_R G_short = −(1+z+z²/2)e^(−z),
    Ω₅ R⁵ ∂_R G_long  = −1 + (1+z+z²/2)e^(−z).

At a fixed positive δ and R→∞ the short flux vanishes; the complement carries −1. If δ→0 at fixed R the result reverses. The sum is −1 independent of either limit. This is an actual calibrated pole example of an escaped compensator if a long component is omitted. It is not an extra residual Page defect, and does not establish that every microscopic PCO, auxiliary, contact or marked cut carries the corresponding complement.

## Decision

Within ordinary local two-derivative supergravity plus the bounded, separated, complete multi-tube maximal-cut class above, the internal neutral derivative current falls too fast to create 1/R⁵ flux. The isolated BPS charge and the single physical separated-cylinder pole give explicit linear sources, with nonlinear BPS residue decaying faster and known finite cut complements restoring the pole. At degree eight under D379 BOUNDARY's fixed-background local homogeneous assumptions, genuine charged continuum graphs at this degree are independently excluded by its excess counting; that does not by itself prove microscopic matching.

Remaining: prove that the fully transported physical mixed source really belongs to these regular classes after subtracting calibrated external/charge terms, including the off-shell EOM contacts causing collapsed lines, zero-mode projector transport, possible exceptional sources, tangential recoil, and nonuniform integrated cut limits. In particular the degree-eight cylinder census is not a proof for the different total Grassmann degree of all opposite-chiral external two-wave marks. No genuine physical nonzero E obtained, no full physical zero proved. No priority or direct observable claim.

Reproduction: `check_flux.py` checks Einstein warp, exact tangent radial integrals, Page kinetic BPS relation, normalized physical cylinder split, and the convolution exponent estimates (analytic bounds in the text).
