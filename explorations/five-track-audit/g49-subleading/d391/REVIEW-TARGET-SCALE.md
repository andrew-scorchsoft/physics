# D391 · Fresh hostile audit of constant target-scale transport and the projected source algebra

1 January 2027. Independent OpenAI Dot audit of TARGET-SCALE, not a physical dilaton calculation or specialist review. **Pass, as a static coordinate identity and explicitly conditional projection.** No physical E value follows. Two wording qualifications and an explicit mixed-source countermodel are important.

## Independent normalization and state-space readback

Opened [SWY 2602.21281v1](https://arxiv.org/html/2602.21281v1) (A.22),(A.25–35),(A.36–39),(2.11–18),(2.25–26). In an orthonormal Euclidean target frame, set X=√a Y. The matter OPE ∂X∂X∼−a/(2z²) becomes standard, ψ is already canonical, and the supercurrent (A.26) becomes i√2 ψ∂Y. Since the ghost system is unchanged, the BRST and PCO expressions (A.25–29) follow without further scale factors. The excited twist OPE (A.38–39) then implies τ∝√a and τ^(μν)∝a in the corresponding transported frame. This works with a common transported decoration, whether a PCO is attached, free, or vertical. For Lorentzian or complex external kinematics use a metric vielbein and the established common analytic continuation; the positive G^(1/2) notation in TARGET-SCALE literally applies to a Euclidean positive block. The transport does not prove equality of the actual physical marked and unmarked chains.

There is a possible ambiguity in the sentence “a change a→s²a ... compares it to d→s*d, k→k/s.” The invariant simultaneous transformation is precisely

    (a,d,k) → (s²a, s d, k/s).

If a changes while physical d,k are held fixed, its equivalent correlator at the old a has d/s, s k, not sd, k/s. The later derivative in TARGET-SCALE uses the correct fixed-physical-label convention. Keep these two operations distinct in the first paragraph.

The source normalization checks pass directly. From (A.35) g_s=16π^(5/2)a²g_B; from (A.30) C_sphere∝a^-1 g_s^-2∝a^-5 g_B^-2; from (A.32) C_Dp∝g_s^-1 a^((3−p)/2)∝a^(-(p+1)/2)g_B^-1; from (A.33) g_o²∝g_s a^((p−5)/2)∝g_B a^((p−1)/2). Delta factors have the compensating a^(d/2) in k_hat. D3 g_o² thus has a*g_B dependence, whereas g_YM²∝g_B; D(-1) C_D=π³y. In [Agmon et al. 2205.00609v1](https://arxiv.org/html/2205.00609v1), (2.43–46), g_c∝a²/y and κ²∝a⁴/y²; both fixed under the fixed-Einstein direction D=y∂y, so the dimensionless scalar-wave calibration must strip the closed coupling consistently before comparing matter slope alone. This does not prove that the actual mixed normalisation agrees with the pure Agmon disk.

SWY (2.13) leading a^-5 y^-7/2 d^10x indeed converts to a-independent dimensionless position measure at fixed y; (2.26) has a^-2 with four remaining dimensionful positions. The mixed separated Gaussian (2.16–18) has bosons factor (2π)² h^-2, fermions 16h² in the SWY prescribed sign, product 64π²; their N_str=(64π²)^-1 cancels exactly. This is not a claim that every correction to the all-order measure equals the leading measure. SWY's own note at (2.11) limits the physical collective-coordinate map to leading order, and (2.12) distinguishes offshell states from a genuine fermion-deformed BCFT. TARGET-SCALE correctly leaves the higher-order collective/exceptional/source transport open. Constant-frame covariance can carry any actual corrected static map if known; it does not determine that map, nor add a physical source puncture to it.

An explicit finite real Gaussian with target metric G and mode quadratic matrix J has exponent −X^T(J⊗G)X/(2a). Transforming coordinate by coordinate with X=√a G^(-1/2)Y and using the measure density sqrt(det G/a^d) per mode gives the dimensionless Gaussian identity independently. This confirms the normalization convention, not an independently regulated infinite determinant. A finite odd-symplectic field/antifield scaling indeed has full Berezinian (Ber A)^2, semidensity multiplier Ber A in the pullback convention. It is not legitimate to replace this by one unless the bases/measure provide that normalization. Target-scale argument keeps the correct caveat. Fixed a,g_B coordinate transport and variation of the actual physical vacuum are different because the latter also changes topology/coupling weight, physical metric wave and endpoint data.

## Exact fixed-label derivatives and the boundary caveat

At fixed physical d, h=|d|²/(4π²a), so ∂_log(a) h=−h. The two scalar strip pieces f=(1−e^(−Lh))/h and g=e^(−Lh)/h have derivatives f−L e^(−Lh) and g+L e^(−Lh), respectively. Their sum derivative is 1/h, not zero. The matrix numerator g_AB scales as a^-1/2 on this same physical-label slice, hence its full inverse proportional to g_AB/h has scale derivative +1/2 times itself. Both scale derivatives vanish on the simultaneously transported-label path instead. No issue in the report's algebra; the difference is exactly why static transport cannot be used to drop fixed-label source terms at offshell collars.

For rho(a,x)=a^-3 f(x/√a) the six-dimensional identity ∂_log(a) rho=−(1/2) div(x rho) is exact. D389 TAILS explicitly establishes the pointwise power law for regular radial weights, giving sharp-sphere flux O(R^(-14+2(s−t)+m)); adverse κ=2 example after two moments gives R^-2. Use that pointwise radial bound rather than saying finite moments alone imply sharp-sphere boundary vanishing. Indeed a smooth radial density with thin disjoint bumps at r_n=2^n, height r_n^-6 and width exp(-r_n²) is integrable with every finite Cartesian moment, but r_n^6 rho(r_n)=1, so its sharp sphere scale flux does not tend to zero along that sequence. This is not the actual regular D389 density. For matched smooth cutoff χ(r/R), the integrated flux instead vanishes from L¹ alone because |x·∂χ| is uniformly bounded on the shell; no such spike defeats that averaged estimate. The distinction matters if one attempts to extrapolate D389's regular pointwise bound to arbitrary resummed sources.

## Source algebra and an explicit mixed mark obstruction

At fixed M²=√y/a, d log a/d log y=1/2. Write the stripped dimensionful four-photon coefficient A=a⁴ B(y,x)=M^-8 F, so F=y² B. The static half-slope S=(1/2)∂_log(a)|g_B multiplies A by 2, while the coupling variation on the F chart is G=D−2. Thus

    G²+3G+2=D²−D=y²∂_y²,
    (D²−D)(Q y^-s)=(t²−2s t+s(s+1)) Q y^-s,
    Q=e^(2πiτ), t=−2πy.

All signs and the pure half row t²−t+3/4 pass independent checks. This requires source-normalisation stripping for all external wave legs as in TARGET-SCALE, the common analytic hard subtraction with no charged logarithmic scaling anomaly, and the usual fixed-Einstein relation. A scale-dependent physical subtraction or a source with a different mass dimension is outside (3).

For a general decomposition of the actual one- and two-wave marks, let

    A_d = G_1 + 2F + m_1,
    A_dd = G_2 + 4G_1 + 4F + m_2 + η,

where m_1 is mismatch in the once-marked static-scale identification, m_2 in the pure double metric mark, and η is the sum of mismatches of joined mixed metric/coupling contacts (including any unmatched seagull). These may all depend on y and hard labels. Writing δ_1=G_1−GF and δ_2=G_2−G²F gives exactly

    A_dd−A_d−y²F_yy = δ_2+3δ_1 + m_2−m_1+η.

Equation (4) in TARGET-SCALE is the restricted m_1=m_2=η=0 case. In particular, matching **each** pure metric and pure coupling direction individually is insufficient to infer this. For example define a two-parameter mathematical source family (σ coupling direction, ϑ metric/scale direction)

    B(σ,ϑ)=exp[2(ϑ−σ)] F(x,y e^σ) + μ σϑ Q√y.

Along both axes the entire exact static/pure source families agree with the expected derivatives; along the diagonal the first derivative at zero is exactly DF and all pure quadratic derivatives are also correct. But the diagonal second derivative picks up 2μ Q√y. Thus A_dd−A_d differs from y²F_yy by 2μ Q√y even with δ_1=δ_2=m_1=m_2=0. This is an illustrative source-family countermodel, not an actual physical string interaction. It is precisely the uncomputed mixed mark that TARGET-SCALE already warns about; it must remain explicit when transferring the constant-scale result to D390. The real-axion Ward and chiral averaging also remain necessary before identifying this expression with E_avg.

**Conclusion:** No algebraic error in the conditional equation and normalisations. Static matter/source coordinates and the finite regular flux can be transported and checked without calculating the marked PCO chain; that is a useful simplification. It still does not establish physical finite-wave metric matching, mixed source contact, exceptional auxiliary and retained-state transport, absolute quantum measure, or fixed-charge contour/background equivalence. No physical coefficient decision.
