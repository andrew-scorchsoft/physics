# A moving continuum can hide the half-order from all fixed-energy tests

**Proved at the level of the forward signed-measure problem, not a string correction.**
This is an independent negative test of a direct route. The nonuniform region is at decreasing string energy, not the ultraviolet tower or D4 displacement trace. It is complementary to [D363 ESCAPE](../d363/ESCAPE.md) and its two-atom infrared example in [AUDIT-ESCAPE](../d363/AUDIT-ESCAPE.md). The construction replaces a fictitious extra atom/threshold with an analytic signed continuum density, controls arbitrarily many low-energy *discontinuity* coefficients, and gives a uniform sufficient test. No cross-channel string amplitudes or genuine new physical threshold are claimed.

## Physical normalisation and what is being tested

Let y=1/g_B, let v be physical energy squared, z=α′v, and q=z². Let τ_y denote the pushforward to q of the exponentially rescaled first axion harmonic of the forward probability μ_y in [FORWARD](../d363/FORWARD.md). In particular

    dτ_y = (2y/π) exp(2πy) ∫₀¹ exp(−2πix) dμ_y(x,q),
    ∫ dτ_y = 0,
    S_y(a) = ∫ dτ_y(q)/(q+a),    a>0,
    R(y) = S_y(0),              by the common infrared prescription.

These are just a change of coordinate in [ESCAPE](../d363/ESCAPE.md). The normalisation of the local coefficient follows from [SWY v1 (3.15)–(3.16)](https://arxiv.org/html/2602.21281v1), with α′²=y/M_pl⁴. One expects R(y)→1, and asks whether lim √y(R−1)=0 or nonzero. SWY's leading polynomial motivates a fixed imaginary-string-energy asymptotic, stronger than just the local result. [Lin–Shao–Wang–Yin v3 (2.48)–(2.49), (3.4), §3.1](https://arxiv.org/html/1503.02077v3) gives the protected canonical leading brane and two-open/one-bulk sources used in the infrared count of [D363 PHYSICAL](../d363/PHYSICAL.md). The massless leading degree-eight cut is neutral. The actual charge-one four-open local coefficient and the complete weak-coupling absorption are not supplied by those sources.

Related internal searches on 'threshold', 'nonuniform', 'spectral' and 'first harmonic' found D363's high-energy escape and earlier atom example; D364's fixed-gap Ward theorem does not apply to ordinary inclusive probabilities or a closing gap. D315's regular local class and D356's integrated matching leave moving thresholds precisely outside their hypotheses. No new-priority claim is made (Laguerre orthogonality and elementary Stieltjes estimates are standard).

## Exact moving-continuum counterfamily

Take any integers N,M≥1, any real c, A_y=c/√y and s_y=y^(−p), p>0. Define

    f(u) = u^N exp(−u) L_M^(N)(u) / Γ(N),
    dΔτ_y(q) = A_y f(q/s_y) dq.

Here L_M^(N) is the associated Laguerre polynomial with conventional leading coefficient (−1)^M/M!. This is a signed density, real analytic for q>0 and extending analytically at q=0. It changes no support threshold of an already present positive-energy continuum. It has no singular atom.

Rodrigues' identity writes u^N exp(−u)L_M^(N)= (1/M!) (d/du)^M [u^(M+N) exp(−u)]. Integrating by parts M times, the boundary terms vanish for powers k≥−1 (N≥1), and

    ∫₀∞ u^k f(u) du = 0         (k=0,...,M−1),
    ∫₀∞ f(u)/u du = 1.

The last identity follows because the Mth derivative of 1/u is (−1)^M M! /u^(M+1). Consequently the protected zero is unchanged **exactly**, and

    ΔR = ∫ dΔτ_y(q)/q = A_y.

At every fixed a>0 expand the finite geometric identity for 1/(a+s_y u) through degree M−1. The cancelled moments leave

    |ΔS_y(a)| ≤ |A_y| (s_y/a)^(M+1) ∫₀∞ u^M |f(u)| du.

This is uniform for a in any compact positive interval. Thus for any prescribed finite inverse-power precision at all fixed positive imaginary energies, choose M or p sufficiently large. Even if the fixed-energy half-order vanishes identically, this perturbation changes the local half-order by c. Replace c by c log y for an equally invisible local half-order logarithm, with the corresponding logarithmic factor in the error. Taking s_y to zero faster than every power hides the perturbation at all fixed-a algebraic orders, but could violate polynomial-in-y expectations for higher derivative coefficients, so the finite-power choice is the more conservative control.

At fixed y near the infrared endpoint the charged density is O_y(q^N). In physical units, dμ/dq is proportional to ρ(v)/v⁴; hence the extra cut behaves as O_y(v^(4+2N)), i.e. O_y(p_ext^(8+4N)) with external momenta p_ext. In particular there is no new degree-eight charged cut or charged log. By increasing N one may leave any prescribed finite set of threshold-discontinuity coefficients unchanged. This statement is about the cuts only: the local analytic coefficients beyond the protected second moment and leading benchmark need not remain fixed. Nor are the implied higher derivative coefficients uniform in y: the charged Taylor coefficient at q^N scales like A_y s_y^(−N). That growth is exactly the potential obstruction. It is not a computation of the physical finite hard term.

For reference the large fixed-a bound uses the moment cancellation, not the smallness of the total signed weight alone. The total variation of Δτ_y is |A_y| s_y ∫|f|, and the inverse-q weighted variation is |A_y|∫|f|/u. Thus even bounded weighted variation and apparently very small unweighted charge rearrangements give no local half-order conclusion.

## Positivity, unchanged neutral probability, and endpoint

Undo the physical rescaling. Let d b_y(q)=π exp(−2πy)/(2y) times dΔτ_y(q). For any neutral probability with a continuous part of density at least β_y exp(−q), where β_y>0 is polynomially small (e.g. B/y for large y), take the two competing full conditional distributions with perturbation

    dμ_y^(c)(x,q) = dx [dμ_y^(base)(q | x) + 2 cos(2πx) d b_y(q)].

Here the neutral component of the baseline has the stated lower bound; if it already includes another charged harmonic require the same bound on the *unused* neutral continuum (subtract that harmonic's maximum). The new first harmonic is precisely b_y. The neutral axion average remains exactly the same, and the integral over q at each x remains one since ∫b_y=0. For s_y≤1/2, writing q=s_y u gives

    sup_q |f(q/s_y)| exp(q) ≤ sup_u u^N |L_M^(N)(u)| exp(−u/2)/Γ(N) = K_NM < ∞.

Thus positivity holds whenever π exp(−2πy) |A_y| K_NM/y ≤ β_y, in particular for all sufficiently large y. One admissible neutral choice has β_y exp(−q)dq plus its remaining mass on positive odd disk levels. A leading charged family from ESCAPE can be included separately by reserving twice its unscaled absolute atom weights at its finitely many atoms before allocating the leftover neutral mass to the disk levels. Its atom budget is exponentially small for the interpolation family with m=O(log y). The neutral weak limit then agrees with the odd-level disk calibration; both comparing families can have the exact same neutral distribution including this reserve. This does not establish that the exact string probability has such a reserve, only that positivity and its stated neutral constraints cannot exclude the perturbation.

A neutral continuum with density β_y at q=0 gives a logarithmic inverse-q endpoint, with linear slope 2α′²β_y in the v-based log coordinate of FORWARD. Thus β_y proportional to 1/y is consistent with constant Einstein-frame massless-log slope; the perturbation leaves that neutral density and log unchanged. At fixed y its inverse-q variation is finite, so it satisfies the sharp-cutoff test with no extra charged log. The ambiguity concerns the subsequent large-y limit, not the fixed-y Tauberian argument.

**Caution about lower-cut feedback:** Exact unitarity of a full S matrix would feed a modified D⁴F⁴ local coupling back into higher-degree massless cuts. Merely preserving those cuts in this measure is not a physical unitarity test. For example the interference of a leading four-open amplitude (degree four) and a charged degree-eight local amplitude in a two-brane-particle cut has degree twelve. In the present q-coordinate its normalized discontinuity slope changes by a constant times c y^(−3/2) (dimensionally α′⁴=y²/M_pl⁸, one factor y in the charge rescaling). To illustrate that even enforcing a specified feedback slope of this size at the forward endpoint is insufficient, for N≥2 add

    dΔτ_feedback = d_y q exp(−q) (1−2q+q²/2) dq

where d_y is that stipulated slope increment, O(A_y/y). Both its ordinary mass and inverse-q moment vanish by gamma integration, its slope at q=0 is d_y, and its contribution at every positive a is O(d_y/a). Its absolute density is again bounded by a neutral reserve (one may use β_y exp(−q/2) instead). This permits a prescribed additional slope of sub-half-order size without determining ΔR, but not arbitrary physical channel identities; the actual coefficient, angular factors and other cut contributions must be matched separately. Neither conditional probability construction provides a unitary/crossing-symmetric interacting string S matrix, nonlinear brane supersymmetry, or modular completion.

## A uniform estimate that would kill this route

A direct, quantitative falsification test is stronger than a pointwise statement about the first few powers of external momentum. Suppose in the full signed charge-one observable in the same hard subtraction one can derive

    |dτ_y(q)| ≤ C_y q^N dq,       0<q<q_*,
    ∫_(q≥q_*) |dτ_y(q)|/(1+q) ≤ L_y,

with q_*>0 independent of y and known bounds C_y,L_y. These are sufficient, not necessary (actual signed cancellations can be better than absolute control). For N=1, the difference between the local and moving Euclidean tests obeys

    |R(y)−S_y(a)| ≤ C_y a log(1+q_*/a) + a L_y (1+q_*)/q_*².

For N>1 replace the first term by C_y a q_*^(N−1)/(N−1). Proof: use |1/q−1/(q+a)|=a/[q(q+a)], integrate on the low interval, and bound (1+q)/q² by its value at q_* on the complementary interval. These inequalities are entirely fixed-y statements. If C_y,L_y are polynomially bounded and the physical source calculation controls S_y(a(y)) at a sufficiently small power of y, the right side is o(y^(−1/2)); e.g. with bounded C_y,L_y take a=y^(−1/2−ε), ε>0. More sharply it suffices to bound the low weighted charge variation itself uniformly below a moving q_* and determine the rest of the signed integral by a matched physical source. An estimate of neutral variation alone with an exponentially amplified charge normalisation cannot supply this.

The counterfamily has C_y at least a constant times |A_y| s_y^(−N) on any fixed interval extending to q=0. Thus a regular expansion at fixed y never yields the needed uniform coefficient from power counting alone. This identifies an explicit quantitative condition for an actual calculation, complementary to D356's need for an integrated o(√g_B) remainder on the direct instanton moduli and D363's endpoint dispersion. It does not rule out that such a bound holds in the physical theory.

**No physical value found.** The countermodel disproves a shortcut from fixed-energy asymptotics + a finite neutral/charged threshold inventory + forward positivity to the local half-order. It is not evidence for nonzero in string theory. The actual marked, common-subtraction direct-cycle calculation or a uniform physical bound on its moving continuum remains necessary. No specialist has checked this note.

Reproduce: from this directory run python -B check_hostile.py.
