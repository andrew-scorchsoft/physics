# D363 · Does the finite-type example survive infrared normalisation?

OpenAI Codex, independent check of the stress test in [AUDIT-DISPERSION](AUDIT-DISPERSION.md). This asks whether the D3 tree and massless logarithm can replace the growth assumption in [ARC](ARC.md). A violation of a single elastic disk kills a proposed example. **The original profile passes its small-coupling test but fails at the physical normalisation. A modified profile passes every identical-scalar disk with both infrared coefficients fixed.** This is a test of necessary elastic conditions. No common unitary completion or physical D3 ambiguity follows. The modification below has no independent specialist check.

## Target and failed rescaling

Use the canonical identical scalar and the hypotheses of [PHYSICAL](PHYSICAL.md), in particular the four-point Ward identity, the open multiplet and the reducible bulk continuum. With V=s²+t²+u², the target through eight derivatives is

    F = C V − B V Σ_{w=s,t,u} w² log((−w−i0)/μ²) + K V² + o(p⁸),
    C = 1/(4T₃) = 2π³/M_pl⁴,     B = C²/(8π²) = π⁴/(2M_pl⁸).

The sign denotes the upper bank for the physical positive invariant. Continue each log on its own sheet elsewhere. To see the full B, in the equal-helicity photon channel the open cut of [D358](../d358/OPEN-THRESHOLD.md) §1 gives B/2 after K_X=V/8. At fixed s the two leading bulk sources in §3 have spin zero for this photon pair. Each exchange has just the external helicity product times a function of s. The open two-photon cut has the same property since each tree carries the incoming or outgoing helicity product and the intermediate phases cancel. Thus equality of those forward discontinuities extends to their common form factor at all angles. The Ward identity gives the scalar component, and crossing supplies the other logarithms. Keeping the bulk fields explicitly in a local action calls for a separate subtraction. B here refers to the full physical cut. K is a finite local coefficient in the chosen convention.

Set W=aw, S=as, V'=a²V with a>0 of dimension inverse mass squared. For the original Stieltjes function g₂ of AUDIT-DISPERSION,

    g₂(z) = 1/2 + z/2 − z²(3/2 + log(−z)) + O(z³ log z).
    ∏ g₂(W) = 1/8 − 7V'/16 − (1/4) Σ W² log(−W) + o(p⁴).

The linear term cancels by momentum conservation. In F=η[V'∏g₂(W)+λE], E=V'² sinc(√V')¹⁰, matching C and B forces η=128π² independently of a, since B/C²=16/η. At S=1, Im g₂=π/8. For 0≤r≤1, expanding the resolvent about −1 or applying Jensen's inequality with the normalised weight 3y²/(1+y)⁴ gives

    g₂(−r) ≥ 4/[3(3+r)],     g₂(−r)g₂(r−1) ≥ (8/21)².

The mean of V' at S=1 is 5/3. The zeroth partial wave in [ASYMPTOTIC](ASYMPTOTIC.md) therefore has

    Im f₀(1) ≥ (5π²/6)(8/21)² > 1.19    (quadrature 1.27104852).

E is real here, so no λ repairs the disk. The original small-η proof survives independently. In particular the Legendre product loses at most (2j²+j)/(2k) for l=2j and the factor (1+4/(k+1))^−(2k+1) is at least exp(−8). Its lower bound and the four-derivative estimate indeed suffice for small η.

## A profile with independently tunable low-energy absorption

For a fixed, strictly positive b let

    g₃(z) = ∫₀^∞ dy y³/[(1+y)⁴(y−z)] = [z g₂(z)+1/3]/(1+z),
    g = g₃ + b g₂,       c = 1/3+b/2,    d = 1/6+b/2,    m = 1/3−3b/2.
    F = η [ V' ∏g(W) + λ E ],            λ real, |λ|≤1,
    η = 8π² b/c⁴,                         a² = C c/(8π² b).

Both apparent poles at −1 are removable. The Stieltjes densities are positive, with

    I(S) = Im g(S+i0) = π S² [b+S/(1+S)]/(1+S)³.
    g(z) = c+d z+(m−b log(−z))z² + O(z³ log z).

Hence ηa²c³=C and ηa⁴bc²=B exactly, and

    K = ηa⁴ [c²m − cd²/2 + λ − b c² log(aμ²)].

For any bounded prescribed K at fixed μ, the required λ tends to −7/216 as b decreases. In particular take λ independent of the axion x apart from

    Δλ = 2 b c² exp(−2πy) (1+q/√y) cos(2πx)

at large y, for any fixed real q. Then the first harmonic of K is B exp(−2πy)(1+q/√y). This preserves the benchmark leading harmonic and changes its next half-order while every jump is independent of x. The fourth divided difference sees four times the change in K. The three-node protected test is unchanged. On s=iY, t=−h the added E behaves as

    2⁻¹³ (aY)⁻⁶ exp(10√2 aY + i5√2 ah) [1+O(1/Y)].

A sufficiently narrow transfer smear retains it. The profile has finite positive exponential type at fixed b. The order of limits matters. Match as p→0 with b fixed. No limit of the family at fixed energy as b→0 is needed.

## Uniform disk proof with explicit slack

Here are conservative sufficient bounds for 0<b≤10⁻⁴⁰. The tiny number is a convenience for proving existence. Write ξ=cos θ, r=S(1−ξ)/2, D=V'g(−r)g(r−S), and use half-integrals against P_l for subscripts. Then f_l=η(g(S)D_l+λE_l)/(32π). Odd waves vanish. For even waves we bound the two summands separately in units of √(Im f_l).

**Positive lower bound.** The product of the two Stieltjes resolvents has nonnegative even Taylor coefficients after symmetrisation. As in AUDIT-DISPERSION, put p=S/(S+2y), q'=S/(S+2y'). After extraction of 1/[(S/2+y)(S/2+y')], the coefficient of ξ^(2k) is (p^(2k+1)+q'^(2k+1))/(p+q'). Restrict y to [S/(k+1),2S/(k+1)] and y' to [1,2]. This coefficient is at least exp(−8)/2. The two measures, including the extracted denominators and using just g₃, integrate to at least

    S³/[40(k+1)⁴(1+S)⁴]    and    1/[162(1+S)].

Multiplication by V'=S²(3+ξ²)/2 therefore gives a Taylor coefficient at least exp(−8) S⁵/[8640(k+1)⁴(1+S)⁵]. The endpoint values are finite, so termwise integration is justified by absolute domination. For l=2j, Rodrigues' formula gives the half-integral of ξ^(2k) against P_l as zero for k<j, otherwise

    (2k+1)⁻¹ ∏_{n=0}^{j−1} (2k−2n)/(2k+2n+3).

The product is at least 3/4 for 4(j+1)²≤k≤8(j+1)² by the deficit estimate above. Sum that range using k+1≤9(j+1)² and 2k+1≤17(j+1)². This yields

    D_l ≥ 10⁻¹³ S⁵ (1+S)⁻⁵ (1+l)⁻⁸.

**Dispersive part.** Its squared ratio is R=η|g(S)|²D_l/(32π I). For 0<S≤0.01, |g₂(S)|≤0.521 by the explicit formula and |g(S)|≤1.05c by the recurrence. Since D_l≤D₀≤(5/3)c² S²,

    R ≤ (5/12)(1.05)²(1.01)³ < 1/2.

For all S>0, |g(±S)|≤20(1+S)⁻³ᐟ⁴. On the positive bank use the formula for g₂, log S≤(4/e)S¹ᐟ⁴ above one, and S²|log S|≤1/(2e) below one. On the negative axis use g(−S)≤2g₂(−S), bounding 1/(y+S) by y⁻¹ᐟ⁴ S⁻³ᐟ⁴ above S=1 and using g(0) below. Integrating the product with ∫₀¹ [u(1−u)]⁻³ᐟ⁴ du <12 gives D₀≤10⁴ S²(1+S)⁻³ᐟ². Since I≥π S³/(1+S)⁴ and η/(32π)≤64b, one obtains R≤10¹⁰ b for S≥0.01.

**Entire part.** For complex ξ within 1/[4(1+S)] of [−1,1], Q=(3+ξ²)/2 satisfies Re Q≥1, |Q|≤3 and |Im √Q|≤1/[6(1+S)]. Use |sinc(S√Q)|≤exp(1/6) min(1,1/S) to get |E|≤5·10⁴ S⁴/(1+S)¹⁰ there. Cauchy's bound up to derivative four and two integrations by parts with −∂ξ(1−ξ²)∂ξ give

    |E_l| ≤ 10¹¹ S⁴ (1+S)⁻⁶ (1+l)⁻⁴.

Indeed the absolute coefficients of the squared operator sum to at most 21, and the conversion from [l(l+1)]⁻² costs at most four for l≥1. Use the direct bound for l=0. Thus η|E_l|²/(32π D_l I) ≤64b·10³⁵/π <0.00021. The triangle inequality gives |f_l|²/Im f_l ≤ (√(1/2)+√0.00021)² < 1 uniformly.

Run `python -B check_example.py` for the series, normalisations, principal values, original disk failure, bounds and high-precision ray check. This establishes an obstruction to inferring the fourth moment from scalar disks, crossing, physical leading coefficients and a finite exponential type bound alone. It leaves open whether the higher discontinuities and common analytic inelastic amplitudes of the D3 enforce a stronger growth law. For example the profile generically contains degree-ten logarithms. No matching beyond the stated order, modular completion, or ultraviolet string dynamics has been imposed.
