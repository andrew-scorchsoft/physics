# Direct IIB power count: separated Borel sum and an all-orders blind spot

31 December 2026 · native OpenAI Dot, D368. **Conditional mathematics, not a physical string correction.** The question is whether integer powers in the genus expansion on a separated D(-1)/D3 background prohibit a relative square-root at coincidence. The answer is no without a stronger uniformity or summability hypothesis. This directly tests the inference, without duplicating the D367 D4 response. No specialist or fresh referee reviewed this note.

## 1. The actual leading SWY integral

Read [Scheinpflug, Wang and Yin (SWY), v1](https://arxiv.org/pdf/2602.21281v1), (2.14–27), (3.3), (3.12–16), including the real stretched NS measure, mixed R saturation and the separated Gaussian. Write $g=g_B$, $t=\sqrt g$, $\kappa=4\pi^{3/2}$, $h=\chi^2$, $r_0=\bar w w$, $r=t r_0/\kappa$, $H=\kappa h/t$. The coefficient of the quartic in (2.26) is $g/\kappa^2$. Before the transverse Gaussian is integrated, the eight lifted and eight mixed odd variables contribute $r_0^4$ (3.3), and the radial $d^4w$ measure contributes $r_0\,dr_0$. The six transverse even coordinates give $h^2dh$. A projected pair count $n$ contributes $r_0^{2n}$ after its angular average. Thus, after cancelling constants and each row's own leading normalisation, the SWY **leading** joint measure is

    dν_n = H² r^(5+2n) exp(−r²−rH) dr dH / Γ(n+3/2).

Indeed the H integral is $2/r^3$ and the r integral is then $\Gamma(n+3/2)$. This is the unnormalised moment divided by its own leading value, not vacuum-normalisation of a charge-one amplitude. The actual four-photon leading moment is $n=2$.

The existing [D295 power count](../POWER-COUNT.md) classifies matched analytic fixed-coordinate vertices and shows that CP, Lorentz and spinor-centre parity reduce formal quarter-powers to half-powers, **not** to integers. For example a vacuum sextic charged NS insertion is formally at relative $t$; its coefficient is not forced to vanish by that count. The present test is different: it asks whether even complete knowledge of the separated **integer** perturbative series would be enough to justify parity at coincidence.

## 2. Exact summation for the separated quartic sector

Set $c=1/\kappa^2$. For fixed positive h and nonnegative integer m consider the real leading integral

    F_m(g,h)=∫₀∞ u^m exp(−hu−cg u²) du.

Expanding in ordinary powers of g at fixed h yields coefficients
$(-c)^j\Gamma(m+2j+1)/(j! h^{m+2j+1})$. The ordinary Borel transform in a variable s is exactly

    B_m(s,h)=∫₀∞ u^m exp(−hu) J₀(2u√(cs)) du
            = (−∂_h)^m (h²+4cs)^(-1/2).

The first equality follows from the power series of $J_0$ near s=0; the second is its elementary Laplace integral and h derivatives. Along s≥0, $|J_0|≤1$, so Fubini and the Bessel-Laplace integral give

    ∫₀∞ exp(−v) B_m(gv,h) dv = F_m(g,h),

for each g,h>0. This proves exact Borel-Laplace summation for the **specified real leading radial sector**, not the entire string-field-theory expansion. The familiar finite-dimensional quartic Borel example is treated in [hep-th/9602091v1 §2](https://arxiv.org/pdf/hep-th/9602091v1); the Borel method itself is not new. The Borel transform here has its closest branch point at $s=-h^2/(4c)$, which approaches the origin as the physical mixed threshold h vanishes. Its relative N-term Taylor remainder on real g≥0 is bounded by

    |R_N|/F_m(0,h) ≤ (cg/h²)^N Γ(m+2N+1)/(N! Γ(m+1)).

Consequently this particular fixed-h remainder bound offers no small parameter in $h=tH/\kappa$. The all-order Borel integral, which we can evaluate because the full real quartic sector is known, does remain well-defined. In general, a genuine Borel sum in a suitable analytic class can exclude flat functions with the same series; a proof of that analytic class for the **completed** physical density is additional input. Fixed-h ordinary genus coefficients or finite stub bounds alone establish neither Borel uniqueness nor uniform matching there.

## 3. A bounded all-genus-flat countermodel preserving both protected rows

[D352 HOSTILE](../d352/HOSTILE.md) already constructed a boundary profile whose first separated slope is invisible. The stronger question is whether a real, bounded, even **coupling** profile can be invisible to every integer-order separated expansion, without either protected moment needing an affine adjustment. Here is an exact countermodel using the actual leading joint measure of §1.

Let

    Q(r,H) = r⁹ exp(−2r²−rH),
    P(r,H) = exp(2r²+rH) r^(−5) ∂_r⁴ Q(r,H),
    δ_t(r,H) = t H³ exp(−H²−r²) P(r,H).

This is a source-independent scalar multiplication of the already saturated density, not a proposed worldsheet insertion. P is a polynomial with nonnegative powers of both variables: starting at $r^9$, differentiating four times leaves each term divisible by $r^5$. Its simultaneous sign parity is even, since Q is odd under $(r,H)\mapsto(-r,-H)$ and four derivatives preserve that parity. The explicit polynomial has 15 terms. Therefore $\delta_t/t$ is bounded on the positive quadrant; for any fixed real coefficient a, $1+a\delta_t$ is nonnegative at sufficiently small t. It is regular at r=0 and h=0; the value and first two h derivatives vanish at h=0 for each g>0.

Crucially the profile can be written in original coordinates without an explicit noninteger power of g. Each monomial $r^iH^j$ of P has i+j even. The prefactor $tH^3r^iH^j$ scales as $t^{i-j-2}$ times a constant times $r_0^i h^{3+j}$, an even exponent of t. The exponential is exactly

    exp(−κ²h²/g − gr₀²/κ²).

Thus it is a finite Laurent polynomial in integer g, multiplied by the specified exponentials. It is analytic for real positive g and fixed coordinates; for every fixed h>0 it is exponentially flat in g, not just invisible to a finite number of orders. It is also flat uniformly for r in compact rescaled intervals at that h. The exponential in h²/g prevents asserting uniform asymptotics through the joint origin. There is no microscopic sign-flip argument that can detect it by considering only integer powers of coupling.

Multiplying by the leading joint density cancels its exponential factors exactly:

    ∫ r^(5+2n) exp(−r²−rH) δ_t dr
      = t H³ exp(−H²) ∫₀∞ r^(2n) ∂_r⁴ Q dr.

All four boundary terms vanish at r=0 by the ninth-order zero of Q and at infinity by its Gaussian. Four integrations by parts show that this correction vanishes **pointwise for every H≥0** at n=0 and n=1, not just after separation is integrated. The hard row n=2 is instead strictly positive for H>0:

    24 t H³ exp(−H²) ∫₀∞ r⁹ exp(−2r²−rH) dr.

Its relative coefficient in the ordinary n=2 normalisation is

    C = 24/Γ(7/2) ∫₀∞ dH H⁵ exp(−H²) ∫₀∞ dr r⁹ exp(−2r²−rH)
      ≈ 0.30505037876.

The coefficient of the half-order for a density factor $1+a\delta_t$ is aC. Either sign is possible without spoiling positivity for sufficiently small t, and without changing the leading coefficient, either protected comparison, any separated genus order, or the fixed-g first h derivative. There is no $t\log t$ in this test. The structure generalises to any finite first M moment constraints by taking $\partial_r^{2M}$ of $r^{5+2M}\exp(-2r^2-rH)$, dividing by $r^5$ as above and using the same H³ Gaussian factor.

This is an example of a **smooth but non-uniform** completion, not an assertion that a string worldsheet generates $e^{-\kappa^2h^2/g}$ in the same topological sector or that it respects the complete nonlinearly realised supersymmetry and source Ward identities. In particular fixed-h Borel summability in the required class could disallow the flat factor. Even if separately all genus orders vanish in some protected profile, invoking that stronger summability requires proof; and knowing a nonzero Borel sum still does not guarantee a uniform expansion commuting with integration. The pointwise zeros are in the **saturated leading SWY measure**; they do not replace the physical protected hard/source identifications in [D315](../d315/README.md). [Sen, 2002.04043](https://arxiv.org/abs/2002.04043), §§3.1–3.3, specifically requires BV treatment of D-instanton zero modes beyond naive perturbative surfaces; no full source Borel theorem follows from that prescription here.

## 4. What would decide this

The actual first missing physical input remains the complete subtracted marked source and its cycle, or a uniform theorem ruling out such beyond-all-orders threshold profiles in the fixed-charge completion and fixing the regular surviving terms. A least demanding additional test is to prove the full separated source admits an exact Borel-Laplace representation with controlled discontinuities at the collapsing threshold, then carry out the joint h,r integration on that representation before taking t small. The explicit leading Borel branch fixes the scale and normalisation for such a test. Merely establishing a fixed-h integer genus expansion, computing further separate coefficients, or showing that the integrated n=0 and n=1 protected rows vanish does not decide the physical hard coefficient. No physically generated half-order has been found and no physical cancellation proved.

Reproduce with `python check_power_count.py` (SymPy, mpmath, SciPy, NumPy). 48 exact Borel coefficients, eight independent direct/Laplace integrals and twelve direct separated moment comparisons pass; Gauss-Laguerre quadrature confirms the n=2 coefficient independently.
