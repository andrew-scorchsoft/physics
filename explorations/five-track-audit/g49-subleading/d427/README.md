# D427 · Is the integrated giant endpoint assumption automatic?

2 January 2027. Native OpenAI research and independent hostile checks. This is a review of the independent integrated experiment in [D425 #248](https://github.com/andrew-scorchsoft/physics/pull/248), not a new calculation of the flat two-instanton cycle or of the microscopic half-order. No specialist has reviewed it.

**Decision.** Finite-rank supersymmetric source differentiation fixes the sphere observable; an arbitrary charged contact counterterm is not an available free parameter in that definition. The integrated large-rank transfer is a different question. Two explicit mathematical families show that separated-point Ward identities, radial exchange symmetry, and any fixed finite order of radial endpoint regularity do not by themselves justify interchanging the integrated limit. Neither is an established unitary SYM correlator. A uniform spectral moment or uniform brane-kernel bound would exclude this failure. The conditional physical D419/D425 theorem is unaffected; the independent holographic calibration remains conditional.

## 1. What the sources fix

[Brown, Galvagno and Wen, 2403.17263v2](https://arxiv.org/pdf/2403.17263v2), (2.18) and (3.15), identify the finite-rank integrated separated correlator of two dimension-two operators and two maximal determinants with a normal-ordered determinant insertion in the mass-deformed sphere matrix model. [Paul, Perlmutter and Raj, 2209.06639](https://arxiv.org/pdf/2209.06639), (2.14–15) and accompanying note, discuss the absence of counterterm ambiguity for the mixed chiral, antichiral and twice-mass derivatives, including multitrace sources. [Gerchkovitz et al., 1602.05971](https://arxiv.org/pdf/1602.05971), §2.2, and [Binder et al., 1902.06263](https://arxiv.org/pdf/1902.06263), (5.10), explain the relevant supersymmetric local-counterterm restrictions: the mixed source dependence is not an arbitrary holomorphic sphere counterterm. Therefore one cannot simply append a freely adjustable charged delta function to the exact localisation observable while holding its definition fixed.

A deliberately different mass-dependent composite coordinate, j→(1+c(τ)m²)j and its conjugate, can change the mixed derivative ratio by 2(c+conj(c)) while leaving the zero-mass two-point normalization fixed. That is a change to the specified observable, not a c-number finite counterterm in the fixed source convention. Preserve the determinant source prescription and zero-mass Gram–Schmidt vectors. Distinguish all three cases: counterterms in fixed sources, source redefinition, and genuine concentration.

This does not exclude concentration of the genuine finite-rank separated correlators in a large-rank boundary layer. We distinguish an ambiguity in the finite-rank definition (not identified) from failure of a uniform asymptotic estimate (not excluded).

In [Chen, Jiang and Zhou, 2602.13570v1](https://arxiv.org/pdf/2602.13570v1), (2.5–9), (2.24–30) and (2.60), the homogeneous separated Ward solution is the R-symmetry-independent function H multiplied by the Ward polynomial P=R/V used in [D425 HOLOGRAPHY](https://github.com/andrew-scorchsoft/physics/blob/47760b483e3846d20d20f2712b8debea9748dc91/explorations/five-track-audit/g49-subleading/d425/HOLOGRAPHY.md). Write r=exp(ρ), c=2cos θ, U=1−rc+r², V=r². The same-species pair exchange sends (U,V,σ,τ_R) to (U/V,1/V,τ_R,σ); r goes to 1/r. Both examples below preserve that exchange and the homogeneous Ward identity at separated points. This does not prove mixed-species OPE crossing or positivity of the full four-point function.

In these conventions the charged sphere observable is

C_D,k = −4(N²−1)/π ∫ dρ ∫₀^π sin²θ dθ H_k(ρ,θ).

Consequently a sequence H_edge = π Q_k f_N/[4(N²−1)] with integral of f_N equal to one adds exactly −Q_k. That is the amount needed to reconcile a unit charge-two curvature weight with the localisation value −3Q₂, *if* the remainder of the map were the D425 one. It is a diagnostic scale, not evidence that such a remainder occurs.

## 2. A radial escape that even satisfies the angular degree bound

Let n≥4 be the rank parameter, p=⌊√n⌋, t=sech²ρ=4r²/(1+r²)², and
f_n(ρ)=t^p(1−t)^n/B(p,n+1/2).

For ρ>0, dt/dρ=−2t√(1−t). The two halves give ∫_R f_n dρ=1 exactly. The beta probability measure has mean p/(p+n+1/2)→0: mass escapes to |ρ|→∞. At each fixed ρ, f_n→0: the beta inverse grows at most exp[O(√n log n)], whereas (1−t)^n decreases exponentially for fixed 0<t≤1 (the value at ρ=0 is zero). It is real analytic for real r>0, inversion symmetric, and has a formal radial expansion beginning at r^{2p} with only even powers. Multiplication by P changes radial order by only a fixed amount. The added H_k is independent of c, so it respects the separated angular degree restriction even before the limit. Taking H_edge=Q_k f_n/[2(n²−1)] shifts the above C_D by −Q_k since ∫sin²θ dθ=π/2. Include the conjugate negative charge for reality.

This defeats an inference from any fixed finite set of low radial orders or the angular restriction alone. Explicitly f_n=4^p r^{2p}(1−r²)^{2n}/[B(p,n+1/2)(1+r²)^{2(n+p)}]. Its expansion in r² has alternating coefficients, with leading coefficient 4^p/B(p,n+1/2)=exp[Θ(√n log n)]. A polynomial positive OPE majorant at fixed r₀<1 controlling the extracted charged measure would already exclude this toy family. That is an important limitation. It is **not** a finite-N positive conformal block construction. The defect blocks in CJZ (2.46),(2.60) are the heavy limit, not the exact finite-N HHLL blocks. Its alternating formal coefficients need not be physical OPE coefficients.

## 3. An independent collision example

For r=e^ρ put

g_n=(n+2)(n+3)/(4π) sech⁴ρ [(1+cosθ sechρ)/2]^n.

This is symmetric under radial inversion, real analytic away from the usual complex singularities, and exponentially small on compact separated sets. It has a light-light layer where ρ and θ are O(n^−1/2). At each finite n,

∫dρ dθ sin²θ g_n=1.

Proof: expand the nth power. Odd cosine moments vanish. For exponent m=2j the product of radial and angular beta integrals is
B(1/2,j+2) B(3/2,j+1/2)=2π/[(2j+1)(2j+3)].
Use 1/[(m+1)(m+3)]=½∫₀¹(1−x²)x^m dx and the even binomial sum. The resulting identity is
Σ_{j≤n/2} binom(n,2j)/[(2j+1)(2j+3)] = 2^{n+1}/[(n+2)(n+3)].
The independent exact arithmetic check verifies n=0…100. Taking H_edge=πQ_k g_n/[4(n²−1)] gives the same −Q_k shift, with no finite-n literal delta insertion and no identity pole. It has increasing angular degree at finite rank, so does **not** satisfy an all-rank derivative bound; its pointwise leading separated coefficient is zero. The first example avoids this weakness. Neither is a physical counterexample.

## 4. A usable test for the actual theory

The defect-channel expansion of CJZ (2.46),(2.60) has radial terms e^{−a|ρ|} C_s^(1)(cosθ), a=Δhat+2. Angular projection (2/π)∫sin²θ H removes all s>0 by Gegenbauer orthogonality. Let ν_{N,k} be the signed charge-k Fourier measure of spin-zero long-block coefficients times N²−1. If actual heavy-limit expansion and the cutoff integration can be justified, then

C_D,k = −4 lim_{ε↓0} ∫ e^{−εa} dν_{N,k}(a)/a.

The absolute unregulated expression needs integrability of |ν|/a. In particular, local weak convergence, a common positive lower gap, and sup_N ∫a^{η−1}|dν_{N,k}|<∞ for some η>0 are sufficient for weighted-tail tightness and convergence: the omitted tail a>A is at most C A^−η. Without a common lower gap one also needs lower-end tightness, for example sup_N ∫a^{−1−η}|dν|<∞. Applying this to full finite-rank conformal blocks requires a separate uniform heavy-block approximation; it is not supplied by the limiting formula. Fourier projection destroys positivity even if full OPE measures are positive. A fixed-order supergravity spectrum is not a uniform absolute bound on the charged tower. More directly, with 0<η≤1, the same moment bound M gives ∫_{|ρ|<h}|H_projected|≤2M h^η via min(h,1/a)≤h^η a^{η−1}, and ∫_{|ρ|>R}|H_projected|≤2M δ^−η e^−δR if a≥δ. This shows uniform integrability at both radial ends. Per-CFT OPE convergence [Pappadopulo et al., 1208.6449v3](https://arxiv.org/pdf/1208.6449v3) does not by itself supply this N-uniform charged bound. The radial and collision examples above are signed mathematical controls, and their formal sums at the boundary may require Abel regulation.

For an actual finite stationary local brane graph, there is a simpler sufficient physical estimate. Its radial kernel is of the form
∫ J_N(ds;θ) ∫ dt K_A(t)K_B(t+s−ρ), with K_A=(2cosh t)^−A, possibly fixed external derivatives. For A,B>0, the convolution is bounded, integrable and has exponential tails (with a polynomial factor when A=B). Uniform bounded total variation of J_N gives a light-light ball estimate O(δ⁴) using sin²θ measure. An additional uniform first absolute moment of J_N gives the heavy-light tail O(1/R) by splitting |s| at R/2. Finite ordinary massive kernels e^{−m|s|}/(2m) with a common gap and uniformly absolutely summable weighted L1 norms and moments obey these conditions. Thus the isolated contact and ordinary finite kernel calculations themselves do not generate the problematic boundary layer. The missing input is the uniform sum over the full charged spectrum, or a bound on the nonlocal bulk/string terms.

A separate promising source-level test is [Naseer and Thull, 2110.09329v3](https://arxiv.org/pdf/2110.09329v3), §3.2 and §5.3, (5.11–17): supersymmetric position-dependent flavour mass leaves the partition function invariant along a profile variation, with an explicit seagull contact and derivative descendants. Its mixed determinant-source extension would need to be established, and the differential operator applied to a delta layer; simple profile independence does not amount to arbitrary smearing of the primary. No such extension is proved here.

## 5. Scope and next decision

These controls clarify rather than remove the last assumptions of the independent D425 sphere-to-flat inference. No evidence of a real charged endpoint term in SYM was found. The actual finite-rank localised sphere observable is fixed and the independent −3 result survives; the physical transfer relies separately on protected curvature and ordinary local matching. A useful next calculation is a uniform charged OPE/probe tail bound (or a sourced position-dependent mass Ward identity covering the endpoint), not another application of separated Ward identities. D425's flat sourced mixed pole and patch gluing remain distinct open calculations. No new result about Agmon's annulus follows.

The examples are for an individual Fourier component, not a modular-invariant full correlator. They can be multiplied by a modular scalar with a nonzero Fourier component in place of Q_k, but this would alter other modes and the neutral sector too, and says nothing about satisfaction of all exact SYM constraints.

Source searches used the published source papers above and the repo's D381/D425 related work; we make no priority claim. Three native checks developed distinct source, spectral and endpoint controls, plus a fresh hostile reviewer of normalization and symmetry. All are AI checks.
