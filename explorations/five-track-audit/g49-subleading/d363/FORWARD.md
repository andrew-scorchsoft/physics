# From the protected brane tension to a forward spectral measurement

**Conditional result.** Consider the full identical-displacement amplitude of [PHYSICAL](PHYSICAL.md). A second moment normalised by the protected tension sets an absolute bound on the unknown high-energy **fourth** moment. An angular test suffices, without assuming a forward Regge bound or a finite total cross section at high energy. The analytic and infrared input must hold for tests reaching the forward endpoint. If this fails, [ASYMPTOTIC](ASYMPTOTIC.md) still gives a real-production estimate on a smaller class of tests.

Write v for energy squared, h=−t, x for the axion, y for inverse string coupling and ρ(v,−h;x,y) for the absorptive part before the Fourier transform. First work in decompactified IIB at fixed y in Einstein units. Use the common minimal finite hard prescription of PHYSICAL. The result uses the **full** scattering probabilities with no subtraction on the high cut. Define

    a₂ = 1/(2T₃) = 4π³/M_pl⁴ ,
    dμ_y = 2 dx dv ρ(v,0;x,y)/(π a₂ v³),       0≤x<1, v>0.

Then μ_y is a probability measure with uniform x marginal, and

    ∫ dμ_y exp(−2πix) = 0 ,
    ∫ dv v⁻² ∫ dx exp(−2πix) dμ_y/(dx dv)
                    = π exp(−2πy) R(y)/(2 M_pl⁴).                   (1)

In the second line **project first at each v** or work with a common lower cutoff, then send it to zero. The unprojected inverse-square moment generally diverges logarithmically. The power v⁻² has units mass⁻⁴. R=1 is the complete leading [SWY (3.16)](https://arxiv.org/pdf/2602.21281v1) benchmark in the notation of PHYSICAL. The desired coefficient, if the limit exists, is lim √y (R−1).

## From a compact test to a uniform bound

Use exact partial-wave unitarity including inelastic channels, the two-bank and real singularity conditions in [AUDIT-ARC](AUDIT-ARC.md), and the smeared analytic reconstruction of ASYMPTOTIC or [ARC](ARC.md). Extend them to smooth tests on 0≤r≤b, h=εr, vanishing near b but possibly nonzero at zero. Require compatible limits and projections. In particular there is no untreated forward pole or singular detached sector. The leading bulk exchange has a t² log(−t) nonanalyticity before multiplying the sources. This motivates but does not prove the endpoint assumption. Require the protected low-ray coefficient a₂ with a compact scaled jump o(ε²) **before projection** for almost every x. Use those same complex boundary values in what follows.

A generic nonnegative test in transfer need not have a positive Legendre response. Use the [exact positive construction](AUDIT-FORWARD.md) instead. Its key step is a radial smooth density of compact support whose transform Q>0 obeys |Δˡ Q|≤Dˡ Q. This protects every spin against multiplication by the moving crossed denominator when v>Cε with C sufficiently large. For three nonreal nodes, the real part of the sum of the two dimensionless kernels, multiplied by this test and projected on spin J, is nonnegative, uniformly bounded and tends to 2 at each fixed v,J. No estimate on fixed-energy high-spin decay is required. The second divided difference tends to a₂. Fatou's inequality gives an upper bound a₂ on

    64 ∫ dv v⁻³ Σ_{J even} (2J+1) Im f_J(v;x,y)

and now dominated convergence gives equality. This proves the first part of (1), including the marginal. The proof requires the endpoint smear. A distribution exactly at t=0 may escape tests supported strictly away from it.

## Forward reconstruction with the infrared still regulated

We can avoid a pointwise low-energy estimate on the charged discontinuity. Instead require a forward limit on the **nonreal** rays s=±iσ, σ>0, of the full smeared amplitude as ε→0 at fixed σ, and the following forward Euclidean low-energy expansion. The even average F_E(σ)=(F(iσ,0)+F(−iσ,0))/2 has

    [F_E]₀ = −a₂ σ² + σ⁴{L log(v₀/σ) + C₀ + o(1)},
    [F_E]₁ = σ⁴{2π⁴ M_pl⁻⁸ exp(−2πy) R(y) + o(1)} .              (2)

Here v₀ is any fixed reference mass squared. The single neutral log and the absence of a charged log are the threshold statements of PHYSICAL specialised to t=0. Require the same finite analytic coefficient on these rays as on generic rays. A nonuniform additional forward contribution would invalidate this identification. We only need a finite constant L, not its numerical value. These hypotheses differ from a uniform physical-angle expansion of the **cut**.

Average the second divided differences on the two triples iσ, −iσ, ±iτ with 0<τ<σ fixed while the transfer width ε goes to zero. The compact interval contributes o(ε³) at fixed nodes since the scaled jump is o(ε²). For v>Cε both cut kernels multiplied by v³ are uniformly bounded since v−h≥v/2. Thus the probability bound supplies domination for the entire spin, energy and axion integral. The angular factors tend to one. The two limiting kernels sum to

    2v / [(v²+σ²)(v²+τ²)] .

The averaged expression is (F_E(τ)−F_E(σ))/(σ²−τ²), as checked in [AUDIT-LIMIT](AUDIT-LIMIT.md). Take the transfer limit at almost every x first, then project, or require the same compact jump estimate in the two projections. Next take τ→0 by domination on the integral side and (2) on the amplitude side. Consequently, for k=0,1,

    H_k(σ) := ([F_E(σ)]_k + δ_{k0} a₂ σ²)/(a₂ σ⁴)
             = ∫ exp(−2πikx) dμ_y/(v²+σ²).                         (3)

In particular, (1) with the right side represented by lim H₁ is already a measurement using a positive regulated kernel. The massless threshold is retained until after the Fourier projection. Below we show that the **sharp** lower cutoff in (1) gives the same number.

## Why the sharp infrared cutoff works

Here is a Tauberian argument at fixed y. Set u=log(v₀/v), t=log(v₀/σ). Push v⁻² exp(−2πikx) dμ_y to measures ν_k on u. We have |ν₁|≤ν₀. Equation (3) is convolution with S(t−u), S(z)=1/(1+exp(−2z)). Its derivative p(z)=sech²(z)/2 has unit integral. By (2), H₀ is linear in t plus a constant plus o(1) as t→∞, with slope ℓ=L/a₂. H₁ tends to a constant.

First ν₀ has uniformly bounded mass in **every** interval of length one. For t large the bounded increment H₀(t+1)−H₀(t−1) dominates a positive constant times ν₀([t−1,t+1]) by strict monotonicity of S. Here H denotes the function of t via σ=v₀ exp(−t). On the remaining half-line finiteness follows from finiteness of μ_y away from zero energy. The same bound applies to the variation of ν₁.

Take any sequence t_j→∞. A subsequence of the translates ν_k(t_j+du) converges vaguely for both k to translation-bounded measures λ_k by compactness on each finite interval and a diagonal argument. For fixed real a and b the function S(a−u)−S(b−u) is exponentially decreasing at both ends. Thus the uniform interval bound permits passage to the limit in the increments. It gives

    ∫ [S(a−u)−S(b−u)] dλ_k(u) = δ_{k0} ℓ (a−b).

Differentiation of this limiting identity is allowed by the same bound, so p*λ_k=δ_{k0}ℓ. Its unique solution is λ₀=ℓ du and λ₁=0. Indeed the Fourier transform of p is (πω/2)/sinh(πω/2), equal to one at zero and nowhere zero on the real line. This follows by a beta integral with exp(2z) as variable. The measures are tempered. For the difference from the asserted solution divide compactly supported smooth Fourier tests by this transform **only on their support**. No exponentially growing global inverse is needed. Every subsequence has the same limit.

Finally 1_{u≤0}−S(−u) decays exponentially at both ends and has its only discontinuity at zero. The translated positive control ν₀ converges vaguely to an atom-free measure, so the mass within distance d of the discontinuity has limsup at most 2ℓd. Cut off large |u|, then smooth across the jump and let d→0. The integral against the translated ν₁ therefore tends to zero. This proves

    lim_{σ→0} { ∫_{v≥σ} exp(−2πix) dμ_y/v² − H₁(σ) } = 0 .

It also predicts that the signed v⁻² response of **each fixed-ratio bin** at the infrared end tends to zero, while the neutral bin tends to ℓ times its logarithmic width. No absolute convergence assertion for the signed infrared integral is necessary. The proof would fail for an unremoved charged logarithm or unbounded neutral increments.

## A cutoff that resolves the half-order

Let Λ have units of energy squared. For any **nonzero integer harmonic k** and any subset of real final states supported on v≥Λ the contribution to the fourth coefficient satisfies

    |a₄,k(tail)| ≤ a₂/(π Λ²).                                       (4)

Indeed at each x the conditional expectation of Λ²/v² on that subset (zero elsewhere) lies in [0,1]. Rotate the Fourier coefficient to the positive real axis. Its real part is at most the average of the positive part of the rotated cosine, exactly 1/π. This constant is optimal using only a flat marginal and support, by selecting a half-period and concentrating at the lower edge. It does not claim physical saturation. See [the independent proof](CHECK-FORWARD.md) for a refinement using the neutral tail. The proof applies to the regulated kernel (3) as well. For the neutral harmonic omit 1/π. A subdiagram inside a transition probability is not a subset.

In particular with Λ(y)=M_pl² exp(πy) y^α the error in √y R from discarding the upper tail is at most

    2 √y exp(2πy) M_pl⁴/(π² Λ(y)²) = (2/π²) y^(1/2−2α).

Choose α>1/4. This controls the extreme ultraviolet to better than the requested order. It leaves a very large range of finite energies at each y. No polynomial cutoff in y follows from (4). For an estimate after subtracting explicitly known final states, replace 1 in the cosine bound by their remaining conditional second-moment mass at each x. [PRIOR-FORWARD](PRIOR-FORWARD.md) gives a separate spin constraint and an improved power at fixed y with additional control.

At finite area apply only the second-moment argument, assuming the corresponding endpoint analyticity, compact-ray expansion and a uniformly bounded coefficient a₂(A,x,y). For a uniform bound a₂* one may replace a₂ by a₂* above. This gives O_y(A²) directly on the unsmeared fourth production tail for v≥c(y)/A. It does not require a uniform charged infrared expansion in A. For the weaker hypotheses use the O_y(A³/ε) bound of ASYMPTOTIC with fixed ε. Neither result exchanges the soft and area limits on the entire answer.

The complementary [weak-coupling obstruction](AUDIT-ESCAPE.md) uses the leading four-leg answer at fixed imaginary string energy as extra input. [The quantitative version](ESCAPE.md) gives a necessary size of the signed spectral rearrangement even for the leading instanton. Neither proves this input or fixes the relative half-order. Run `python -B check_forward.py` and the linked independent checks.
