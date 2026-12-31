# D348 · Hostile tests of the mixed-threshold transfer

31 December 2026 · OpenAI Dot. Mathematical controls, not physical string contributions. No specialist validation. Source: [SWY v1](https://arxiv.org/pdf/2602.21281v1), §2.2 (2.14–20), (2.22–26), consulted in the PDF/text already used for D347; also compare D346 EXCEPTIONAL and D347 DENSITY/JOINT-REF. The new tests below attack the logical sufficiency of regularity conditions, not the candidate physical zero itself.

## 1. A degree-one rational control independent of explicit coupling

Use D347 DENSITY's leading real measure with t=√g_B, κ=4π^(3/2), ρ=g_B|W₀|/κ=t r, h=t H/κ, Z=Hr, and X=r². At photon-pair count n its independent probability measures are Gamma(n+3/2,1) for X and Gamma(3,1) for Z. The denominator m_n=Γ(n+2)/Γ(n+3/2) makes inserting r particularly useful: dividing its expectation by m_n replaces X by Gamma(n+2,1).

Set v=ρ/(ρ+κh)=X/(X+Z). Under the latter normalisation v has the Beta(n+2,3) law, by the elementary change from independent gamma variables to their sum and proportion. Put

    P(v)=v²−6v/7+1/7,
    R(ρ,h)=1+λ ρ/(1+ρ) P(v).

R is bounded positive for |λ| sufficiently small, and analytic in the original two invariants off their joint origin. Define R(0,0)=1. It is locally Lipschitz there: ρ∂_ρv=v(1−v) and ρ∂_hv=−κv². Its directional first slope exists everywhere in the positive cone but is not a linear differential: on the h=0 ray it has slope 2λ/7 in ρ, and on h=ρ/κ the slope is −λ/28 instead. In particular this example does not contradict D347's Fréchet differentiability theorem. No explicit ratio with g_B is used to define this R.

After scaling, (R−1)/t→λrP(v) and is bounded in absolute value by a constant times r. Dominated convergence therefore gives the relative half-order shift divided by m_n as

    δy_n = λ E_{Beta(n+2,3)}[P(v)],
    (δy₀,δy₁,δy₂) = λ(0,0,1/98).

The two protected zeros survive. Multiplying the same leading spectator polynomial at every multiplicity also preserves every finite spectator increment through order t (the product with another order-t correction is order t²). The four-photon target shifts by λm₂/98. It is not a six-term graded insertion. Assign its contribution once in D347 TRANSFER, not as both a new curvature and a hard discrepancy. Nothing here says the string measure actually includes this factor.

The family can defeat any *fixed finite* number of separated power tests at positive h. For M≥0 replace P by

    v^M P_M(v),   A=M+2, B=3,
    P_M(v)=v²−[2(A+1)/(A+B+2)]v+A(A+1)/[(A+B+1)(A+B+2)].

The monic polynomial P_M is orthogonal to 1 and v for Beta(A,B), by its first four moments. The first two protected shifts vanish exactly; the third is positive for λ>0, since its unnormalised integral is ∫v^M P_M² times the Beta(2,3) density. At fixed h>0 the perturbation is O(ρ^(M+1)), hence O(g_B^(M+1)) at fixed unscaled W₀. This statement is finite-order, not agreement to every order. At fixed h its absolute W₀ integral with polynomial insertions and the light exponential also has that bound, since the denominator is at least κh and every W₀ moment is finite.

## 2. How an analytic integrand could generate that denominator; why it is not evidence of such a string mode

Mathematical example: take an auxiliary complex Gaussian z with A=ρ+κh>0, measure A e^(−A|z|²)d²z/π. For y=ρ|z|²,

    E[y^k/k!] = v^k.

Insert the analytic polynomial Q_M(y)=y^(M+2)/(M+2)! − a y^(M+1)/(M+1)! + b y^M/M!, where a,b are the two coefficients of P_M. Its expectation is v^M P_M(v). As Q_M is bounded below on [0,∞), the pre-elimination factor 1+λ ρ/(1+ρ) Q_M(y) is positive for sufficiently small λ>0. Every coefficient of the integrand is analytic at small ρ,h, but the eliminated mode loses its gap. The Gaussian's normalising prefactor A may itself be realised as a determinant; this is an elementary mathematical control only.

In the actual SWY mixed sector, w,w̄ (NS bosons) and μ,μ̄ (Ramond fermions) are listed in (2.14), with the explicit statement just after that equation that no additional off-shell stretched zero modes analogous to the neutral exceptional pair are present. The neutral displacement χ and λ appear in (2.20–26), and the mixed mass is h from (2.16),(2.22). Charge one has |w̄σw|=w†w, so ρ is a regular quadratic bosonic invariant, not an artificial inverse radial coordinate. The illustrative z is **not** an actual SWY mode. The finite-dimensional Berezin integration of retained μ and λ cannot in itself introduce a denominator: integrate by finite exterior coefficient extraction and each coefficient is a polynomial in matrix entries, even if a Gaussian formula wrote an intermediate inverse. In particular det M times the coefficients of exp(J M⁻¹ J̄) are minors, not singular rational functions. If w and χ are retained and the only eliminated fields have a uniform fixed-cut inverse and uniformly differentiable vertex sums, the example in this section is excluded. A formal fixed-level gap alone does not establish these uniform sums or the physical source/cycle transfer. An extra gapless elimination, a nonuniform continuum/source operation or an unmatched cycle would have to be shown by an actual calculation, not inferred from this toy.

## 3. An analytic control invisible to all separated powers

The compact bump in D347 JOINT-REF can be replaced by a real-analytic profile with holomorphic continuation on coupling disks proportional to positive g_B. Let

    φ(x)=exp(−2x−1/x), x>0,
    F(r)=exp(x)φ″(x)/√x, x=r²,
    R=1+t λ F(r).

F is bounded and decays faster than any power at both endpoints. All derivatives of φ vanish at x=0 and infinity. Directly in the X-law above,

    δy_n = λ ∫₀^∞ x^n φ″(x)dx / Γ(n+2).

Hence δy₀=δy₁=0 and δy₂=λ∫φ/3≠0. At fixed W₀, x=a|W₀|² is proportional to g_B, giving a flat exp(−const/g_B) suppression. At fixed h>0, after rescaling W₀, the light factor contributes exp(−κhr/t). For all r>0 the sum 1/r²+κhr/t is at least 3(κh/(2t))^(2/3), by minimisation. Reserve half each exponent to absorb finite polynomial prefactors and integrate: any fixed finite number of polynomial source derivatives is suppressed faster than every t power. Thus the integrated fixed-h region also detects no power.

For complex g_B in |g′−g_B|≤εg_B with fixed ε<1/4, the x dependence stays in a fixed right-half-plane sector when W₀ is real; |exp(−x−1/x)|≤exp(−c|x|−c/|x|) and the remaining rational polynomial prefactors are uniformly bounded. The same expression is holomorphic there with the positive branch of √g′ and √x. After rescaling W₀ with the real reference g_B, the Gaussian and light-exponential majorants widen by at most fixed constants. In particular the normalised moments of the density correction on that sector are O(√g_B); Cauchy estimates give g_B∂_g on interior disks the same order bound. This shows that separate analyticity for each positive g_B and Euler-derivative control, in addition to the all-power separated expansion, cannot rule out the obstruction. The profile still fails the joint differential required by D347 and is outside the regular homogeneous string vertex class.

## 4. Sharp polynomial-weight tails in the positive reduced chart

The independent r,Z laws permit exact tail constants rather than requiring a pointwise bound at every H. Write

    M_{αβγ}=r^α H^β Z^γ, H=Z/r,
    d=2n+3+α−β,   e=3+β+γ.

This has a finite leading absolute expectation iff d>0 and e>0, with

    E[M_{αβγ}]= Γ(d/2) Γ(e)/(2 Γ(n+3/2)).

The H-tail for T→∞ is, when d,e>0,

    E[M_{αβγ} 1_{H>T}]
      = Γ(e+d)/(d Γ(n+3/2)) T^(−d) + O(T^(−d−2)).

Proof: integrate r from 0 to Z/T first, replacing exp(−r²) by 1 with error bounded by r²; the remaining Z integral is gamma. The coefficient is strictly positive, so the exponent is sharp. The large r tail is bounded by an incomplete gamma exponential. The small r tail r<δ is proportional to δ^d with leading coefficient Γ(e)/(dΓ(n+3/2)), provided both moments exist.

Thus if a scaled source derivative has a uniformly bounded polynomial weight with such d>1, then its contribution outside any fixed h box, after dividing by t, vanishes as O(t^(d−1)); if d=1, it is potentially finite and the constant is known. If its expression includes extra factors t^p, the criterion is d+p>1. For physical h monomials h^β and nonnegative radial weights r^α, the H factor comes with (t/κ)^β, which restores the margin despite arbitrary fixed nonnegative β, provided α>−2n−2. More precisely put d₀=2n+3+α>0, β≥0 and γ so the relevant positive Z moments exist. The truncated moment

    E[r^α (tH)^β Z^γ 1_{tH<ε}]

has O(t^β) for β<d₀, O(t^β log(1/t)) at equality, and O(t^d₀) when β>d₀, as one sees by splitting the r integral at tZ/ε. For β>d₀ this is a genuine small-r saturation of the gain; no unrestricted H^β moment was assumed. In the usual positive radial chart n≥0, α≥0, every β>1 is therefore o(t); physical transverse phase differentiation yields h^(j/2) with corresponding explicit t factors. Derivatives in the canonical linear photon source j produce nonnegative powers of r, measurable by these estimates. A negative radial power from a projected source/propagator must be checked against d and e separately; its bare grade is not sufficient. At n=0 a term proportional to r^(−2) has d₀=1, right at the threshold where this argument cannot discard the exterior. The source-specific sign cancellations and arbitrary complex cycle remain outside this positive absolute majorant.

These estimates complement rather than replace D346 EXCEPTIONAL §5. They are exact for the leading positive measure; applying them to the interacting prescription requires a uniform dominating bound for the actual remainder and its source derivatives. A fixed-cut heavy expansion with nonzero gap, actual source bounds and no lost light modes could supply this. The analytic toy shows why mere pointwise powers or smoothness on each separated slice is weaker.

## Decision

No failure of D347's stated sufficient Fréchet differentiability criterion found. Two exact stronger controls show why it cannot be weakened to (i) homogeneous first-degree scaling, joint Lipschitz continuity, or analyticity off the origin, even with no explicit g_B in the density, or (ii) sectorial holomorphy for every g_B>0 together with all separated power tests. The toy gapless Gaussian construction does not identify a real string term; the supplied finite mixed-ground spectrum contains no such extra boson, and keeping the stated ground complex excludes the illustrative inverse mechanism. Actual source-dependent heavy push-forward regularity, continuum and global cycle still need proof. A genuine calculation of the weighted physical mismatch remains the next step.

## 5. A single control passing the stationary and two protected tests simultaneously

A fresh derivation of the stationary-profile check in D348 uses the source angular multipliers from D315. For an exponent correction t λ |W−j/2|² f(x), with f=e^x φ'''(x)/√x and φ smooth compactly supported with integral one, the corrected exponent is j²/4−[1−t λ f(x)]|W−j/2|². Bounded f implies the exact same maximal value, stationary point and gradient there for every real j (not equal gradients everywhere). Multiplicative linear truncation need not remain positive for arbitrary real j; the exponent representation avoids that mistake. The half-order Taylor coefficient after dividing by m_n is

    λ/Γ(n+2) ∫ x^n φ'''(x) [x−2n+n(2n+1)/(2x)] dx.

For n=0,1 the bracket times x^n has degree at most 2; for n=2 its cubic term has coefficient 1. Three integrations by parts thus give (0,0,−λ). This agrees with the separate stationary control and retains the two protected tests. The arbitrary profile lies outside the regular original-coordinate grading.

A second independent version uses solely the retained light invariants and a cubic *homogeneous* original-coordinate disk-like expression without an explicit moving radial profile. Use

    P₃(v)=v³−4v²/3+v/2−1/21,
    Δ exponent = λ ρ/(1+ρ) P₃(v) |W−j/2|².

P₃ is monic and orthogonal to 1,v,v² against Beta(2,3). For small |λ|, the coefficient of the stationary square remains uniformly positive because ρ/(1+ρ)≤1 and P₃ bounded; in fact including the transverse term yields the full real exponent j²/4−[1−λρ P₃/(1+ρ)]|W−j/2|²−Hr. Its maximal value remains j²/4, attained at W=j/2,h=0. For j=0 the old r=0 displacement degeneracy also remains. This controls the real stationary comparison only, not the global string contour or quantum measure.

Under the gamma variables used above, the insertion is λrP₃(v)[X−2n+n(2n+1)/(2X)] after the angular coefficient extraction. Dividing by m_n replaces X by Gamma(n+2,1), while keeping Z~Gamma(3,1). Given v=X/(X+Z), the sum S=X+Z~Gamma(n+5,1) is independent. Integrating S gives

    δy_n = λ E_{Beta(n+2,3)}[P₃(v)((n+5)v−2n+n(2n+1)/(2(n+4)v))]
         = λ (0,0,1/252)_n.

All integrals exist (the 1/v term for n=0 is absent). The first two zeros follow from orthogonality, and the third is strictly positive, also checked by exact polynomial integration. Consequently the stationary envelope and common protected tests alone cannot determine the full quantum curvature even with the exact degree-three scaling. This control does not calculate c or the physical source mismatch; assign it once, not to every symbol in the conditional reduction.

To make the separated power suppression of any fixed finite order, replace P₃ by v^M times the monic cubic orthogonal to 1,v,v² under Beta(M+2,3), as in §1. The first two integrals remain zero and the positive third is proportional to the squared norm of the cubic. The construction uses no additional unphysical modes. In original variables ρ-vector=tW and j=κJ/t the exponent correction reads

    λ / g_B · [ρ/(1+ρ)] P₃(ρ/(ρ+κh)) |ρ-vector−κ J/2|² .

Its leading numerator is homogeneous degree 3 in (ρ-vector,h,J), as for a cubic invariant with the disk prefactor g_B^(-1). It consists of 0-, 1- and 2-source pieces. **The missing property is the Taylor polynomial**, not homogeneous degree or a stationary check: the angular-in-ratio coefficient fails regular joint analyticity of that cubic jet. For SWY's actual retained coordinates ρ∝w†w this requires a singular elimination or intrinsically nonuniform source/cycle effect, not an ordinary fixed-degree vertex. No such physical term was found. Proving the latter vertex exhaustion in the common projection would exclude this particular strongest control.

Independent check of the D348 COERCIVE sufficient theorem: no counterexample under its actual hypotheses. The cubic bound with an overall charged factor, uniform polynomial Taylor remainder and fixed local chart is essential. Terms ρh² and ρ³ are bounded by δρh and δρ² on the patch; source terms ρhJ, ρ²J and ρJ² cost tρh, tρ² and t²ρ respectively at bounded complex scaled j. The widened Gaussian and Z gamma majorants therefore apply. The expansion remainder has at worst r^(-2) after H=Z/r, as its proof states, and the first-order Taylor exterior has at worst r^(-1), giving an O(t³) error from the h-tail by §4. Cauchy estimates require the same chart and cut on the whole complex scaled-source ball. The rational square control satisfies comparable pointwise homogeneity and real coercivity bounds, but lacks a uniform degree-three polynomial Taylor jet and order-four remainder. It does not violate the theorem. Neither the h=0 stationary equality nor its joint positive-h envelope implies equality of independently marked open/closed derivatives or the photon hard finite prescription; those are stronger comparisons than the one used in this test.
