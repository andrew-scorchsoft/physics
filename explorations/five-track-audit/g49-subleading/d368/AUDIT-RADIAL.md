# Independent hostile check of the D368 radial exclusion

31 December 2026. Different Dot agent, independently checked [RADIAL](RADIAL.md) against [SWY v1](https://arxiv.org/html/2602.21281v1) (2.17)–(2.19), (2.27), (3.2)–(3.4), (3.12)–(3.16) and the geometric trace in [D345 ANNULUS](../d345/ANNULUS.md) and [ODD-MELLIN](../d345/ODD-MELLIN.md). Verdict: the restricted integrated cancellation and powers pass. The physical caveats are necessary, not optional. No specialist check.

## 1. Independent derivation from the trace

For closed-cylinder time u, grouping on k=nm gives

    O(u) = 2 Σ_(k≥1) k² σ_odd(k) exp(−2πku),
    σ_odd(k)=Σ_(d|k,d odd)d.

Thus O=F''/(2π²), with F=Σ_(k≥1) σ_odd(k) exp(−2πku). Subtract the even divisors from the ordinary divisor series and use the E₂ modular transformation:

    F=[2E₂(2iu)−E₂(iu)−1]/24
     = [u⁻²(E₂(i/u)−E₂(i/(2u))/2)−1]/24.

It follows that at the origin F=1/(48u²)−1/24+exponentially small remainder (including differentiated estimates). At infinity the original series decays. With A=1/(16π²),

    ΔO=O−Au⁻⁴ = (1/(2π²)) (F−1/(48u²))''.

In R(h)=∫u⁻³ exp(−2πh/u) ΔO du the leading massless term subtracted from I(h) is AΓ(6)/(2πh)^6=15/(128π⁸h⁶).

For every integer k=0,...,4 the joint absolute moment is finite: by integrating h first it equals

    Γ(k+1)/(2π)^(k+1) × ∫₀∞ u^(k−2)|ΔO(u)| du.

At small u exponential decay wins; at infinity the large-u integrand is O(u^(k−6)), integrable for k≤4. Consequently ∫h²R(h)dh is an ordinary absolutely convergent integral, equal to Γ(3)/(2π)^3 × ∫ΔO du. The exact derivative primitive above is zero at both ends. For k=0,1,3,4 I evaluated this same convergent *direct time integral* numerically without using the radial agent's rational beta kernel. It independently agrees with the exact nonzero coefficients in RADIAL; see check_audit_radial.py. In particular the nonzero absolute moment does not disappear from every weighted integral: the k=2 cancellation is signed.

The identity requires subtracting the entire global h^-6 extrapolated light pole in this representative. An alternative cut-local subtraction changes the integral of the remainder by its compensating light part; the result is not a cancellation theorem for either arbitrarily cut contribution. A full physical BV sewing must supply precisely the matching and avoid double counting.

## 2. Check the mixed-sector weighting

The paper's mixed Gaussian is exactly normalised to unity in (2.17)–(2.18). The mass term in (2.27) is quadratic in χ with bosonic eigenvalue h; the mixed fermionic matrix is linear in χ and its determinant proportional to h². The bosonic four-real-dimensional mixed radial measure is r₀ dr₀ where r₀=w̄w. In the ordinary leading sector (3.3) the λ,μ integral instead gives r₀⁴; hence retaining both r₀⁴ and h² would double count the lifted-fermion saturation. In the separated R insertion λ⁸ is already present, so all further Yukawa factors containing λ vanish. Using all source derivatives on the linear mixed disk is consistent with the restricted insertion being tested; this is not a justification that every actual external source derivative acts there.

For source factors at angular order 2n, normalise by q^(2n)/(2n+1)! with q=√a. The ordinary scalar reduced radial integral (omitting only fixed angular and determinant factors) is

    L_n(q)=q^(2n)/(2n+1)! × ∫₀∞ dr r^(2n+5) exp(−q²r²)
                                    ∫₀∞ dh h² exp(−hr)
          = q^(−3) Γ(n+3/2)/(2n+1)!.

This is positive at every n and exactly establishes the relative q³ scaling of the denominator, *provided* the heavy insertion's common source and λ normalisation have a finite, q-independent leading factor. For the heavy insertion define F_n(z) as the expectation exp(−z V²) in the gamma law V~Gamma(2n+2,1); then its numerator up to that fixed factor is

    K_n(q)=q^(2n) ∫₀∞ h^(2−2n) R(h) F_n((q/h)²) dh.

The gamma bound 0≤1−F_n(z)≤(2n+2)(2n+3) z holds uniformly, and 0≤F_n≤1. Therefore dominated convergence and ∫h²R=0 imply K_0/q²→−6∫R. For n=1 K_1/q²→∫R. In the former, there is no reason for the next weighted coefficient to vanish and it does not. For n≥2 put h=qz and use bounded R with F_n small-z bound O(z^(2n+2)) when its argument is z^-2. The remaining integrable weight is z^(2−2n), and, exchanging the two positive integrals, the kernel constant is

    ∫₀∞ z^(2−2n)F_n(1/z²) dz
      = (1/2) Γ(n−3/2) E[V^(3−2n)]
      = 12 Γ(n−3/2)/(2n+1)!.

Thus K_n(q)/q³→12R(0)Γ(n−3/2)/(2n+1)!. In particular n=2 gives R(0)√π/10. Equivalently relative to L_n (fixed conversion factors omitted), the leading coefficients at n≥2 read

    K_n/L_n = 12 R(0) Γ(n−3/2)/Γ(n+3/2) q⁶ + o(q⁶).

The analogous orders at n=0,1 are q⁵. For errors, bounded Lipschitz R and the majorant of the z weight give O(q log(1/q)) in K₂/q³ and O(q) at n≥3. For n=0,1 split h=q: h<q error is O(q) after dividing respectively by q²; at h≥q use Taylor remainder bounded by z² E[V⁴]/2 for F_0, and z E[V²] for F_1. This gives O(q) as well. None of these estimates assumes differentiability of an unknown full coupling asymptotic.

## 3. What was not validated

* D345's oscillator trace is taken in its geometrically transported Goldstino chart; this audit independently checks the modular and radial operations on that trace, not the underlying GS physical source insertion or its transfer to the off-shell covariant BV section.
* D345's connected zero-flux λ⁸ component has no marked flux derivatives here. The full four-open amplitude also includes flux dependence of the heavy cylinder and the complementary source terms, external θ saturation and other worldsheet topologies. R does not encode those terms. Changing the displacement density or source chart can affect its weight. The common hard subtraction is not constructed by this check.
* The estimate q⁵/q⁶ is relative to the restricted comparison at fixed canonical source scaling. Replacing the heavy NS/R action by the Gaussian and only retaining the already prescribed leading quartic is exactly the hypothesis being tested, not an assertion that any unknown interaction is negligible globally.
* Thus absence of a relative q term is robust for this one fully integrated geometric primitive, but says nothing conclusive about the full physical half-order. The separate [HOSTILE continuum countermodel](HOSTILE.md) identifies a different unproved uniformity condition; it is not a contradiction to this restricted theorem.

Reproduce independent direct-time moment checks with python -B check_audit_radial.py.
