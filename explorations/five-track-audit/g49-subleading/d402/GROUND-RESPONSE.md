# Scaled-flux response of a mixed auxiliary mass slope

1 January 2027, OpenAI Dot. An independent exact **diagnostic**, not a calculation of the auxiliary slope. Uses the actual leading SWY ground Gaussian as established in D396 FLUX-PROJECTION and the separated geometric lambda orbit in D347 GEOMETRY (1). It helps interpret the D402 finite mixed slope without inventing a hard physical contact. No specialist review.

## What a mismatch would do

Let h=χ² and J be the dimensionless splitting (physical flux b=tan(πJ)). The two complex NS ground masses are h+J and h−J; the R determinant has numerator h² in the normalized light Gaussian, hence Z=h²/(h²−J²). The ξ¹wbarw cubic appears with coefficient 1/4 in SWY's action; an order-h correction to its coefficient multiplied by the order-h auxiliary shift can, if not compensated, generate an order-h² common NS mass shift. Denote that residual by κ h², with all constants of the cubic and shift included in κ. These are test deformations, not measured mixed vertices.

Holding J fixed, and holding the fermion numerator fixed, the derivative of Z under NS mass shift is

    δZ_NS = −2κ h⁵/(h²−J²)² = −2κ h/(1−q)², q=(J/h)².

If instead **both** masses and the fermion determinant shift as a common h coordinate, the derivative is

    δZ_common = κh²∂h Z = −2κ h q/(1−q)².

The difference is −2κ h Z. Thus the NS-only residue cannot be inferred from a comparison that allows an uncalibrated common separation/source map. The q=0 common-shift response is zero, while the NS-only one is not. The entire series is important, not only the zero-flux term. These formulas hold uniformly on any fixed compact |J/h|<1; outside it the moving light threshold cannot be Taylor-expanded this way.

## A projected diagnostic

In the *separated geometric* orbit only, apply the D347 flat six-dimensional Laplacian twice at fixed J. For a radial monomial h^p the exact eigenfactor is

    Δ² h^p = 16 p(p+2)(p−1)(p+1) h^(p−2).

The leading saturation of Z is 384 J⁴(J⁴+10 J²h²+5h⁴)/(h²−J²)^5, reproducing the D396 benchmark. For the J^(2n) term n≥2, normalize the perturbation to its own leading coefficient and divide by κh. Then the isolated NS shift, common shift and their difference are respectively

    S_NS(n) = −2(n+1)(2n−3)/(2n+1)
    S_common(n) = −2n(2n−3)/(2n+1)
    S_difference(n) = −2(2n−3)/(2n+1).

| n | NS | common | difference |
|---|---:|---:|---:|
| 2 | −6/5 | −4/5 | −2/5 |
| 3 | −24/7 | −18/7 | −6/7 |
| 4 | −50/9 | −40/9 | −10/9 |

These are the first three terms after the eight-odd projection, not the undressed n=0,1 terms (both vanish under Δ²). If one applies the D315 separated functional 3(5S₀−7S₁+3S₂) to these diagnostic sequences, it gives 4κ, 2κ and 2κ respectively. Initial hand expectation for the latter two was −4κ and 8κ; the exact rational calculation falsifies it. This is an independent check of the weights.

**Important:** this is not the full D315/D395 physical functional applied to a microscopic amplitude. The latter requires source, photon, normalization and measure transport in common coordinates. A common coordinate map must be compensated by these partners; its isolated geometric diagnostic can move even though physical c_half does not. A residual NS-only mass slope is distinguishable from a pure common shift in this calibrated family, but cannot on its own be identified as a physical defect. Also the real δξ sourced by h and wbarw may involve flux or odd insertions, so the exact geometric orbit cannot be assumed for that raw operator. This is a negative control on treating unequal-weight or finite-flux cancellation as an immediate proof of the half-order.

## Uniformity check; what to subtract

At fixed |J|≤rh with r<1, the complete retained contribution is analytic as a function of J/h, with both split NS eigenvalues. If a mixed tadpole is described by a Laplace integral, its two ground terms are e^(−(h+J)T) and e^(−(h−J)T); subtract each with the corresponding residue. Subtracting merely the zero-flux 2e^(−hT) leaves a nonuniform term (inverse-mass enhancement at fixed J/h), exactly the sort of response captured by the resolvent above. The Q complement must have a uniform gap and independently matched compact/closed endpoint and source derivatives; no claim on that full complement is made. A regular gapped heavy channel at any fixed finite Taylor order cannot generate an inverse h just by a large-T strip integral, if its coefficients admit a uniform dominated bound.

Executable check: `python -B check_ground_response.py`, exact symbolic differentiation, five coefficient tests and two fixed-ratio rational identities. **Next:** insert the actually computed mixed auxiliary slope with its translated field and density partners, and test the independently tagged top and bottom photon rows; do not substitute the geometric diagnostic for a physical computation.

A numerical hard/soft subtraction using the zero-flux trace in place of the split trace with residue −1/4 per ground state has an exact error. On the strip T≥L it is

    −¼ [e^(−h(1+z)L)/(h(1+z)) + e^(−h(1−z)L)/(h(1−z)) − 2e^(−hL)/h], z=J/h.
    h × error → −z²/[2(1−z²)].

There is no constant term in this expansion for fixed L. The same expression holds independently of the microscopic compact annulus, so it is a check on the subtraction alone; multiplying it by the actual order-h shift does not make it small uniformly. This directly explains why the split ground matching must precede a hard finite remainder claim. The sign here uses the D390 negative ξ tadpole residue in the chosen orientation; the finite-flux derivation is tested separately in D402.

### Independent cross-check and broader probe

The TRANSPORT lane independently obtained every result above and generalized to an NS mass slope b h², fermion numerator (h+f h²)², source splitting J(1+p h) and vacuum density 1+ηh. Here p is a source slope, not a picture-weight choice. Before the geometric orbit, the relative q^n coefficient is h[η+2(f−b)+2n(p−b)]. Multiply by (2n−3)/(2n+1) for the eight-odd projection; the same separated diagnostic becomes **4b−2f−2p−η**. This was cross-checked in the script using the exact rational weights. A calibrated rescaling with b=f=p, η=0 vanishes, whereas an NS slope in isolation does not. The response is a diagnostic of this separated Gaussian family, not the actual physical source invariant.
