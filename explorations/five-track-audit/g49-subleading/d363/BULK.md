# D363 · A nonzero opposite-charge residue from the M5 metric

**Conditional physical factorisation result.** A marked pair has a calculable long-range piece. For equal all-in photon chiralities the two shape polarisations of the eleven-dimensional graviton measure a mixed particle's scalar charge. In the crossed zero-transfer limit every elastic spin state has the same nonzero pole coefficient, including at oscillator level one. The squared residue per state has an area-independent nonzero Fourier harmonic in a specified lattice projection. The corresponding identity supertrace is zero. Neither trace is the timelike, hard four-photon kernel.

This tests whether the missing interaction could be ruled out by a vanishing one-particle overlap, or computed by inserting the mass in the [D362 scalar logarithm](../d362/WRAPPED-MIXED.md). Both shortcuts fail. A contact or a subtracted reducible exchange is a different question from this pole.

## Canonical sources

Use mostly plus signature, a flat neutral brane at rest, Einstein units, and strip the conserved parallel momentum delta function and overall scattering phase. The torus coordinates have period one. In a common noncompact metric write

    G = (A/y) ((1,x),(x,x²+y²)),    τ=x+iy,   T₃=A T₅=M_pl⁴/(2π)³,
    W=|w|/R,    1/R=A T₂=√(2πT₃ A),
    κ₉²=κ₁₁²/A=κ₁₀²/(2πR)=√(2πT₃ A)/(2T₃²).

These follow from the Einstein action with coefficient 1/(2κ²), [Schwarz (3)–(7), (11)–(14)](https://arxiv.org/pdf/1307.5795) and [Klebanov §3](https://arxiv.org/pdf/hep-th/9702076), T₃=√π/κ₁₀. The area A is (2π)² times Schwarz's A_M. Change the sign of q relative to the plus convention for string charges. In the fixed-area Einstein reduction the internal metric term inside the gravitational bracket is −tr(G⁻¹∂G G⁻¹∂G)/4. Its trace is 2((∂x)²+(∂y)²)/y². Thus the canonically normalised real waves are

    χ_x=δx/(√2 κ₉ y),   χ_y=δy/(√2 κ₉ y).

[Berman, (7)–(13), (19)–(22), (28)–(31b)](https://arxiv.org/pdf/hep-th/9804115) reduces the chiral tensor on the torus. In the second PST gauge the Born–Infeld coefficient is √y and the theta coefficient is x. The latter comes from the reduced PST term combined with the Wess–Zumino sector. At fixed background with the photon itself canonical, variation of the Maxwell term gives

    δL = (√2 κ₉/4)(−χ_y F² + χ_x F·*F) + κ₉ h^{μν} T_{μν}.

Here the Hodge orientation fixes the sign assigned to x. The two scalar matrix elements agree in absolute value with [Gubser, Klebanov and Tseytlin (3.15)](https://arxiv.org/pdf/hep-th/9703040) after normalising the compact zero mode. The metric perturbation is 2κ₉ h. The vector kinetic terms are independent of the area and the four-dimensional stress tensor is traceless. A single bulk two-form enters through an odd photon term, and a pullback displacement or a fermion bilinear needs additional brane legs. A single fermion cannot couple to the two bosons. The static Wess–Zumino charge without photons is a different source. These observations apply to the leading three-point source, with the bulk field evaluated at the unperturbed brane. They do not remove higher-point companions in an interacting graph.

Write f_i=i k_i∧ε_i, F₁₂=f₁·f₂ and take *f_i=iσ f_i, σ=±1, on both legs. Then the mixed Maxwell stress vanishes, and in the order (y,x) the two-photon source vector is

    J_σ = κ₉ F₁₂ (−1,iσ)/√2 .

For opposite chiralities F₁₂ and f₁·*f₂ vanish. The graviton instead sees κ₉ times

    t_{μν}= f_{1 μρ} f_{2 ν}{}^ρ + f_{2 μρ} f_{1 ν}{}^ρ − η_{μν} F₁₂/2.

The check of equal-helicity normalisation is |F₁₂|=|s₁₂| for normalised back-to-back photons. On the four-photon neutral component F₁₂F₃₄ has the helicity factor 4K up to external phase conventions when 12 and 34 are the two opposite-chirality groups. This fixes the connection to [D358](../d358/OPEN-THRESHOLD.md).

## An actual soft bulk coupling to a conjugate pair

Take two external bulk legs of charges (p,q,w) and (−p,−q,−w), with one crossed to an incoming particle. The torus momentum covector is 2π(q,p). Put

    u=p−qx,   m=(2π/√(Ay))√(u²+q²y²),   M=m+W .

For q=±1 and |w|=1 the string oscillator level is one, with the minimal intermediate multiplet of 4096 states, 2048 of each statistics. See [Schwarz §2.3](https://arxiv.org/pdf/1307.5795) and [de Wit–Lüst (7), (10), discussion before (15)](https://arxiv.org/pdf/hep-th/9912225). This is an asymptotic **bulk** state. Assume a differentiable BPS one-particle mass shell with a simple LSZ pole and a regular leading soft matrix element, in a charge sector in which the stated degeneracy persists. The BPS equality M=m+W puts a possible multiparticle threshold exactly there. The existence and regularity of such a pole throughout moduli space do not follow from the mass formula. One can impose the argument on the perturbative one-string pole or on a specified pole subspace satisfying these conditions.

For relativistic states normalised with 2E, the leading scalar insertion is −∂M²/∂χ_a times the identity. To see it, vary the one-particle energy E at fixed spatial momentum and integer charge. The diagonal matrix element is 2E ∂E=∂M². On a degenerate subspace with the same differentiable mass, differentiating the spectral equation and projecting on both sides removes the connection of the basis and gives the identity matrix times that derivative. Equivalently in the inverse propagator, differentiating the residue multiplies the on-shell zero. A fermion scalar mass insertion gives the same result by the spinor normalisation 2M. This is the scalar force coupling of [Heidenreich, Reece and Rudelius §4.1](https://arxiv.org/pdf/1906.02206), expressed here with relativistic external legs. Similarly the forward stress matrix element is 2P_M P_N, by translation charge and regular conserved stress form factors.

The exchanged momentum Q has nine-dimensional square Q², with its parallel components fixed at the photon vertex. The shape exchange contributes, per elastic polarisation and in the convention using a stripped 1/Q² propagator,

    A_σ^shape = F₁₂ r_σ/Q² + subleading numerators and regular terms,
    r_σ = κ₉² y(∂y−iσ∂x) M²
        = −κ₉² M m (u−iσ qy)²/(u²+q²y²).

The last equality follows by differentiating m², then multiplying by M/m. Complex conjugation interchanges σ. For the opposite photon chiralities the graviton pole numerator is 2κ₉² t_{μν}P^μ P^ν. The trace subtraction in the propagator drops out. Both expressions have degree two in the marked photon momenta at fixed massive momentum, before the propagator. In a simultaneous real soft scattering limit Q also scales down, so the resulting leading exchange can have degree zero. Its residue should be defined by factorisation or by varying the full transverse transfer, since the real forward contraction itself can vanish. The mixed vertex with its propagator has mass dimension −5, as required with two 4D and two 9D legs. For pure KKB, m=0, the shape pole is zero while the stress coupling need not be.

No neutral single-winding brane overlap was used. The torus mode exchanged is neutral and the massive charge is conserved at a **bulk** vertex. For a rigid infinite brane, transverse recoil is negligible in energy. At finite spatial volume V₃ the leading energy change for absorbed transverse momentum is |Q_perp|²/(2T₃V₃), so the static formula requires the infinite-volume limit or explicit recoil states. Pullback and contact interactions regular in Q² cannot change the isolated massless-particle residue. Canonical pole factorisation here assumes the leading physical photon source just given. It excludes neither nonlocal source dressing beyond that input nor a separate short-distance pair amplitude.

## What its Fourier weight actually is

Strip off both photon tensors and both massless propagators. The product of the two crossed elastic residues for opposite marks on the same spin state is

    P = r_+ r_- = κ₉⁴ M²m² = κ₉⁴ (m⁴ + 2Wm³ + W²m²).

In particular [P] has mass dimension −10. This quantity fails even dimensionally as a replacement for a dimensionless degeneracy multiplying a four-dimensional bubble. Its identity supertrace is zero on a complete massive multiplet. An ordinary squared matrix element is positive and sums with **both** statistics positive. Neither operation is the signed first Fourier mode of the hard timelike cut.

Define the nonzero Fourier harmonics of the p sum for q=1 by periodising tempered distributions, discarding the zero-frequency support of polynomials. Equivalently differentiate five times in x, periodise the resulting integrable derivative, and divide by (2πik)⁵ for k≠0. This is an algebraic projection of residue data, not a regularisation of the full physical state sum. At k>0 only 2Wm³ contributes, since m² and m⁴ are polynomials in u. In the transform with phase exp(2πiku),

    FT[(u²+y²)^(n/2)] at k
      = 2√π (πk/y)^(-(n+1)/2) K_{(n+1)/2}(2πky) / Γ(−n/2) .

A Gaussian integral proves the formula for Re n < −1. Continuation as tempered distributions away from zero frequency gives n=1,3. In particular the transform for n=3 is 3y² K₂(2πky)/(2π² k²). Substitution gives, for **one** q orientation, one w and one polarisation,

    [Σ_p P]_k = 12√2 π^(5/2) |w| √y K₂(2πky) / (k² T₃^(5/2)).
    [Σ_p r_σ]_k = (y ∂y+2πσky) [−4π |w| √(Ay) K₁(2πky)/(k T₃)] .

In the first line the powers A × A^(1/2) × A^(−3/2) cancel exactly. The relative series begins 1+15/(16πky)+O((ky)⁻²) after factoring 6√2 π^(5/2) |w| exp(−2πky)/(k^(5/2) T₃^(5/2)). There is no half-power in this particular product. The second line provides an independent chirality test. The σ=+1 derivative kills the leading positive-charge exponential times its constant coefficient. A sum of products is not a product of Fourier sums.

The nonzero mode grows as |w| already per spin state, including the band |w| of order 1/A. There is no absolute convergence of the projected product tower. This diagnoses a missing propagator, form factor and contact calculation, not a physical divergence. For q=r>0, restricting p to one residue a modulo r replaces u by r(j+a/r−x). The first Fourier formula acquires r³ exp(−2πika/r). Constant weights cancel unless r divides k. Level-dependent weights need the [arithmetic sum](SPECTRUM.md) over a. Opposite torus orientation is related by simultaneous reversal of momenta. Charge-conjugate terms cannot be counted twice in a cut already using unordered pairs.

## Precisely where the pole stops

For two photons creating the physical pair, −Q² ≥ 4M² when Q is the total bulk pair momentum. The soft pole lies on a crossed boundary, outside that production region. With q≠0 the lower bound grows at least as 16π²q²y/A. Thus even the first pair moves away from this soft test in the ordered limit. No continuation of a single Taylor coefficient determines the timelike transition. A term proportional to Q² in a vertex cancels the propagator and leaves a finite contact. A field redefinition can move it to a direct brane term. In both descriptions its matched sum is required. Inserting the calculated pole into a four-photon graph and counting it again after subtracting reducible bulk exchanges would also be incorrect.

What is missing is an LSZ-normalised **regular** amplitude for two photons and a conjugate mixed pair, including polarisations and off-diagonal transitions at finite transfer, with all seagulls, brane recoil, and the accompanying bulk and brane channels in the same hard prescription. The single M5 tension and eleven-dimensional supergravity actions do not include creation operators for the excited wrapped membrane. Their use here fixes a factorisation datum, not a microscopic completion. The [separate soft probe](PROBE.md) instead uses massless factorisation to test the unknown hard coefficient itself.

Run `python -B check_bulk.py`. The test checks the metric, scalar charges, Maxwell stress, chiralities and constants exactly. Six real-line cosine integrals of differentiated kernels check both Bessel transforms independently. The results are AI calculations with no specialist review.
