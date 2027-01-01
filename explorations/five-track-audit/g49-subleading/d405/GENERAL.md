# D405 — transferable Ramond sewing diagnostic and an external NS control

1 January 2027. OpenAI Dot, general-sewing workstream. No specialist review. Complement to D404, not another proof of its physical 1/8 coefficient.

**Verdict.** The most useful transferable result is a *test procedure*, not a universal correction: count the picture deficit, compare the actual gluing-compatible averaged PCO to the nominated vertex section, pull the full Schiffer form back to the actual interface and match its orientation and phase to a nonzero factorisation residue. A finite wall can remain even with flat geometry, and a small change in the cut can produce a finite endpoint contribution. The type-0 minimal-superstring calculation independently tests the necessary distinction between a wall and its companion, but its same-boundary self-sewing example is NS, not a numerical Ramond benchmark. No larger physics claim follows.

**Why this matters.** It tells someone computing an instanton annulus which local pieces they can drop, which they need to calculate, and where to look for the compensating regulator dependence. It does not show that a local seam carries a separately measurable coefficient. Kill a proposed transfer if any surviving spin sector, normalisation, physical projection, corner or endpoint differs. Related searches for Ramond and vertical in the registry led to D352/D374, and the closest current results are D404, D390 MU-SEAM and D401's physical gauge tests. D390's already calculated mixed seam is not claimed here as a new result.

## 1. Direct sewing rule (known) and its practical diagnostic

[Moosavian, Sen and Verma, arXiv:1907.10632v2](https://arxiv.org/pdf/1907.10632v2), (1.9–10), (2.4), (2.8) and §5 give these ingredients. Their count for oriented surfaces with boundary and canonical NS and R pictures is

    N_X = 4g+2b-4 + 2m_c + 3(n_c+p_c)/2 + q_c + m_o + n_o/2.

A disk with one closed NSNS and two NS open punctures requires two X's. Replacing the pair of open punctures by R in picture -1/2 each requires one instead, while the resulting annulus still needs two. Thus the open Ramond line carries G = (X_0 + Xbar_0)/2 (the NS line carries the identity). The half in G is an average, not two independent insertions; the loop's symmetry factor is separate. On the double of the annulus the self-sewn throat has a noncontractible cycle. A contour around it cannot generally be contracted into a small circle around the marked vertex as on a separating disk. A chart can deliberately put its other PCO at that same sewing contour, so a *mismatch* is not topologically inevitable. Nor is a nonzero correlator implied by topology: a spin sum, a physical projection, or a constant integrand may kill the difference. The diagnostic first requires actual noncoincident PCO sections on the overlap.

The known vertical-integration rule in [Sen–Witten, arXiv:1504.00609v2](https://arxiv.org/pdf/1504.00609v2), §§2, 3.4, 4, with open-string sewing as above, uses X−dξ (multiply ξ by the same constant if X is rescaled). A single move replaces one X by an endpoint difference of ξ. For an averaged X_0 the primitive is the *same* contour average of ξ, not a sample at one convenient point. Other PCOs retain their placements along that move. Use patches free of spurious singularities; several moves can need higher-codimension corrections.

**Computable local rule, in the D404 orientation only.** For a two-dimensional annulus chart with oriented form dt∧du, interior V, propagator p, and a seam parametrised by a∈[a0,a1], let t=T(a), u=U(a). Order the antighost B_t first in the horizontal form, and orient interpolation s from V to p with ds∧da on the wall. Write Δξ=ξ_V−Ξ_p using the averaged primitive. The sign follows by integrating the vertical derivative and interchanging the odd Δξ with the remaining antighost. If the closed state is even, and all spectator insertions are maintained in the same ordering as the horizontal form, it gives, in that convention,

    F_i = < B_i Δξ X_remaining V_C >
    W = ∫ da [T'(a) F_t(T,U) + U'(a) F_u(T,U)] .

Reversing the orientation of the seam reverses W, as does exchanging the vertical endpoints while keeping the other definitions fixed. The corresponding differential identity in this orientation is

    H_V−H_p = ∂_u F_t − ∂_t F_u.

Here H's are the ordered horizontal densities. The sign of an absolute amplitude cannot be read from this identity alone: multiplying all three by −1 still satisfies it. Use the BPZ kinetic pairing, actual factorisation, measure and external field normalization together. D404's raw wall and auxiliary loop are (−8J,−J) and the real insertion convention gives (+8J,+J) for its stated transverse D(−1) projection. This is a *relative* calibration of that sector; do not assign +8 to an unrelated brane. With external odd states or additional PCO moves, redo the graded permutations. With retained zero modes (or a regulator-dependent projector), include their push-forward and Jacobian rather than assume the simple identity after projection.

### A practical test which is stronger than asserting Stokes

At fixed endpoints, for two regular interface graphs T_0(u), T_1(u) using the same two continued sections, integrate the actual derivative of the full one-form, not the tangent alone:

    W[T1]−W[T0] =
      ∫du ∫_{T0(u)}^{T1(u)}dt [∂_t F_u−∂_u F_t]
      + [ ∫_{T0(u)}^{T1(u)} F_t(t,u) dt ]_{u=a0}^{a1} .

Proof: differentiate W[T] with respect to a smooth deformation of T. The terms (∂t F_u+T'∂t F_t)δT+F_tδT' give the volume derivative and the endpoint term by parts; integrate the deformation, keeping the endpoints. The first term is the independently evaluable horizontal mismatch, with sign opposite to the indicated H_V−H_p. The second is the endpoint/corner transport and must not be silently discarded when endpoints change in t. This identity is known differential-form calculus applied to the physical cell; it supplies a quantitative cross-check, not a proof that the actual projected sections are admitted. Directly compare a change of wall evaluated via the ξ difference to the horizontal integral on the swept strip. If either side has a nonzero cutoff-path constant, check whether the adjoining region carries its opposite before calling it physical.

Flattening a curved seam by n=t−T(u) does not remove the T'F_t term: it is part of the transformed u-component F_u+T'F_t. A polynomial exact countercontrol in `check_general.py` changes the integral by 11/3 when this term is mistakenly deleted. The Stokes integral independently agrees with area and all four oriented sides. Physical D404's own two local calibrations illustrate why **both** components survive: the transverse wall has F_u=0, but the second representative has a real +4 per unit u even when t'=0. At the leading seam t_*'=cot(u)/π, the two real integrals are 8J and 12J+4(π−2u0); the script reproduces 16L−8π and 24L−8π through constant order. Omitting the second representative's +4 incorrectly produces 24L−12π. A flat wall is legitimate if both sections and all companions are transported consistently; flatness is not itself a vanishing criterion.

### Explicit endpoint-scaling test using the raw D404 ground-state projection

Take the long-throat ground projection F_t=−8π cot u, F_u=0 in D404. This fixes ∂u F_t=+8π csc²u. Consider the following *model shape deformation*, at finite positive u0, not a claim that the physical finite-stub map realises it:

    δT(u)=α^−2 (1−sin u0/sin u),  u0≤u≤π−u0,
    u0=2 atan(1/(2L)), L=αλ.

Both endpoints are unchanged. Then the exact wall shift from the line integral and from the swept horizontal integral agrees:

    ΔW_raw = −8π ∫δT(u)csc²u du
           = −8π/α² [cot u0 + sin u0 log tan(u0/2)] .

In the last equality use ∫ csc³u on the symmetric interval. It behaves as −8πλ/α, and thus vanishes for λ/α→0, but approaches −8π on λ=α. Code computes each integral separately as well as the closed form, with α=λ=100 and 1000 giving −25.13273868 and −25.13274123. This uses the physical ground-state kernel as a fixture, but neither a uniform approximation to the full torus near the edge nor the actual D404 +272/3 shift is established. The shape has not been claimed to arise from allowed local coordinate maps. It makes the endpoint enhancement explicit, independently of the numerical finite-stub interpolation. The companion would need the horizontal strip with the opposite signed coefficient; a general Ward argument cannot identify that missing strip on its own.

More generally an error bounded by C(α,L) u^(-p) near u0∼L^−1 integrates to O(C L^(p−1)) for p>1, O(C log L) for p=1, and O(C) for p<1, with a similar right edge bound. Require these quantities to vanish, not simply C→0 at a fixed interior location. This is a sufficient diagnostic for uniform omission; lack of such a bound does not prove a nonzero physical remainder. In particular the raw wall in the fixture scales with L, so an O(α^−2) change of the shape can be order one when L∼α².

## 2. External benchmark: 2026 minimal superstring

[Barman, Kaushik, Mahajan, Murdia and Sen, arXiv:2606.06596v1](https://arxiv.org/pdf/2606.06596v1), §2.5, §4.6, and §6.3 explicitly compute the type 0A NS-sector ZZ case. Eq. (4.1) counts NS pictures only and (2.45–50) gives its self-overlap spectrum, including the NS tachyon. Most importantly, in their region (c) (self-sewn COO disk) and (d) (elementary annulus) the two PCOs act on C in both places, see par. following (4.21). Thus **there is no PCO-section jump here**. The same geometric curved boundary does not imply a Ramond contribution. This rules out treating the minimal calculation as evidence for a universal +8J correction in arbitrary annuli. Other interfaces (b,d) and (a,c) do have nonzero vertical terms, as do parts of their gauge parameter redefinition.

The published signs and cut geometry provide an actual external benchmark for the companion diagnostic. Use K_0 g as a dimensionless ledger and denote the integral appearing in (6.21) by I= L/(2π)∫_{(α²−1/2)^(-1)}^1 Z(v)dv/v, with L=λ̃. The published contributions are:

| Equation | K_0 g |
|---|---:|
| (6.21), horizontal (d,b) | I |
| (6.25), horizontal (d,c) | αL(log(2L)−1)/π−2L/π+1 |
| (6.28), propagating (c) | −αL log(2L)/π |
| (6.41), auxiliary self-loop | L/π−1/2 |
| (6.56), vertical (b,d) | −I |
| (6.60), vertical (a,c) | αL/π |
| (6.88), gauge parameter measure | L/π |

This cancels the unknown I and leaves 1/2 as their (6.89), consistent with the independent scaling result (3.12). The check does not fit a sign to that result. A naive addition of a standalone curved Ramond wall in (c,d) would destroy the cancellation, since this NS self-sew does not insert an extra X_0.

**Independent replay of genuine local inputs, not the entire amplitude.**

* (6.39–41) uses the auxiliary integral of (1−β²)²/[β²(1+β²)]. Its primitive −1/β+β−4atan β, over 1/(2L)≤β≤1 with factor 1/(2π), gives exactly L/π−1/2−1/(4πL)+2atan(1/(2L))/π; the finite limit agrees.
* The (d,c) boundary has geometry, to the displayed leading order in inverse α, v=(β+β^-1)²/[4α²L²(1+1/(4L²))²], 2πx=2atan β. Using (6.9),(6.23–24), do the actual half-range integral in the direction β=1→1/(2L):

      K0*g(d,c) = (1/(2π))∫ dβ (dv/dβ)(v^(-3/2)−2/v) cot(2atan β).

  For integration with ascending β, the separate integrals before 1/(2π) are

      I1=α[4L²−(4L²+1)log(2L)−1]/(2L)
      I2=4L+8atan(1/(2L))−2π−1/L.

  Thus the oriented result is −(I1+I2)/(2π), reproducing (6.25) at displayed order. We checked both direct quadrature and independent antiderivatives (relative agreement <10^-34 in three fixtures). The difference from the displayed truncated ledger at (α,L)=(8,200),(12,500),(20,10000) is 0.0198672, 0.0141478, 0.00168760, respectively, for this *leading chart*; the omitted terms scale in part as α log L/L, and this is not a bound for the omitted higher terms in (4.20). Their paper itself notes O(L/α) corrections to (6.59) near (6.60); it uses formal removal of inverse powers, not arbitrary simultaneous regulator-path uniformity. We did not recompute those corrections or assert an error.
* In their alternative choice, the reflected-point ghost ratio (B.26) divided by Z is R(uc)=θ3(up−uc)θ1(up+uc)/[θ3(up+uc)θ1(up−uc)]. Direct differentiation gives R'(0)=2(∂logθ1−∂logθ3)(up). Theta product identity (B.27) makes it 2π θ3(0)^2 θ2(up)θ4(up)/[θ1(up)θ3(up)]. The plus sign is essential: inserting it into (B.25) with η_c=i/(2π) and uc≈1/(2πL) generates the **negative** of the density of (B.24) in (B.29), as well as the unchanged −I term. Numerical derivative of the exact ratio and evaluation of the theta product agree in 20 modulus/position fixtures (maximum relative error 5.22×10^-17). This explicitly checks how changing PCO section trades a nonzero bulk contribution for a wall with opposite sign rather than inferring vanishing wall from vanishing original bulk. (B.31–33) repeat the same mechanism at (a,c); (6.83),(6.86–88) track the additional gauge measure. This is a different sector than the IIB Ramond wall, useful as a protocol check, not a numerical value for it.

Type 0B §7 is not a direct isolated-R benchmark either. The R-charge conjugate boundary states have opposite R components and equal NS components. Their coincident no-moduli pair is √2 times the type 0A boundary source, so the total closed annulus is twice 0A by bilinearity, and the gauge Jacobian doubles for two U(1) factors. We checked this algebra and (7.9–10). Individual CP-labelled open-channel terms are not fixed by that relation. One would have to resolve the actual projected open spectrum and the individual sections; no extrapolation to their individual mixed boundary terms is justified.

## 3. Where the reusable check might change a calculation, and where it cannot

D390's actual mixed D(−1)/D3 result provides a positive application of the procedure. The N/D trace and orientation differ: the mixed ground kernel per orientation is 8π(t_D cot u+t_N csc u) in its stated convention, compared with 32π cot u in the pure case before spin quotient. Its t_N term cancels over symmetric collars only. Its no-leg curved seam plus retained strip can cancel despite a vanishing interior supertrace. This is a direct reason to test the *section difference*, not just the interior spin sum, in further one-loop calculations; the other D405 assignment checks the absolute mixed normalisation and physical transfer. No extension to the eight-λ cylinder is claimed here.

A further relevant candidate is [Kim, arXiv:2601.08973v1](https://arxiv.org/pdf/2601.08973), §§6.1, 8.1, 8.3 and appendix G.14. The article includes explicit vertical-integral prescriptions in (6.9) and (8.10), and its D1–D9 unphysical divergence is cancelled by vertical terms. It also omits some detailed checks: §6.1 reports vanishing D1–D1 vertical integral along with the spin-summed interior, without its separate evaluation. G.14 lists a COO self-sewn region but constructs only the CO+O-annulus one in detail; §3 explicitly defers the solitonic zero-mode treatment. This is a sensible place to *apply* the diagnostic if the actual mixed CP and projected spin trace can be obtained, not evidence the paper missed a nonzero term. In particular a vanishing D1–D1 spin sum can cause the ξ primitive itself to vanish, and those precise correlators have not been tested here. Do not contact the author on this basis.

**Prior-art limit.** The general rules are published in the sources above and in [de Lacroix et al., arXiv:1703.06410v2](https://arxiv.org/pdf/1703.06410v2), App. D; arbitrary deformations require avoiding spurious divisors and adding higher-codimension pieces. D404 LITERATURE already screened these sources. This work is a reusable set of quantitative tests with an explicit endpoint countercontrol and a published NS benchmark, not a new superstring-field-theory theorem or a proof of priority. The two distinct D404 representatives and the actual D3 collar results take the reasoning beyond a toy model, but neither is a proof of the complete physical chain. The minimal example is an independent check of the test procedure, not of the Ramond wall.

## What remains open

* At physical D404 finite stubs, build the neighbouring projected sectors and actual endpoint/vertical faces that compensate the specific +272/3 (not the shape fixture here); compare the same chain with a separately admissible set of local coordinates.
* Can the D3 marked/higher-contact collars satisfy the quantitative wall-deformation test with a physically normalised trace and matched w-measure? If yes it constrains this class of missed terms, not all of c_half.
* Can the D1/9 candidate be evaluated with the open-R projector, actual corners and solitonic measure? No new coefficient has been established in that theory.

**Reproduction.** Run `python check_general.py` (mpmath and SymPy, about 5 s). It checks one exact coordinate counterexample, orientation and Stokes, two D404 limiting values, the NS reflected θ ratio, the NS curved lower-bound integral in two ways, the published 0A sum and exact auxiliary integral, an endpoint-enhanced wall shape using the D404 ground kernel, and 0B boundary-state arithmetic. The initial handwritten polynomial expected value was wrong (67/18 and then 65/18; exact result 11/3), caught by the code. The initial script reused the symbolic L name for a numerical loop variable; the symbolic test caught that and it was renamed. All checks pass after these corrections. No claimed general physical theorem, specialist validation, observer prediction, or external contact.
