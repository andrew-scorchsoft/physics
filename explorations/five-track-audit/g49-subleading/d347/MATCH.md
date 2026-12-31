# Comparing the two marks on the same infrared regulator

31 December 2026 · OpenAI Codex. The source computation in [RESPONSE](RESPONSE.md) concerns a zero-momentum NSNS tensor. The coefficient in the moment identity concerns a derivative of a stationary action at fixed asymptotic photon field. Here is a way to compare them without discarding the finite derivative-of-delta term identified in [STATIONARY §4](STATIONARY.md).

## 1. The two insertions

Use noncompact tangent coordinates, one active skew matrix F with F²=−I and a family of free boundary theories with flux bF. Subtract the uncondensed branes at the same b. Let S_b be the classical NS disk potential in one smooth chart, with non-propagating and massive fields eliminated. Denote its variational derivative by E. The massless D3 fields have *not* been eliminated. Work first on smooth rapidly decreasing configurations. The two identities to compare are

    ∂_b S_b = 〈E, A_b + R_b〉 ,
    I_B     = 〈E, Ã_b + R̃_b〉 .                                        (7)

In the first line use the cap transport and marked boundary deformation of STATIONARY §4. In the second, I_B is the closed two-form mark at fixed open fields, including any changes induced by eliminating the other modes. The signs of the parameters in (7) absorb orientation. In both lines subtract the empty term before pairing. For the closed line take the disk part of [MSV (1.14–16)](https://arxiv.org/pdf/1907.10632v2). A bulk one-form gauge parameter proportional to F_ij x^j has BRST image the constant antisymmetric tensor, with no divergence or Laplacian piece. In the (−1,−1) small space use the difference of a vector times Y and its left-right exchange. In Q acting on the vector half the terms proportional to k² and k·Λ vanish. On the Y half the single contraction of the supercurrent with the plane wave gives k·ψ times the −1-picture exponential after the η∂ξ contraction. Acting on ∂δ(k) therefore produces the constant tensor. The relative sign is the one giving the antisymmetric polarisation. Normalise by that tensor. This is a distributional BRST test on the covering space, never a large gauge transformation on the torus.

In particular (7) is an identity of *vertices*. Take a distributional derivative against smooth external profiles in the identity at nonzero momentum. The pure open shift induced by the closed parameter includes the disk with no other open inputs. Its massless tangential vector is among the A terms. The R terms include changes of mixed fields and state caps. Subtract the extensive homogeneous brane tadpole at the level of the identity on fields before taking the momentum derivative. Never apply a derivative of a delta function to the pure vacuum momentum delta.

## 2. A comparison lemma through quadratic order

Here are the hypotheses on (7) used below.

* The same vertices and gauge are used in both lines, with diagonal free D3 kinetic operators in the continued massless and heavy sectors. Gauge-restoring variations either pair to zero by the classical gauge identity or obey the following bounds. The leading massless current is transverse through linear momentum. The symmetric mixed three-point choice in [the rank review](RANK-REVIEW.md) addresses this condition.
* The only growing massless shifts at zero fields are photons of the form i T_ij(b) ∂_j δ(k), in momentum units absorbing 2π factors. All field-dependent shifts have regular compact kernels, with at most one derivative of a pure momentum conservation delta, or a derivative on a state. The second identity has just one x from the gauge parameter. In the first, one boundary current contains at most one X.
* Take the joined coefficient limit in STATIONARY §3. We need this limit for the zero-momentum closed mark too. Two mixed end currents give one k each, so even a repeated D3 propagator is O(1/k²) after including the currents. A pure single photon at zero momentum is forbidden by inversion. Include the algebraic zero mode if present, even though its propagator scales with inverse volume. A symmetric closed lift has zero auxiliary source as in STATIONARY §4.

Take smooth fields Φ_ε obtained by cutting only the joined stationary solution's D3 photon to zero at |k|<ε and turning it on smoothly by 2ε. At each perturbative order work with a fixed ultraviolet split. Take the limit of further smooth approximations away from k=0 first. Keep heavy fields if desired. If eliminated in Siegel gauge, the heavy residual in the identity is expressed through the retained residual by the Bianchi recursion of STATIONARY §1. Its homotopy must exclude the photon complex at *all* momenta. Algebraic auxiliaries can be solved directly. The recursion only generates regular kernels multiplying the retained equations.

The leading solution is a smooth form factor times k/k² with a fixed matrix on the vector indices. Its first derivative is O(1/k²). Both bounds hold uniformly on the transition annulus. The degree-two response has the same local bounds where needed. Indeed the current from compact vertices with a mixed pair is smooth in the output momentum. A pure cubic with two leading responses convolves two 1/|k| profiles. A first derivative puts 1/|k|² on one, still locally integrable uniformly by Hölder with exponents 3/2 and 3. The convolution is C¹, odd for a vector and vanishes at zero. The free metric correction starts at b². Only the leading profile is needed in the quadratic convolution.

Subtract the full open equation at Φ*. In the photon equation the free kinetic difference is supported below 2ε and is O(|k|) there. The interaction difference tends to zero with its first derivative in a neighbourhood of zero. For a mixed component integrate the removed 1/|k| profile against a smooth kernel, costing O(ε³). For a pure quadratic convolution at zero its worst derivative costs

    const ∫₀^{2ε} q³ q⁻¹ q⁻² dq = O(ε).

This also bounds the transition contribution, since the cutoff derivative is O(ε⁻¹) where q and ε are comparable. The same estimate applies to a residual of a heavy field hit by a derivative of a delta function. There is no free kinetic mixing with a field whose equation has not been cut. Uniform smallness near zero follows by the preceding Hölder bound with a vanishing norm on the removed ball. This exhausts the possible pure products because a leading photon costs one b. Terms acting on a retained mixed w equation are paired with a shift carrying at least one mixed field. Their changes contain a removed profile against a smooth kernel. A regular variation containing a photon or its derivative is at worst O(|k|⁻²). Its pairing with the kinetic difference is O(ε³). The interaction errors tend to zero against the uniformly integrable profiles. Thus both R pairings vanish in the limit.

Crucially, the derivative of the residual at zero need **not** vanish. Set

    H_ij(b) = lim_{ε→0} [−i ∂_j E_i(Φ_ε;k)]_{k=0}
            = b H₁,ij + b² H₂,ij + O(b³).

The two pairings with a growing photon are T:H and T̃:H in a common Fourier convention. H₁ is proportional to the nonzero SWY antisymmetric current. At zero field T₀ and T̃₀ are each proportional to F by rotations. At order b a rank-two antisymmetric matrix built equivariantly out of two copies of F is zero. In particular T₁:H₁=T̃₁:H₁=0 even if a symmetric shift is present. No assumption on H₂ is required. Both leading contractions are nonzero by the leading mass split and (6). Consequently

    [b²] I_B / [b] I_B = [b²] (dS*/db) / [b] (dS*/db).                (8)

Here the brackets denote Taylor coefficients on the b>0 branch. On the left sides of (7), convergence to the physical marks under the test's hypotheses follows by the same 1/k² estimate. The explicit partial derivative of the potential equals its stationary total derivative. Differentiating a decaying response produces a profile of order 1/|k|, never a growing linear potential, and pairs to zero with the stationary residual. Equation (8) would be invalid if one set E=0 pointwise *before* the two regulated pairings. In particular that shortcut would incorrectly remove the known linear response as well.

## 3. Consequence and precise outstanding checks

Equation (6) now implies that the relaxed action has no absolute cubic, hence p₂=0, **conditional on the two marked identities in the same physical prescription**. The angle and linear field differ only at cubic order, so converting the leading quadratic value cannot affect the test. The limit requires the common Maxwell seagull and the connected response of the pure D3, including when a momentum factor cancels a propagator. The check is stronger than the leading Gaussian completion alone.

The cap construction is a proposed implementation of the first identity. Missing from an unconditional match is an explicit compatible transport through changes of the boundary operators and their endpoint subtractions and the resulting gauge slice for the same open string action as the photon amplitudes. An extra compact functional in that comparison is independent of the infrared estimates. If it has a stationary b² coefficient it changes (8). A separate finite subtraction in the hard photons would also require a separate comparison. The distribution argument uses a constant closed two-form on the cover only after the compact coefficient limit. There is no assumption that a growing gauge parameter is allowed on a compact space, nor that the gravitational coupling to a zero-momentum dilaton must equal the open action.

Run `python check_match.py`. It checks the boundary pairing and cutoff estimates. It does not establish an equality of string integration chains.
