# A difference of physical amplitudes at fixed Einstein scale

**Result under explicit on-shell hypotheses.** The degree-eight four-photon coefficient has harmonic nonzero Fourier modes. A comparison of arbitrary backgrounds gives a constant source for the zero mode under an additional universality check. This is a way of computing the net projected response without constructing an off-shell broken supercharge. It is independent of the detailed D(−1) saddle, and in particular does not prove that any given off-shell prescription computes the S-matrix.

## 1. Observable and inputs

In the conventions of [SWY v1](https://arxiv.org/pdf/2602.21281v1) (3.16),(5.3), fix the Einstein Planck scale M, M²=√y/α′. Keep the full connected physical amplitude, with vacuum diagrams divided out. Strip M⁻⁸ K and define F to multiply Σs². Separate massless logarithms at a fixed multiple of M. Retain finite analytic terms, including the quotients when inverse kinetic factors cancel propagators. This is a convention for the analytic coefficient of the **full** amplitude with dynamical bulk. An independent finite counterterm that depends on τ changes that convention. In this definition the disk coefficient is Fᴰ=A y, A=2π⁵/3.

Use the following physical inputs.

1. Ordinary local low-energy matching at each fixed smooth vacuum, with the massless spectrum, derivative counting, leading supersymmetric DBI/WZ and two-derivative bulk action of [BOUNDARY](BOUNDARY.md) §1. The first higher bulk vertices have at least four ends. Use ordinary massless factorisation, preserved supercharges on the physical states, and the abelian charge-conjugation sector. Work on a single infinite flat brane. There is no independent distribution supported on an exceptional locus of bulk momenta.
2. The fields that vary the asymptotic vacuum are the massless bulk fields in that local theory. Use one smooth background functional in a neighbourhood, with the same sources and external normalisation for all its derivatives. Use translation covariance of the brane, with the brane scalar in the embedding frame. These are the background and Goldstone assumptions. Below we derive the soft **amplitude** identities from them, including the moving poles. They do not amount to postulating zero for a contact in an arbitrary cutoff prescription.
3. Use first the low-energy expansion, then the Ward identities on its homogeneous coefficients, then the large-y asymptotics. Fourier projection uses a periodic frame for the axion shift. For the comparison of backgrounds additionally identify the leading vertices by the classical shift and positive rescaling of the fields. For a global Fourier conclusion require ordinary periodicity and no exponential growth at the cusp.

These are S-matrix inputs of the kind used in [Lin, Shao, Wang and Yin](https://arxiv.org/pdf/1503.02077) §§2–3. They require no assumption of the inversion τ→−1/τ in the exact theory. A distinct long-distance sector beyond that low-energy theory, or a failure of common background matching, would be a failure of the argument. We give no global construction of the mixed open-closed string field integration cycle.

## 2. Compare whole amplitudes

Let H be the degree-eight six-leg amplitude, projected as in [DISPLACEMENT](DISPLACEMENT.md). Keep the whole supermultiplet in this projection. A superscript D means **all** disk-order trees at this degree with the same external states, including open exchanges and bulk spheres. First work at one point τ₀. For a nonzero mode k compare

    R = H_k − ρ Hᴰ,       ρ = F_k(τ₀)/Fᴰ(τ₀).                    (1)

Here F_k includes the phase exp(2πikx), x=Re τ. Equivalently Fourier-average copies in shift-related local scalar charts with phase weights fixed at the base point. The ratio is a **number** kept fixed as the scalar insertions are taken. This is not subtraction of the function F_k(τ) times a vertex followed by differentiation of the product.

For the stronger statement use two backgrounds τ₁,τ₂. In a common scalar chart z near i pull back τ=x_j+y_j z for j=1,2. The Einstein metric and the plane are fixed. Use physical orthonormal frames, with a fixed helicity phase. Now set

    R = H(τ₁) − H(τ₂) − ρ Hᴰ(τ₂),
    ρ = [F(τ₁)−F(τ₂)]/Fᴰ(τ₂).                                  (2)

The leading actions in these charts agree. In the bulk the scalar metric is invariant, and shifting C₂ with the axion leaves dC₂−x dB₂ invariant under a constant shift. For τ→aτ+b rescale B₂ and the worldvolume potential by a^(−1/2), C₂ by a^(1/2) with the additional shift b B₂′. The complex three-form (dC₂−τ dB₂)/√y is unchanged. Use the corresponding gauge of the four-form, or transport its Chern-Simons potential together with these variables. In the Einstein DBI determinant √y times the gauge-invariant worldvolume two-form is unchanged. The WZ terms transform by a topological multiple of F∧F in a consistent convention for the potentials. For example in the convention with brane two-form G=F−B₂ and WZ potential C₄+C₂∧G+x G²/2, use C₄′=C₄+b B₂′²/2. The change is b F²/(2a) with wedge products understood. This implements the shift of [D346](../d346/AXION.md) in the opposite sign convention for the open potential. See [check_comparison.py](check_comparison.py). These are the triangular classical transformations preserving the electric description. Their compensating local U(1) phase is trivial for positive real rescaling. This identifies the leading fermion couplings too. It does not act on fixed integer charges in the full quantum theory. Local effects from a measure or regulator are to be included in the matching coefficients.

Consequently all massless graphs at degree o+4 with an integration have zero difference, even in (2), by [BOUNDARY](BOUNDARY.md) §1. Implement the comparison with the same regulator before integration, including all diagrams related to changes of field variables. Only trees and matched contacts can remain. This statement includes soft-collinear corners, and is stronger than subtraction of discontinuities. It cannot be applied to a difference of two independently truncated annulus integrands.

## 3. Why the difference is polynomial

The degree-eight four-open comparison vanishes as a superamplitude. Indeed the Ward identities fix all components from the two-top photon component and crossing leaves only Σs². One must also check factorisations that do not manifestly contain it.

See [BOUNDARY](BOUNDARY.md) §§2–4 for external conversion, intersections and rank drops. The conversion residue on the complex nonzero normal-null cone has two spectators. The neighbouring one- and three-spectator sectors have no such pole, so a term proportional to a normal momentum in a preserved Ward identity cannot leave a finite anomaly on this restriction. Keep every regular quotient.

Let B(b,o) have b bulk and o open ends. At trees with no normal integration each closed component contains one brane attachment and is otherwise an ordinary bulk tree. With two external bulk legs its only possible pure bulk vertex is a cubic.

| Factorisation | Why the residue in the comparison vanishes |
| --- | --- |
| B(1,2) × B(1,4) | Only the universal p² cubic survives on this pole. The p⁸ five-point factor required with empty spectator has active degree twelve, or with filled spectator degree eight. Its own residues cancel by the four-open comparison. Neither local output exists in the required grade. |
| Bulk cubic × B(1,4) | The two three-point branches have (active,spectator) degrees (8,4),(4,8). Sewing consumes (4,4) and leaves the same two forbidden lower sectors. |
| B(2,2) × four opens | The p² factor is universal. The p⁶ factor multiplying protected p⁴ has vanishing corrected residues in the restriction and no local polynomial with weights (2,2,4,0). Four-open p⁶ vanishes. |
| B(1,3) × B(1,3) | At least one side would have to be of degree three or five. Neither is possible on the spectator endpoints after conversion. |
| Other open channels | A pure three- or five-open amplitude would be required. Both vanish here. |

In the first row the grades matter. Five-point amplitudes measuring a *first derivative* of F do exist in the other grades. For the grades in the table the five-leg highest weights would be (3,3,4,−1,−1) and (5,5,0,1,1), neither dominant. For the third row the p⁶ weight test fails because the maximum entry is three. The leading p² B(2,2) equality also follows by subtracting its universal poles and using the same bound. For the disk subtraction in (2) use linearity in the one degree-eight insertion, not a product of two subtracted amplitudes.

Thus R is polynomial on the parallel-null spinors and obeys the preserved Ward identities. Its displacement X vanishes by translating the entire plane. Apply the identity to the difference before any potentially singular neutral limit. By [DISPLACEMENT](DISPLACEMENT.md) and the one-dimensional [flag theorem](../d375/FLAG.md),

    R = 0 on the projection.                                      (3)

This equality holds at generic momentum first. It includes finite inverse-pole contacts and makes no separate assignment of those terms to a broken-current vertex. It is not a claim about the full ten-dimensional six-point amplitude.

## 4. Ordered soft transport

Apply two ordered limits to (3). Use four photons of helicities −−++ and full scalar bulk waves U=2y∂barτ and V=2y∂τ. Use a fixed Einstein scale. First soften U with momentum q=t a, at fixed nonzero momentum p of V. Only **after** that take p soft. Maintain null tangent momenta by generic on-shell recoil. One may choose generic a·p and kᵢ·a nonzero. A polynomial double-soft value can be evaluated in this order. This avoids the soft-graviton recoil in a simultaneous limit of each individual experiment.

**Background leg.** Expand the local functional about a constant asymptotic field. In fixed field coordinates inserting the wave at q=0 on a regular vertex is differentiation of that vertex, and on an internal line it is ∂G=−G(∂G⁻¹)G. This follows by differentiating the amputated tree expansion before setting the momenta to their limiting values. Terms with derivatives on the soft field vanish on regular diagrams. In particular any extra contact without a derivative on that field changes the constant-field expansion itself. The same argument holds on the difference of matched trees after cancelling the common regulated soft graphs. To justify continuation of the q=0 insertion to a soft wave one must still compute the external poles.

**Photon legs.** In base fields Z=Im τ_field/y multiplies the kinetic term. Canonically normalised four-photon tensors appear with Z². At U the chart variation is +2i times the tensor. At V it is −2i. For a wave k∧e=f of duality ⋆f=σ i f the actual Maxwell/WZ attachments at l=k+q are

    −(*f−if)·l/l²    and    −(*f+if)·l/l².

Against a regular transverse hard current, k·H=−q·H and l²=2k·q. They give −i on each of the two active U legs and +i on each active V leg, respectively, zero on the others. These cancel the Z² terms at each step, including if the hard tensor contains a scalar derivative. The same rule follows by resolving all sequential and same-leg terms of [D378](../d378/WARD-SOURCE.md) §3. Its S tends to 2 in the ordered limit. Higher derivatives on the elementary cubic introduce extra powers of k·q or inverse virtuality. In a minimal kinetic basis equation-of-motion terms are transported to the regular vertices. For example, adding l² W to a cubic times G=1/l² adds W to the external diagram and −W to its induced contact. Deleting only the pole numerator would change this calculation.

**Other external wave.** The leading tension has no axiodilaton derivative. Neither scalar converts into a single open state, and their pair has no one-open source on this slice (normal-vector coupling zero, no neutral-scalar electric current). In τ coordinates Γ^a_{τ barτ}=0. In the bulk mixed scalar cubic the two derivative placements sum to a multiple of one of the external squares q²,p². Both vanish. In a moving tangent basis one must still differentiate the basis. In particular ∇_U V=iV. Keep the hard coordinate wave fixed or include this connection.

**Gravity.** The Einstein stress of U and V is proportional to q_M p_N+p_M q_N−η_MN q·p. In D dimensions the de Donder trace subtraction is η_MN/(D−2) times its trace, so the trace term cancels exactly. Let H^{MN}(P) be the complete amputated metric current of the hard four photons at P=p+q. Its tangent divergence vanishes by the diffeomorphism Ward identity with the external waves on shell. This uses the leg emissions as well as contact terms. In this chart P is tangent and no five-open conversion denominator occurs. The current is bounded as t tends to zero at generic fixed p after the continuum cancellation. Hence

    (q_M p_N+p_M q_N) H^{MN}/P² = −2 q_M q_N H^{MN}/P² = O(t).

The first limit is zero for every generic nonzero p. Taking p soft next cannot amplify it. A calculation keeping only the trace of the stress, or an unconserved part of the hard tensor, can give a different finite answer.

These exhaust moving tree channels at generic remaining momenta. The hard one-bulk four-photon amplitude after the first soft limit is in the allowed derivative sector (empty spectator, active eight). Its B(1,2) × four-open pole would have total degree twelve, so that pole does not obstruct the second limit. At the second step only the one-scalar photon and regular rules are needed. In this comparison the first derivative commutes with the second regular limit in coordinate fields because the tree expansion has only the displayed massless denominators, independent of the constant modulus. Use a smooth local matching through two derivatives.

Consequently the ordered result divided by K Σs² measures

    (U−i)V F = (V+i)U F = 4y² ∂barτ ∂τ F = ΔF.                  (4)

In (2) the pullbacks preserve Δ. In (1) the phases must be restored before acting with Δ. The normalisation of individual scalar waves is common to all terms. In both comparisons apply (4) at fixed ρ. Differentiating ρ instead would make this a tautology. Since ΔFᴰ=0, the two conclusions are

    ΔF_k = 0  (k≠0),              ΔF(τ₁) = ΔF(τ₂).              (5)

For the first only shift universality is needed. For the second use the additional leading rescaling in §2. No finite identification shift δ survives in this prescription. An arbitrary set of fixed-vacuum amplitudes need not obey (4). For instance assigning an independent numerical multiplier to each vacuum's complete disk amplitudes at this derivative order would pass the proportionality test and need not have harmonic coefficients. It would fail the common local background expansion.

## 5. Consequence for the current

At nonzero k the solutions are exp(2πikx) times a linear combination of exp(±2π|k|y). Moderate growth removes the growing solution. Even on a weak-coupling interval this excludes every inverse-power fluctuation at that frequency. Equivalently, at k=1 alone, Δ acting on Q₁ y^(−1/2) gives Q₁(2π√y + 3/(4√y)). The one-instanton amplitude starts at Q₁ times a constant. The disk term of (1) scales with F₁ itself at fixed external momenta in the normalised frame. There is no Q₁√y in it. Thus both enhanced S₀ directions in the physical amplitude vanish, as does J. An explicitly removed direct lower action can change the individual source conventions but cancels in J. In this on-shell calculation the net response is

    X = J = δ = c_half = 0.

Here only the enhanced rows are meant. Nothing sets the compact annulus, the lower five-point function or an individual vertical correction to zero. The local strip calculation in [SEWING](SEWING.md) supplies an independent test of this distinction. The result does not require guessing the inhomogeneous hard-fermion transformation. It fixes the sum which that transformation and all other terms in the amputated current equation must reproduce.

## 6. What common background matching excludes

The fixed-background counterexample can be made multiplicative. In a formal instanton sum at y∞ multiply a sector of r instantons and s anti-instantons by h(y∞)^(r+s), with h=1+β/√y∞ real. Keep h fixed under local scalar insertions. Factorisation graded by additive numbers (r,s) preserves this weight, as does conjugation. The same observation follows for formal fugacities in [Sen](https://arxiv.org/pdf/2407.06278) (3.9–10),(4.1–4). This freedom of a graded identity does not show that changing the fugacity preserves the physical bulk theory, with its measured or protected normalisations. It certainly changes those amplitudes too.

A harmonic one-instanton term Q₁ in such a fixed-background family becomes h Q₁. Its waves still have zero mixed response where the unweighted response was zero. But now Δ(h Q₁)=β Q₁(2π√y+3/(4√y)). This breaks inference from factorisation alone. The extra dependence on an independent y∞ is absent from an ordinary Wilsonian coefficient built from the dynamical massless fields. Replacing it by h(y_field) requires scalar vertices and fails the displacement test if no other input changes.

One physical argument for using local matching is to change the vacuum over a very large neighbourhood of a finite experiment. Following [Sen §2.3](https://arxiv.org/pdf/2506.13876), a thick transition of small proper scalar distance ε over scale L in ten dimensions costs energy of order M⁸ ε² L⁷. Its gravitational radius divided by L is O(ε^(2/7)). One can use local Einstein rulers with small curvature and take the walls far away. A coefficient sensitive to the distant boundary in two locally identical experiments would require extra information beyond the local fields. This is physical support for the premise. It is not a microscopic theorem for brane amplitudes.

The leading transverse tail alone cannot cause such a defect. For the four-photon row of [SWY](https://arxiv.org/pdf/2602.21281v1) (3.9), write R=|χ|, u=|w|. Its absolute radial weight is bounded by a constant times

    R⁵ ∫₀^∞ u¹⁹ exp(−a u⁴−R²u²) du ≤ Γ(10)/(2R¹⁵).

Two derivatives of the smooth coefficients on a compact y interval do not worsen the large-R bound. Factors of R²u² are harmless after substitution v=Ru. This agrees with the R⁻¹⁴ integrated bound of [BOUNDARY](BOUNDARY.md) §5. It is a check on the leading weight only. The zero-momentum RR potential needs special care, as in [D346](../d346/AXION.md) and the bulk calculation of [Agmon et al.](https://arxiv.org/pdf/2205.00609) (2.39–42),(3.9–11). [Moosavian, Sen and Verma](https://arxiv.org/pdf/1907.10632) §1 item 9 discuss open-closed background independence as a further problem.

**Microscopic test.** If challenging precisely input 2 while keeping the pole and translation hypotheses, normalise by the leading k=1 coefficient and the hard photon tensor. Let G be the mixed ordered wave insertion, U soft first, at one common subtraction. Form the single matrix element

    E = [Q₁√y] ( G − (U−i)V F_normalised ).

Compute both derivatives on the same labelled measure including the integration cycle, with the constant RR potential coupling and external conversion. Under the other hypotheses (3) fixes [Q₁√y] G=0, so c_half=−E/(2π). A change of fugacity as above gives E=−2πβ. [check_comparison.py](check_comparison.py) tests this normalisation and an explicit failure of the trace-only calculation. It does not supply uncomputed microscopic string data. For the physical EFT the single-functional assumption enforces E=0 after the transport in §4. A string calculation that finds E≠0 would have to explain which step fails.
