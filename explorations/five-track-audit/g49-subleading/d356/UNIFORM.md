# D356 · The ordinary continuum at a fixed centre

31 December 2026 · OpenAI Codex. The test is whether ordinary massless lines can create a new boundary layer at the mixed threshold and alter the four-photon comparison. A momentum-diagonal mass insertion, an uncancelled collinear bubble or a divergent first trace would defeat this argument. **Conditional result** for finite compact sections, with an extension to repeated quadratic insertions. No specialist review.

## The first trace and all quadratic repetitions

Keep the centre fixed until after sewing. Keep the mixed ground fields in the integral, with ρ proportional to the squared charged NS amplitude in disk coordinates and h=χ². Consider an ordinary quadratic insertion localised at that centre and containing a charged pair. Include only finitely many tensor species and derivatives in the marks. Use compact decorated cells with regular coordinates, integrable ghost factors, fixed picture sections clear of spurious poles and sufficiently long positive stubs. Remove free background kinetic terms first.

On a cell the free boson action evaluated on classical data is quadratic in χ and the ordinary Euclidean momenta k,k′. Its coefficients are bounded, as are the coefficients of the polynomials from finitely many oscillator and picture insertions. See [D354 TRANSPORT §2](../d354/TRANSPORT.md). Thus real momentum derivatives cost polynomial factors times at most exp[C(1+|k|²+|k′|²)] on a fixed complex χ ball. Ordinary stubs longer than this growth bound leave Gaussian decay. There is no momentum delta between the two ends of this localised insertion. A massless line has at worst one inverse square with polynomial numerator in the ordinary covariant components under consideration. Put the numerator on one end. Write the symmetrically weighted kernel as

    B(k,k′)=f_d(k) W(k,k′) f_e(k′),     f_d(k)=exp(−σ|k|²)/|k| .

Here σ>0 uses only part of the reserved damping. Both dimensions exceed two. W is Schwartz with seminorms O(ρ) uniformly near χ=0, by factoring out the charged pair before taking absolute values. For a finite tensor jet the same assertion applies coefficient by coefficient with its actual charged multiplicity.

Fourier invert W in both variables, using inverse measure da db/(2π)^(d+e). Each Fourier component gives a rank-one operator with factors f_d exp(ia·k) and f_e exp(ib·k′). Hence

    ||B||₁ ≤ ||f_d||₂ ||f_e||₂ ∫ |Ŵ(a,b)| da db/(2π)^(d+e) = O(ρ).

Indeed apply (1−Δ_k−Δ_k′)^m to W for 2m>d+e to bound the last integral. This is trace norm. For equal species the same absolutely convergent decomposition gives Tr B=∫ f_d² W(k,k) dk in Lebesgue normalisation. A finite block sum is trace class. With ||B||₁≤u<1 the inverse Neumann series converges and the log determinant after its first trace has modulus at most u²/[2(1−u)]. The estimates persist on smaller complex parameter balls by Cauchy's formula. This supplies the first trace omitted by the Hilbert–Schmidt estimate of [D348](../d348/CONTINUUM-REF.md) and excludes a shrinking denominator from these repetitions at ρ=O(√g_B). A translation-invariant mass times δ(k−k′) would fail the Fourier bound.

## The marginal photon graph

[GRADES](../d349/GRADES.md) leaves a potentially marginal four-dimensional bubble at a null photon. On the reflected D3 cubic with that photon in the middle, the **unrearranged** [D348 numerator (1)](../d348/OPEN-CONTINUUM.md) changes sign on exchanging the two outer legs. Neither outer polarisation needs to be transverse. In picture −1 the ψ and momentum exponential are independent primaries, even for a longitudinal vector or a transverse-brane scalar. The middle picture-zero photon is physical. The endpoint weights and exponential contractions agree for the two orderings with reflected coordinate maps. Equal abelian traces then cancel before integration.

For ordinary Ramond endpoints in pictures (−½,−1,−½) there is no picture insertion. The spin-spin-vector factor is proportional to the symmetric chiral matrix CΓ·E (see [the Clifford check](check_orbit.py)). The ghost and spin powers cancel the three-c determinant up to a common sign. The remaining exponential and weight factors are symmetric. Exchanging the two odd gaugino coefficients therefore cancels the orientations without a Dirac equation. These checks concern the external photon and ordinary field components only. A different section must include the accompanying contact terms.

## A borderline exterior graph

[D354 HARD](../d354/HARD.md) bounds the simultaneous closed tube and open strip ending in a mixed current by a scalar kernel decaying as h^−3. For the three-point mixed NS leaf with no ordinary normal momentum, the two displacement exponentials at x₁,x₂ give exactly

    [s₁ s₂ / |x₁−x₂|²]^h

with positive mapping radii sᵢ in finite coordinates. Long mixed stubs make this exp(−a h), a>0. Polynomial momenta are absorbed by reserving half of both ordinary stubs. Any fixed displacement polynomial then leaves an absolutely integrable exterior against h² dh. On a finite compact extension the same bound follows if the two mixed stubs dominate the bounded positive quadratic growth in χ after absorbing any mixed momentum term by Young's inequality. This concerns retained external stretched states. It gives no independent damping for a pure closed graph.

These estimates use fixed maps and fixed projections. They give no uniform bound on an unsolved source or antifield map, an infinite sum of primitive vertices, a change of the mixed integration cycle or an independently defined finite subtraction. Those are still possible failures of the proposed physical identification.
