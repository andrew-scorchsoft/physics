# D141. Fine spatial controls and a fixed incoming signal

28 December 2026. **Claim.** The conclusion of [D117 RAPID](../d117/RAPID.md) still holds with only a uniform bound on the coefficients of the density in q,p,∇q. There is no uniform bound on any derivative, spatial or temporal. Keep the fixed finite species list, positive masses, homogeneous quadratic interactions, common compact spacetime support, and sharp cutoff Λ on the dynamics. Extend the evolution freely beyond Λ. Suppose the total original free energy on the initial vacuum stays uniformly bounded throughout. The output on other species becomes independent of every fixed finite code of the discarded source species, uniformly over deterministic readouts. The probe starts independently in vacuum. For a qubit the limiting inferior worst half trace error with a reference is at least 3/4.

A grating near momentum transfer 2Λ can act on high modes alone. We need only show that the adjoint evolution of each fixed source test tends strongly to free evolution. The last section of RAPID then applies.

## 1. Information from the vacuum

Use doubled annihilation and creation coordinates, with physical creation momenta. Write w for diagonal free frequencies on both copies, H^s for the norm ‖w^s f‖₂, G=G₀+V for the generator and S for propagation from zero. The vacuum bound gives ‖S‖≤C by the symplectic identity and mass gap. Also

    ‖V‖_(H^{1/2} → H^{−1/2}) ≤ C

including for its adjoint. Each q,p,∇q slot after w^(−1/2) is a bounded Fourier multiplier. In between is bounded multiplication by the coefficient. This applies separately to all blocks and to G as well.

Use the moments M,N and two-leg norms of [CONTACT](../d117/CONTACT.md). The vacuum bound controls ‖M‖_+ and ‖N‖_+. The pair block B has the decomposition

    B = ∂ₜ M + F,        ‖F‖_− ≤ C.                               (1)

Indeed each other term in the moment equation is a generator acting on one leg. For left action use the minus weight bounded by the left inverse weight and the preceding operator bound. Right action uses the other leg. This replaces the derivative-dependent Schur estimate in RAPID.

Extract a weak-star limit of coefficients in spacetime L∞ along any subsequence. Test (1) in time against a smooth compact function. On bounded momentum sets the tested B converges pointwise by compact support. Its limit has finite minus norm by (1) and exhaustion. The polynomial argument of CONTACT applies since compact spatial support gives continuous Fourier transforms. Thus the limiting quadratic form vanishes distributionally. On any fixed bounded input and output bands, time primitives of V against continuous weights therefore tend to zero in Hilbert–Schmidt norm uniformly in the upper integration endpoint. Use dominated convergence on those bands, L¹ approximation for time tests reaching endpoints, and equicontinuity. This holds along the full sequence by subsequence extraction.

## 2. Read the density from two comparable large momenta

At total momentum u≠0 write r=|u|, e=u/r, k=rx, l=r(e−x). Suppress the species pair, fixed phase and normalisation. On a ball |x−e/2|<1/6 the pair kernel is

    B(k,l) = [P₂(x) + a P₁(x) + b Q₁(x) + ab C] / [r √(ab)],
    a=√(|x|²+m₁²/r²),     b=√(|e−x|²+m₂²/r²).                    (2)

P and Q have degree at most the subscript. Powers of r in the numerator are included in its 19 coefficients. This is the polynomial of CONTACT in rescaled variables. The ball fits within both cutoff legs for r≤5Λ/4.

The map from coefficients to the bracket on this ball has a uniformly bounded L² left inverse for large r. At zero rescaled mass, a and b are square roots of distinct nonassociate irreducible quadratics over the real polynomial ring in three variables. Neither quadratic nor their product is a square in the rational function field by unique factorisation. Hence 1,a,b,ab are independent over that field. Indeed a square root of b² in the first extension would be p+qa with rational p,q and pq=0. The argument applies to the analytic germs of the positive roots on the ball. A norm-zero combination would vanish there identically. The smallest Gram eigenvalue is positive, uniformly by continuity in e on the sphere and in the small mass parameters. Use the least-squares inverse, multiplying by r√(ab) before inversion.

Apply this time-independent extraction to (1), denoting the resulting coefficient vector by ∂ₜ z(u)+d(u). At every time, for U large and U/2≤r≤3U, r≤5Λ/4,

    ‖z‖_{L²(du)} ≤ C/U,        ‖d‖_{L²(du)} ≤ C.                  (3)

The squared coefficient estimate uses r² times the integral of the squared kernel in dx. Since dk=r³ dx at fixed u and w₁+w₂ is comparable to r, the F term uses the minus norm and the M term gains r⁻² in squared norm from the plus norm.

These coefficients determine the other generator blocks, even at very unequal momenta. In the Hamiltonian the slot numerators on a creation leg are 1, iw and −ik. Replacing that leg by an annihilation leg means entering its negative momentum in the polynomial and reversing the sign of iw only. The same rule on either leg, transposition, conjugation and constant factors give all blocks of V and V*. The four terms in (2) separate the possibilities for which legs contain p. Use (3) at the corresponding signed sum, recombining with those signs. No smallness of individual raw coefficients is assumed.

## 3. Separate widely spaced shells

Use dyadic spatial frequency bands [U,2U), U=2,4,..., with the bottom band |k|<2 labelled 1. Write U for output and L for input. Fix a large dyadic ratio K≥16 and threshold J≫1. Split V* into A on blocks U≥J, U≥KL and D on the rest. A has the form

    A = ∂ₜ Z + Y,

by (3). Indeed on these blocks the signed sum has magnitude between U/2 and 3U and at most (1+2/K)Λ. Rescaled numerator arguments are bounded and the denominator is comparable to √(UL). The operator norm estimates are

    ‖Y_UL‖ ≤ C L/√U,            ‖Z_UL‖ ≤ C L/U^(3/2).             (4)

At fixed input momentum integrate the squared kernel in output, using (3) since the signed sum is a translate or reflection. The available input volume is O(L³). Taking the square root gives (4) even in Hilbert–Schmidt norm. Constants are independent of K,J,Λ once J is large.

Here are the summations needed to handle repeated excursions to higher modes. If a block is absent it contributes zero.

* Y from H¹ to L² and Z from H¹ to H¹ have norm ≤δ_J with δ_J→0. Their weighted block bounds are C/√U for at most 1+log₂ U input bands at U. Square and sum these scalar bounds over dyadic U≥J and inputs.
* Z from H^(−1/2) to L² costs at most C K^(−3/2). The weighted block bound is C(L/U)^(3/2), summable over dyadic ratios by the geometric series on orthogonal band norms. The bound also holds up to constants with output H^(−1/2).
* A maps H¹ to H^(−1/2) uniformly. For each input band project the **whole** V* output to the chosen upper tail. Bound by C√L times its input L² norm, then sum by Cauchy–Schwarz using Σ_L 1/L<∞. The same gives this bound for ∂ₜ Z=A−Y.
* D maps H¹ to L² with cost ≤C(√K+√J). In blocks U<KL the weighted bound from step 1 is C√(U/L), summable over dyadic ratios with sum O(√K). In remaining blocks U<J use the preceding one-input estimate followed by the cost O(√J) to convert the output norm. For the application below we need a sharper observation: on an input supported on bands ≥J the second part is absent. And when acting on a fixed bounded-band input its output is confined to a bounded band for fixed K,J.

## 4. Correct the adjoint test

Take any continuously differentiable test g(t) supported in a fixed finite union of bands, and set h=(1+Z)⁻¹ g. Take K,J large so the inverse is bounded by two on H¹ and H^(−1/2). At fixed cutoff all these operations are on bounded bands, so ordinary differentiation is justified (the moment equations also give absolute continuity there). Uniformly,

    ‖h‖₁ ≤ 2‖g‖₁,        ‖h−g‖₁ ≤ 2δ_J ‖g‖₁,
    ‖h'‖_{−1/2} ≤ C(‖g'‖_{−1/2}+‖g‖₁).

The last inequality follows by differentiating (1+Z)h=g and using step 3. Crucially h−g is supported on output bands ≥J. Differentiation of the pulled-back test gives

    (S* h)' = S* [g' + G₀* g + D g + e],
    e = (G₀*+D)(h−g) + Y h − Z h',
    ‖e‖₂ ≤ C_g [(1+√K)δ_J + K^(−3/2)].                         (5)

Here ‖·‖₂ in (5) denotes ordinary L² norm, while subscripts 1 and −1/2 above denote Sobolev norms. The large derivative ∂ₜ Z cancels exactly. An estimate of G* on the primitive of V* applied just once would still have to handle an arbitrarily high second jump. The inverse in h handles all such jumps.

First this proves uniform strong equicontinuity of S*(t) on each fixed bounded-band vector. For a constant g, S*h has a derivative bounded uniformly in Λ at fixed K,J by (5). Its distance from S*g can be made arbitrarily small by increasing J at fixed K. By the uniform propagator bound the equicontinuity extends to compact sets of such vectors.

Now take g(t)=U₀(T−t)*f with free evolution U₀ and bounded-band f. The first two terms in (5) cancel. For fixed K,J the primitives of Dg tend uniformly to zero by step 1 on the finitely many participating bands (approximate g by time step functions). The range of Dg over all t and Λ large is precompact in L². Indeed on the fixed bounded momentum domain all coefficient transforms and their first momentum derivatives are uniformly bounded by the common spatial support and amplitude bound. The kernels on each block before the fixed band projections are thus uniformly bounded and equicontinuous. Use compactness in the uniform norm and then reapply the fixed projections. For Λ sufficiently large no cutoff edge intersects these bands.

It follows that ∫ S* Dg dt tends to zero in norm. Approximate S* by its values at the left endpoints of a fixed fine partition using equicontinuity on this compact closure. For the finite sum use the primitive estimate and the uniform operator bound. Integrate (5), replace h by g at both endpoints, let Λ→∞, then J→∞ at fixed K, then K→∞. This gives S(T)* f→U₀(T)* f. Density and uniform bounds finish the proof.

## Limits

The logarithmic obstruction itself is not a uniform lower bound for changing profiles. The conclusion is loss of the fixed signal, even if a moving high-frequency code behaves differently. Growing amplitudes, additional species increasing with the cutoff, a growing spacetime region, nonlinear dynamics and a different energy convention are outside the proof. No light-cone property of the sharp regulator was used.
