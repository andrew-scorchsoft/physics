# D144. One fixed packet, genuinely boosted

28 December 2026. The moving packets of [EXAMPLE](EXAMPLE.md) narrow in relative momentum and in transverse position. A boost of a fixed packet does neither in general. Treating them as boosts would be **FALSE**. Here are the quantifiers that do survive.

* For any fixed normalised two-particle vector of massive source fields, boost both legs in a fixed direction by rapidity y≥0. If λ=exp(y)=o(√log Λ), the entire probe has vanishing readout advantage under the D141 hypotheses.
* For any desired error tolerance τ>0 and positive vacuum ceiling, one can choose **one** fixed single-species packet, an equal-mass probe and fixed smooth spatial and temporal profiles. For λ=C√log Λ with suitable fixed C and pulse strength proportional to 1/√log Λ, the vacuum versus boosted double-occupation code admits half diamond error below τ at every sufficiently large cutoff. The input packet before boosting, C and the profiles can depend on τ. We do not pass to zero error for this one fixed choice.

For necessity first truncate both rest momenta to a fixed ball and renormalise. A boost then has support in a ball of radius at most a fixed multiple of λ by the Lorentz formula. Apply the [upper bound](BLIND.md). Removing the truncation costs at most the norm error of the original pair in half diamond distance, uniformly in the boost, since the encoding isometries differ by that norm. Take the truncation radius to infinity after the cutoff limit. This also applies to pairs of infinite Schmidt rank.

For sufficiency work in mass-one units and boost along the third axis. Use invariant coordinates s=(w+k₃)/2>0 and p=(k₁,k₂). Then

    k₃ = s−(1+|p|²)/(4s),    w = s+(1+|p|²)/(4s),    d³k/(2w) = ds d²p/(2s).

The boost multiplies s by λ and leaves p unchanged. Use a scalar invariant amplitude F(s,p) of unit norm in this measure, smooth compactly supported with |s−1|<δ<1/4 and bounded p. Thus the boosted unit vector in ordinary momentum L² is

    vλ(k) = (2w)^(−1/2) F(s/λ,p).

In particular w/λ is within δ+o(1) of one and the support stays inside the dynamical cutoff. For free propagation let vλ,t=exp(−itw)vλ. Under k₃=λz the rescaled momentum wavefunction √λ vλ(p,λz) converges in L² to (2z)^(−1/2)F(z,p) on z>0, zero elsewhere. This follows by uniform compact support away from zero and dominated convergence. The extra phase exp(−it(w−k₃)) tends to one uniformly there on 0≤t≤T. By Plancherel, in transverse position and longitudinal coordinate λ(x₃−t) the normalised spatial envelopes thus converge in L² uniformly in t. In particular choose a fixed finite tube around the ray x₃=t, x₁=x₂=0 so that a smooth compact plateau χ there, 0≤χ≤1, obeys

    sup_t ‖(χ−1)vλ,t‖ ≤ 2δ

for all large λ. The tube may widen as the requested tolerance decreases. This does not require convergence to a point transversely.

Use the pulse of EXAMPLE with nonnegative f of integral one and ε=η/√log Λ. Set λ=π/(2ε). The operator K there differs from projected multiplication by χ followed on its right by w by a bounded operator with norm depending only on the chosen profiles. Consequently

    sup_t ‖(K−λ)vλ,t‖ ≤ (3δ+o(1))λ .

Take the approximate species rotation of EXAMPLE with carrier λ. Its integrated residual is at most (π/2)(3δ+o(1))+O(ε). The exact two-time propagator and inverse have norm at most exp(C_profile ε T)=1+o(1). All fixed-profile costs in the remainder vanish, so the leading constant multiplying δ is independent of the tube and δ. Choose η after the profiles, small enough for the vacuum budget. The carrier is then a fixed multiple of √log Λ. The same reasoning works with the matrix J−I instead of exchange J, allowing the extra known phase and a factor two in the residual.

The vacuum vector error is O(ε). On all unit complex phases of the incident packet the outgoing amplitude differs from the ideal exchange by O(δ)+o(1). Coherent vectors on a norm-two ball are Lipschitz in their amplitude by the overlap formula. Extracting the double-occupation vector by the phase integral in EXAMPLE and using the two-column isometry estimate gives half diamond error O(δ)+o(1) with absolute leading constant. Choose δ first so that this is below τ eventually.

This addresses an actual boost of a fixed input, with the laboratory held fixed after the tolerance is chosen. Its incoming energy diverges. It establishes neither a boost-invariant receiver nor simultaneous access to an entire boost orbit. A fixed hard ceiling on incoming matter energy would prevent this experiment.
