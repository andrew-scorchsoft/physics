# D140. A bounded microscopic source cannot supply a fixed coherent control at fixed energy

Take the matter and assumptions of [ARRAY](ARRAY.md), a separate free scalar signal and possible spectators. Allow arbitrary matter dynamics between and during couplings. At each time in the interaction picture the force on the signal is a linear coupling

    ∫ j(t,x) A_{r,t,x} φ_free(t,x) dx,

with a prescribed smooth compact real envelope j, and common self-adjoint contractions A in the matter double cones of radius r about (t,x). Only support and norm enter. The matter net and its energy are the **reference** used at that instant, before pulling observables back through the total evolution. All carriers participating in the label-dependent force must belong to the matter net. For different input labels the Hamiltonian is the same. Linear c-number sources common to both can be removed. Allow additional interactions commuting with the freely tracked test below. A finite list of envelopes is allowed by summing costs.

Assume the weak equation (in distributions, with measurable expectations and energies, using the absolutely continuous representative for χ including endpoints) for each fixed free Weyl test W, with real smooth commutator profile [φ_free(t,x),W]=h(t,x) W on the support. This equation follows by taking the commutator on a common domain, or can itself be imposed without claiming dynamics for every formal source. For a smooth real field smear in the exponent the Weyl commutator follows from the canonical commutator. In interaction picture the field and matter operators act on separate tensor factors. The joint state ρ_t need not factorise. Write χ(t)=Tr ρ_t W. Then

    χ' = i Tr ρ_t W B_t,          B_t = ∫ j(t,x) h(t,x) A_{r,t,x} dx.

Subtract the common scalar ω(B_t) by multiplying χ by exp(−i∫ω(B_t)dt). With g_t=j(t,·)h(t,·) and E(t) the matter energy on the actual state, (1) of ARRAY gives

    |χ(T)−exp(i∫ω(B_t)dt)χ(0)|
       ≤ C r ∫ √E(t) [√D(|g_t|)+r ‖g_t‖₂] dt.                 (1)

Time translation of the array leaves the vacuum and reference energy invariant. The spectator form is essential here. It allows arbitrary signal–matter correlations at intermediate times. The bound also works with a free Weyl test of a field coupled via spatial smoothing at scale r, using the corresponding uniformly bounded commutator profile.

Take two register eigenlabels with the same initial signal vacuum. A nontrivial target creates distinct coherent states, so some fixed W distinguishes them with expectation gap Δ>0. Indeed the vacuum characteristic function is nonzero, and displacement adds a phase given by the symplectic pairing with the smear. Choose a nonzero pairing with the difference and rescale to avoid multiples of 2π. If both output half trace errors are ≤ε then the actual gap is ≥Δ−4ε. By (1) and Cauchy–Schwarz, for a fixed drive and duration and small r,

    ∫ [E₀(t)+E₁(t)] dt ≥ c (Δ−4ε)₊² / r².

Thus at least one input violates any fixed throughout energy budget as r shrinks at fixed accuracy ε < Δ/4. A protocol which must return the coherent label has to pass this simpler diagonal test. Charging additional nonnegative transport or signal energy cannot help. A common bounded envelope in place of j gives the same conclusion by domination in (1).

**All useful fixed accuracies.** In the irreducible free signal representation, if the weak equation holds for every smooth Weyl test, the same inverse-square cost holds whenever 2ε < d, where d is the half trace distance between the two targets. Indeed the sign of their difference has expectation gap 2d. The unit ball of the Weyl C*-algebra is strongly dense in that of the bounded operators by irreducibility and Kaplansky density. Approximate the sign on the two target vectors, then approximate in norm by a finite Weyl sum and rescale it to be contractive. Products reduce to Weyls times phases. Choose the fixed sum so its target gap is greater than 4ε. Its actual gap is therefore bounded away from zero. Apply (1) separately to each term and add with absolute coefficients. The free characteristic functions and their common phases cancel between the inputs term by term. The resulting lower bound constant may depend on ε. Above or at d/2 the two diagonal tests alone allow their common midpoint state.

**Limits.** The support of the entire pulse stays fixed. It is the resolution of the local matter observable at each source point that shrinks. A single fixed-size port is not excluded. Neither are unbounded currents, nonnormal sectors, increasing integrated strength or duration, or systems without the spectrum and locality assumptions of ARRAY. A global free label multiplying a local current is not local in the irreducible matter net. A finite-r smearing is not asserted to be a microscopic causal theory. The bound applies even to this permissive regularisation. No actual power consumption or gravitational emission follows.
