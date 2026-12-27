# D100. Bounded conformal diamonds

**PROVED under geometric vacuum modular flow.** Let M_R be the algebra of |x|+|t|<R in a conformal vacuum representation with positive Hamiltonian H, with the standard geometric diamond modular group. Use the other standardness and continuity hypotheses of [WEDGE](WEDGE.md). The geometric formula is **KNOWN**. See [Casini, Huerta and Myers, §2 (2.13)–(2.20)](https://arxiv.org/pdf/1102.0440). We require it for the modular unitaries fixing the vacuum. The action on the algebra determines those unitaries uniquely by cyclicity, when the geometric implementers also fix the vacuum.

Use the convention in which the forward flow of −ln Δ_R has time component π(R²−t²−|x|²)/R and spatial component −2πt x/R. In particular its speed at the centre is πR. In the conformal Lie algebra this is π(RH−K/R), where K generates the special conformal time field (t²+|x|²,2t x). This statement concerns the generator on the full Hilbert space, not the integral of an energy density over just the ball.

Dividing by πR gives a Lie algebra element tending to H. Continuity of the exponential in the finite-dimensional conformal group and strong continuity of its unitary representation give convergence of the unitary groups at each fixed parameter, without any domain assumption on Kψ. Thus replace every occurrence of 2πR in the filter proof by πR, including its half in the Tomita factors. Equivalently reindex by R/2. For vacuum budget exp(−πRE) at any continuity energy E>0 the optimal single-copy acceptance of a fixed signal ψ tends to

    p = ‖1_(E,∞)(H) ψ‖².

With irreducible access to the increasing union and ψ orthogonal to Ω, [the independent construction](WEDGE-BLIND.md) gives the limiting qubit map with population transfer p and coherence √p. Its upper bound uses only the click effect and Schwarz. Both parameters refer to a decoder optimised for that one signal. For example if the energy distribution reaches arbitrarily close to zero, bringing **both** errors below ε requires R/ln(1/ε) tending to infinity. The result does not bound the free energy used by the construction.

## What remains open

The factor of two relative to a wedge at the same edge distance comes from the different geometric flows. For a massive field the ball flow needs a separate large-R analysis. Neither the diamond equality nor its coherent attainability has been established here in that case.
