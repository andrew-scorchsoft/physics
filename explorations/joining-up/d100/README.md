# D100. What does a coherent detector cost?

27 December 2026. **Three different questions have different answers.** The packet results concern a massive free scalar field, the energy audit concerns a specified physical coupling, and the spectral test has broader hypotheses. All checks are by AI. No specialist review.

## How far into space must the receiver reach?

Ask for deterministic transfer of an unknown superposition of vacuum and one fixed two-particle state into a qubit, preserving an untouched reference. Measure the worst error by half trace norm. First allow a gate on the local field algebra of a diamond of radius R. Bound mean free energy throughout on the input code. These controls can act on an entire collection of local modes at once.

* For a pair in a mode made by a positive compact field smear, [LOCAL](LOCAL.md) bounds the required radius between asymptotic coefficients 1/4 and 1/2 times ln(1/ε)/m in natural units. A locally smeared field does not define a strictly local particle annihilator.
* The [independent calculation](BLIND.md) picked a different fixed smooth packet. The required radius is asymptotic to ln³(1/ε)/(8m). There is no universal law based on mass and smoothness alone.
* [GENERAL](GENERAL.md) covers arbitrary complex symmetric Schwartz pairs, including infinite Schmidt rank. Let q be the wavefunction probability that at least one particle lies outside and b the probability both do, in the specified annihilation-operator position representation. These are numerical properties of the input wavefunction, without requiring a physical position measurement. The theorem bounds the optimum between expressions using a slightly larger and a slightly smaller radius, with an exponentially decreasing buffer error. If both tails change negligibly across that buffer relative to q and the buffer error is o(q), the leading error divided by q tends to

      1 / [4(1−p)]       for 0 ≤ p < 1/2
      p                  for 1/2 ≤ p ≤ 1

  whenever b/q tends to p. A surviving particle can identify the excited state even while a record outside ruins part of the phase. If both escape together the detector also loses population. The [general review](GENERAL-REVIEW.md) exhibits fixed smooth states spanning both cases. [The ideal channel distance](GENERAL-SEARCH.md) has a published precedent. The work here is bounding all local receivers and realising that distance in the field with a uniform energy estimate.

## Does a local interaction do it?

[CAUSAL](CAUSAL.md) uses Fewster's known rotation into a probe field. With arbitrarily small fixed fractional enlargement of the region it transfers all interior observables to that probe. In one and two spatial dimensions its mean canonical free energy stays bounded throughout. In three it stays bounded at the endpoints but **fails during the pulse**. Even for vacuum input the output-momentum cutoff energy grows as ‖∇A‖² ln(Λ/m)/(48π²) at a time when the pulse is on. The [phase-space check](PULSE-REVIEW.md) confirms the coefficient by a different method. The scalar electric logarithm is known. The inhomogeneous switching estimates explain when this particular implementation passes an energy test.

The accessible qubit is distributed across the probe. Neither an energy budget for the external controls nor transport into a pointlike memory follows. A different coupling or a renormalised energy criterion might change the conclusion. D93 still needs both encoding and decoding, compatible local controls and propagation for its actual channel. There is no automatic experimental lower bound for gravity.

## A separate sharp law for vacuum clicks

[WEDGE](WEDGE.md) asks how well a receiver can detect **any fixed signal** when its region grows and its allowed probability of clicking on vacuum shrinks exponentially. In a wedge extending from an edge at distance R, give the receiver a vacuum budget exp(−2πRE). Under geometric vacuum modular flow the limiting best detection probability equals the probability that the signal energy exceeds E, at continuity points. The [independent derivation](WEDGE-BLIND.md) and [second construction](DIAMOND-REVIEW.md) show that for a vacuum-orthogonal signal this probability p and coherence √p can be attained together, under irreducible access. The limiting qubit channel is amplitude damping. The same law holds in [conformal diamonds](DIAMOND.md) with budget exp(−πRE).

The wedge extends indefinitely. An ordinary bounded massive detector inherits the wedge upper bound on success. The construction uses arbitrary local operations with no cost estimate. The false count is a property of the detector, distinct from spontaneous creation of particles by a force in empty space.

## Checks and recommendation

[Failure tests and numerical results](TESTS.md) include the ultraviolet edge test, direct field and oscillator calculations and a finite thermal surrogate. Run edge.py, check.py, pairs.py and spectrum.py with NumPy and SciPy. The [packet](REFEREE.md), [general](GENERAL-REVIEW.md), [pulse](PULSE-REVIEW.md), [wedge](WEDGE-REVIEW.md) and [diamond](DIAMOND-REVIEW.md) reviews describe what was checked. Read the [initial](SEARCH.md), [closing](FINAL-SEARCH.md), [general packet](GENERAL-SEARCH.md) and [modular](MODULAR-SEARCH.md) searches before attributing any of the ingredients to this work.

The sharp spectral law is worth a specialist paper on its own merits. The buffered pair bounds and energy audit are a distinct candidate. The estimates do not by themselves imply a laboratory signal.

## What remains open

What is the limiting optimal detection probability in a growing **massive bounded diamond**? Can a causal device in three spatial dimensions transfer the information with a bounded energy budget at every time, including collection into a finite memory? For rapidly changing tails the two radius bounds can leave a gap, even at leading order.
