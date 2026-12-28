# D117. Can a local receiver collect a pair while keeping energy bounded?

28 December 2026. **A negative result for a large class of couplings and two conditional constructions.** The microscopic receiver remains open.

The receiver must take an unknown superposition of vacuum and a fixed massive scalar pair into a central qubit, preserving its entanglement with an untouched reference. Allow time proportional to radius. Count the original vacuum-subtracted **free** energies on every slice, in fixed canonical variables. The cost is a test of a model. It need not equal the energy drawn from a power supply, the renormalised interacting energy or the radiation left when the coupling stops.

## What fails

Allow finitely many massive real scalar fields with arbitrary smooth, compactly supported local quadratic interactions in the fields, their canonical momenta and first spatial gradients of the fields. This includes changes in propagation, mass mixing, a field copy and helper species. Making a local product smooth in space suppresses high **total** momentum. Two large opposite momenta can still fit. A cancellation on a single axis can move the cost to other directions. The angular test rules out every nontrivial combination in this class in three spatial dimensions.

| Question | Result |
|---|---|
| Keep continuum dynamics and count vacuum energy only up to output momentum Λ | [BLIND](BLIND.md) gives at least logarithmic growth of the time integral on every interval containing nonzero control. Even finiteness at each time is impossible under the continuity hypotheses. |
| Cut off the dynamics itself at Λ and prepare a special initial state | [CONTACT](CONTACT.md) gives at least logarithmic growth uniformly over initial states for each fixed nonzero control. |
| Change the controls at every cutoff and switch arbitrarily fast | [RAPID](RAPID.md) allows this on a common compact region with uniform spatial smoothness and bounded amplitude. Bounded free energy on the evolving vacuum forces all fixed-code information to disappear from the other fields. Even a changing deterministic decoder has worst qubit error at least 3/4 in the limit, measured by half trace distance with a reference. |

The first two calculations reach the same basic obstruction independently. One uses real phase space. The other uses centred quantum correlations. The third argument uses convergence of the source field observables to show that even a readout following ever higher frequencies cannot recover the qubit. None establishes a steady creation rate or rules out a receiver of a different kind.

## What would suffice

[POINTER](POINTER.md) uses a three-level register for each selected mode. A control label is sent coherently to cells and brought back. Only one commuting observable is used within each extended cell during its pulse. Noncommuting operations wait until the signals return. A fixed massive packet can be followed at successively later times because each finite momentum range travels below light speed. This gives arbitrarily small error for Schwartz pairs at field energy arbitrarily close to the maximum input energy. [SECOND](SECOND.md) independently uses serial oscillator rotations and covers every fixed pair of finite mean energy with a uniform bound.

Both grant free transport, arbitrarily many auxiliary registers and an extended elementary coupling with restricted access. These assumptions explain how they escape the negative result. The time bound permits extremely large radii at high accuracy. Neither construction realises the cell with point-local matter. D118 uses massless gravitational radiation, so the massive propagation argument does not justify that receiver.

## Checks and significance

- [Failure plan](PLAN.md), [pulse tests](ATTACK.md) and [rapid switching tests](RAPID-TEST.md). Run symbol.py, attack.py, register.py and rapid.py using Python with NumPy and SciPy and one BLAS thread.
- [Initial search](PRIOR.md), [loopholes](LOOPHOLES.md), [final contact search](FINAL-SEARCH.md) and [extension search](EXTRA-SEARCH.md). The main search preceded the proofs. The targeted follow-up on varying controls continued during the write-up and checked the final statement again. Known ingredients include the covariance evolution, individual ultraviolet logarithms, controlled displacements and oscillator swaps.
- AI reviews of [both cutoff arguments](REFEREE.md), [rapid switching](RAPID-REVIEW.md), [the finite register construction](POINTER-REVIEW.md) and [the shell construction](SECOND-REVIEW.md). No independent human specialist has checked these results.

The contact and rapid-control results merit a focused mathematical physics note for people designing relativistic field probes. This does not resolve the wider gravity question. No direct experimental prediction follows. The next tests are D141 on spatial structure changing with the cutoff and D140 on the cost of an actual commuting cell and its returning signal.
