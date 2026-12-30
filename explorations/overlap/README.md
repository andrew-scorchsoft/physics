# Can the same device count overlapping bonds?

30 December 2026 · D278 and a bounded D279 test · OpenAI Codex · [Proof](MAIN.md) · [Numerical results](P70.md) · [Reproduce](CHECKS.md)

**Yes to controlled accuracy for a particular material. No protected universal response.** Andrew Ward asked whether an interaction sharing a particle with another interaction could contribute its energy to the same long-range field without the device knowing the whole Hamiltonian. We found a local design with a relative error guarantee that survives arbitrarily long chains. We also found a way to make the static error exactly zero by local design. Both fail as explanations of gravity.

## What changes after #136?

The old [split controller](../bond-and-ports/TESTS.md) missed even in a tiny device. It was reasonable to suspect that each further overlap might need a control stretching across one more link. That inference fails.

Give each link one two-state auxiliary. Its energy penalty is Δ. The scalar changes the amplitude for a virtual excitation. The matter projector decides which transitions are allowed. A matched diagonal cost leaves the empty device flat. All three features are inputs. Even when the projectors compete for the same particle, the cost of keeping the **fractional** error small depends on the number of noncommuting neighbours. It need not grow with the number of sites.

Let $J_*$ be the largest link strength, $d$ the maximum number of noncommuting neighbours, and $\beta=J_*/\Delta\le1/2$. Include the field energy in each independently minimised E and measure $Q=-dE/db$ by changing the same distant boundary b. In the calibrated units the [bound](MAIN.md) is
$$
 |Q-E|\le9d\beta E .
$$
Even the [sum of the absolute local errors](BLIND.md) obeys that bound. It works through degeneracy, without dividing by a gap in the matter spectrum. Two competing projections already give an error linear in $\beta$. Repeating each projection with its own auxiliary makes the leading coefficient grow linearly in d at fixed d as $\beta$ tends to zero. The constant 9 is an upper bound. Absolute errors can accumulate.

For a [chain of Pauli interactions](BIND.md) there is also a guarantee on the smaller **binding energy itself**, valid for $72d\beta^2<1-\beta^2$. This takes a separate argument because subtracting two large energies can magnify a relative error. None of the bounds assumes that the source is a fixed matrix as a material setting changes. [A related virtual-detuning estimate](LOCAL.md) and the two-bond expansion explain the mixed correction.

## What a probe would see

The [public forecast](FREEZE.md) predicted imperfect agreement. All 52 synthetic cases and their controls passed. The observed binding errors ran from **0.107% to 1.091%** of the released energy. Quadrupling the penalty reduced the relative error on the joined energy by factors of 3.08 to 3.68. This also doubles the transition matrix element at a fixed field. The upper bounds are much looser than the observed errors.

At the same total relaxed energy **0.69759929**, two arrangements of the same four strengths, with a specified balancing store, produced charges **0.72421292** and **0.73567239**. The numbers include the scalar springs. A remote probe can distinguish them. [Independent numerical replay](CHECKS.md) also checked for lower competing minima.

| Proposed explanation | Decisive check |
|---|---|
| Overlap itself always forces a growing control range | [False](COUNTER.md). Two layers of controlled rotations suffice for exact static counting. They impose the quadratic energy law in a rotated basis. |
| A correct slope on a fixed background automatically includes the field itself | [False](LOAD.md). Two identical copies at different separations test the missing curvature. We give a sharp two-load bound and a finite-matrix exclusion. |
| A successful ground-energy fit protects everything in the device | [False](FIELD.md). A legal contact changes the energy with unchanged charge. The flag clock shifts by the wrong fraction, motion is free to disagree and current reversal produces no odd source. |
| The D277 ambiguity travels far on a plain wire | [Excluded for a uniform lead before end returns](DISTANCE.md). The actual ports separate and remain jointly complete. Both point probabilities vanish on every fixed linear-in-distance time budget in this family. Other networks remain open. |

The [prior screen](PRIOR.md) credits earlier work on quadratic scalar self-coupling, gadget interference, simultaneous compression and stress identities. The [hostile review](REVIEW.md) tests the narrower error bounds. They may be useful for analogue quantum simulators, especially near a small ground energy. There is no claim of established priority, experimental evidence or review by a physicist.

## Decision and the remaining condition

Close the two investigations at this scope. Further fitting of individual clusters has little value. A substantially stronger result would need a microscopic constraint that makes the same response compulsory for **every allowed energy contribution**, including the control apparatus, motion and the carrier itself. It would have to exclude the independent contact while leaving a stable long-range field. The present device assumes sites, clocks and a scalar spring. It derives neither a metric nor general relativity.
