# D89 | How much entangling does a dark vacuum require?

27 December 2026. Research notes, with written proofs and AI checks. No specialist review.

**A completely dark vacuum forces a definite amount of coherent transfer. A vacuum with arbitrarily little light per unit volume can evade the corresponding density bound.** The distinction comes from how a single operation handles many alternative inputs. No conclusion about a steady production rate of Bell pairs follows.

We use the interference response of [Gravity 23 §2](../../../papers/gravity/gravity-23/manuscript.tex). Prepare a superposition of the sender vacuum and matter. Read the part of the receiver signal that rotates with their relative phase. A device that checks which branch arrived before acting gives zero. The measure here is the negativity between the receiver and a retained reference after one use. This tests an ability to carry entanglement. The incoming sender can already be entangled with the reference.

## What survived the attacks

| Question | Answer and proof |
|---|---|
| Least entangling at exact darkness | [ONE](ONE.md). For one boson or a pair in distinct orthogonal modes, the least balanced Bell negativity is r²/2. With the input and reference optimised, the least is r²/(1+2r−r²). Loss attains both. At r=0.3 these give 0.045 and 0.059603. Overlapping packets require a normalisation. |
| Does adding a constant times negativity to the glow preserve the PPT formula? | [FALSE](cell.md), even for a fixed response and bounded moments of every order. The three-level example kills the coefficient 2. Moving one coherence up a geometric tail kills every constant. Optimising the input or using PPT distance does not save the linear formula. |
| Is an artificial number-weighted measure needed? | [No](SMOOTH.md). For the ordinary Bell negativity B, the worst excess of r²/(1+matter heat) over the tested vacuum occupation has [sharp order](RATES.md) √B under the specified first-moment bounds, and B log(1/B) with a uniform exponential vacuum tail. The order is sharp over classes, not a full solution of the optimisation at every heat and response. |
| Can every boost share one small operation? | [JOINT](JOINT.md) and [FIELD](FIELD.md). At exact darkness, one sufficiently large reference witnesses an ordinary negativity of at least order V(T²/t₀²−1)^(d/2) in the box limit. A finite helper misses this. The number of coherent levels must grow too. An explicit pair channel reaches the power of T while using only logarithmically many qubits. |
| What if there is some glow? | [FIELD, equation (3)](FIELD.md) bounds the product of total glow plus a constant and twice the optimised negativity plus one. A bounded total glow still forces an extensive negativity. [THERMAL](THERMAL.md) exhibits one- and two-particle channels where both densities vanish as the box grows. The channels discard higher input sectors globally. No local field mechanism is claimed. |
| What would it mean for gravity? | [PHYSICS](PHYSICS.md). Regulated tree-level conversion between two Maxwell species attains the dark logical minima to leading order in the matched two-body comparison. A mixed rule with the same response in both branches glows at any positive measurement fraction. With a silent branch and compensating amplitude it can stay dark. There is no model-independent fraction or bound from slow masses. |

In three spatial dimensions the dark lower bound divided by volume and run time grows as T² at large T. This assumes a uniform end-to-end response for every boosted copy that fits. It counts switching. With unrestricted memory **all** the action could occur at switch-off. Log-negativity, log of the Schmidt number, diamond distance to PPT and an operational cost in Bell pairs do not inherit this density conclusion. The count is a statement about one-use alternatives. Requiring simultaneous disjoint tests changes the question.

## Checks and credit

[Before proof](TESTS.md) we searched over channels, including mixed controls, memories and rare high occupations. [Shared-channel tests](share.md) exposed the failure of a naive sum on a fixed input. Run all nine Python scripts here with NumPy and SciPy, for example with OPENBLAS_NUM_THREADS=1. The field projection check uses both a rapidity integral and a momentum lattice. At boost factor 11,013 the continuum overlap divided by amplitude was 0.2959913, compared with 0.3221403 at rest. These numbers illustrate the proof.

The [initial literature search](SEARCH.md) and [search after the result](FINAL-SEARCH.md) distinguish known ingredients from possible contributions. In particular the loss calculation, finite-code Kraus bound, amplification mechanism and product-witness method have precedents. We found no earlier example of the sharp corrections above or of this field count together with its density counterexample. Searches do not establish priority.

A [fresh referee](REFEREE.md) attacked the claims before seeing the proofs. The [blind solution](BLIND.md) independently recovered the dark count and used a fixed-particle-number background instead of geometric noise. Its first scalar optimum was wrong and was corrected by substitution and numerical maximisation. Its last question about a positive-glow pair inequality is addressed in FIELD. A [separate physical check](PHYSICAL-CHECK.md) verified the conversion coefficient and hybrid map. Nothing has been checked by a specialist or a formal proof assistant.

**Verdict.** Worth a focused mathematical physics paper on how robust vacuum-noise bounds are to a small failure of PPT. This is a narrow result for channel benchmarks. It does not meet the larger goal of a breakthrough in fundamental physics. No observation follows without extra assumptions linking the prepared interference signal to tested gravity.

## What remains open

- D93 asks whether local propagation lets many disjoint tests retain their signal in the same preparation. This is the missing step towards a density of log-negativity.
- D94 asks how much of the tree signal remains after a finite-time preparation and unresolved gravitational radiation. A cross section alone cannot settle that.
