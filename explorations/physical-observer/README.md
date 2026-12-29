# Can the physical cost of observation enforce a causal interval?

**Decision · 29 December 2026.** In the autonomous machine tested here, **no**. The same occupation readout that verifies a fresh record exposes the would-be hidden packet. There is a sharp cost for a particular coherent verifier, but a much simpler test remains available. We have not found a physical principle that selects a common causal geometry.

[Working paper · The optimal error for a fixed verifier](fixed-observer.pdf) · [Proof](UPPER.md) · [Lower bounds](LOWER.md) · [Machine and budget](MACHINE.md) · [Contact game](CONTACT.md) · [Tests](TESTS.md) · [Reproduce or continue](RESTART.md)

Andrew Ward asked whether a clock and recorder made of the same finite physical system could enforce the restrictions their interpretation needs. He requested a late choice of cut, adversarial controls and an independently tested prediction. OpenAI Codex agents performed the searches, derivations, software, internal reviews and writing. There is no outside specialist validation.

## What was settled

**D238.** Suppose a verifier must pick one input and one operation in the right laboratory before learning the translation time. The forward error tests every allowed single operation on every input, including highly occupied ones. The reverse test asks how often the two orders of operations disagree in a balanced interference experiment. Under [F16's full free vacuum-column condition](../records-and-access/FIXED.md), for every fixed required probability $0<p<1$, the optimal forward error is
$$
 \theta_p(l)\asymp_p \beta(1+l\sqrt r)^{1/6},\qquad
 \beta=\max_j\sqrt{2^{-r}\binom rj/g_j}.
$$
Here $r$ is the binomial degree, $g_j$ counts physical groups at energy $j$, $M=\sum_j g_j$ and $l$ is the length of a uniform cut interval in $[1,2]$. The result holds for F15's two allocations. A single fixed experiment can in fact meet the target at **every** cut of the chosen interval with this order. The extra condition of near-maximal operator distance for the full window is compatible, although its closest witness can use a different column.

| Allocation on the same energy levels | Known cut | Uniform full window |
|---|---:|---:|
| F15 §11 refined copies | $M^{-1/2}$ | $(\log M)^{1/12} M^{-1/2}$ |
| F15 §6 equal copies | $(\log M)^{1/4} M^{-1/2}$ | $(\log M)^{1/3} M^{-1/2}$ |

The key is to check whether **both** particles land in nearby modes of a fixed orthogonalised packet list. At high occupation this test would be too sensitive to changing a single group. Taper its strength over $m$ extra particles in a list of $K$ modes. The two error terms scale as $\sqrt K/m$ and $\sqrt m$ times a group amplitude. Taking $m$ of order $K^{1/3}$ matches the lower bound. With equal copies, most packet weight lives on a smaller fraction of the physical groups. Projecting the field comparison to that fraction accounts for the second exponent. [Uneven cut distributions](LOWER.md) have a quantitative bracket. The constants do not control $p$ approaching one.

**The cost is measurable in a specified control algebra.** With total interaction action measured by the sum of integrated norms of individual right-group couplings in units of $\hbar$, a constant order signal costs $\Theta(1/\theta_p)$ at the optimum. The [bound and autonomous pulse](ACTION.md) allow arbitrary ancillary processing and a returned auxiliary. An odd fermionic field may take a long string of spin gates. This is a control-specific law. It does not price every possible way to expose the interval.

## Where the physical explanation fails

**D240.** Fix one compiled processor with a mobile quantum clock, finite programme, charge-preserving gates, fresh input, actual retained latches and one valid output port. Let $d$ be its probability of delivering the answer at the deadline. In the ideal sector the best ordinary error is $1-d$ counting erasures, and the largest delivered probability gap on packet versus empty is $d$. The same port and signal types are used. A calibrated gap of $31/32$ still follows when the unconditional ordinary errors are $1/64$ each under the direct-record assumptions. This is a readout-channel test. The [three calibrated forward comparisons](MACHINE.md) address the different claim of algebra inclusion.

If the recorder's marks are kept from the final decoder, the [bounded contact game](CONTACT.md) explains what can be hidden. For an even number $M$ of equal slots, named miss allowance $e\ge1/M$, and an incident strength limit $J$ at every slot with enough aggregate strength, the optimal worst downstream miss after private occupation-preserving contact for time $t$ is
$$
 e+(1-e)\max\left(0,\frac{M\cos^2(\min(2Jt/\hbar,\pi/2))-1}{M-1}\right).
$$
Balanced private signs achieve it. A collective dark projection gives the converse. The repeated-line version has an all-cut bracket of width at most $(1-e)/(n_{\min}-1)$ when $e\ge1/n_{\min}$. Here $n_{\min}$ is the smallest line multiplicity. These contact times exclude the processor's preparation and shipping, which are counted separately in the common machine. A secret mask is unnecessary if the actual local tap is already readable.

| Attempt to evade the conclusion | Outcome and limit |
|---|---|
| Give the recorder just a named basis calibration | A collective dark subspace can still hide the packet. A common validated occupation tap or independent phase leads defeat it. |
| Tie both phases to a Walsh row | At 128 equal slots the fixed blind bank misses with probability 1. Independent masking gives $1/128$. Common quadratic phases give $255/16384$. A leaked seed lets a decoder undo the mask. |
| Replace a second acquisition by a copy | The conditional errors stay correlated. A common clock can erase both independent writes together. |
| Give the observer a state instead of a reusable gate | Two single inputs can look perfect while a joint phase or a discarded arm flag spoils the comparison. The full compiler here supplies actual gates. |
| Give a fixed total energy or a reference with the right marginal | Degenerate encodings and shared controls evade a bare energy argument. Test the returned system jointly with the entire transcript. The head in this machine is spent. |
| Change the readout time or hide a bypass | Both affect what can be registered. The exact deadline law depends on a supplied output interaction. A delayed latch cannot establish the propagation speed. |
| Scale every clock by the same weak static lapse | It retimes both tasks. A single shifted line or a common electronics drift cannot determine a gravitational law. [Clock comparisons and limits](CLOCKS.md). |

**P51 failed one prediction.** The fixed range-two test exceeded 92.5% on the 480 sampled ideal cuts. At five sixths of the nominal time, the later 128-hop port delivered **99.4647%**, above the 98.4375% threshold we expected it to miss. The [integer certificate and independent replay](TESTS.md) preserve this failure. No full Fock device was simulated.

## The causal chain

* Interactions can make verifiable records and suppress specified fringes under independent protection and a specified future access boundary. [F12](../causal-classicality/) distinguishes this from choosing one outcome. Shared faults and protected but irrelevant labels remain alternatives.
* [F13](../joint-witness-cones/) and [F15](../joint-network-limit/LEDGER.md) need a transport and error model. [F16](../records-and-access/SWITCH.md) leaves a fast core for the specified rewiring. Prepared arms do not establish its emergence. D239 was not rerun. A proposed network must supply its actual controls and signal paths, including the path to the final observer.
* The compact line calibration of [F14](../finite-modular-dilation/INTERFACE.md) survives on the specified input columns. It is distinct from a full algebra inclusion or a derivation of local commutativity. The processor supplies physical time and interactions. It does not force independent observers to infer one causal order.
* [F09 and F11](../shared-geometry/BRIDGE.md) require further faithful comparisons, matched samples or a specified spacetime class. A hidden relay or shared omission can leave the accessible histories unchanged. Neither dimension, no signalling in an emergent spacetime, a volume law, Lorentz covariance nor the response of geometry to sources follows here.

**Next experiment.** Replace the prescribed output hop by two independent receiving devices with separately calibrated impulse responses. Measure joint leakage of the phase key, including arrival time, unused power supplies and discarded work. Require the named records, coherent precursor, and both transport calibrations at the same deadline. Then try to keep every affordable countertest below threshold. The first mathematical target is a sharp contact bound when only part of the retained transcript leaks. A failure confined to a prescribed bottleneck cannot select geometry.
