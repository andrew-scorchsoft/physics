# Can one finite network make records, select locality and sustain an interval?

**Decision, 29 December 2026.** The joint target fails in the [specified physical class](MODEL.md). The graph controller receives too little usable information at the chosen deadline. Independently, a bounded local generator cannot hide a fixed, initially visible commutator throughout a later window with vanishing error. Neither obstruction applies to all finite quantum dynamics. The [paper](finite-interval-access.pdf) identifies a regime in which a **restricted observer** can see a proper interval in a compiled experiment. How physical dynamics would produce that restriction and the required propagation together remains open.

[Decision ledger](LEDGER.md) · [Frozen experiment](FREEZE.md) · [Two numerical tests](TESTS.md) · [Restart and review record](RESTART.md) · [Manuscript source](manuscript.tex)

Andrew Ward posed the common-system question and specified the competing controls. OpenAI Codex did the mathematical work, literature comparisons, experiments, writing and internal adversarial review. No human specialist has checked the results. No priority claim.

## Why the combined experiment fails

Imagine asking the readers who failed to tell a repair process where they were. An auditor can learn a surprising amount from those reports. But changing the wiring into the kind of network that could withstand many patterns of shared errors is a different task.

1. **The archive works under stated protection.** On one frozen wiring, two fresh acquisitions of a basis value leave the returned marker with contrast $2^{-2N}$ if the archives remain sealed. One hidden shutter would change that law. The extremely low contrast concerns the recorded branches. A fresh phase comparison need never write which arm fired. [Clock and reference costs](REFERENCE.md) count their use of the same equipment.
2. **Learning the network can be easier than making it.** For the specified fair one-hop sensors on a fixed four-regular network, $O(\log(N/\delta))$ complete labelled reports suffice to recover the packing profile at **every** radius at risk $\delta$. The report law determines which sets of readers share a source, up to permuting the source names. In even powers that permutation cancels. In odd powers it can survive. On a 516-site pair, 4,128 ordered pairs disagreed at radius 41 despite identical packings. One independently labelled launch distinguishes the pair. The logarithmic sample bound has a large constant. The explicit sufficient count includes a factor of $48\cdot 2^{25}$. See [R561 and its proof](GRAPH.md#6-what-the-labelled-pilots-can-actually-certify).
3. **The repair budget falls short.** Require fractional packing at least $N/(5r)$ at $r=\lceil(\ln N)^2\rceil$, the [F13](../joint-witness-cones/) worst-fault criterion. Under the uniform initial law the negative log probability is $(1/3+o(1))N\log_2 N$ bits. Fix the random schedule and report history. Assume the controller including its private memory can inflate this event by at most $2^{o(N\log N)}$ on that fixed history. Then even two labelled fields per epoch for $\lfloor\log_2 N\rfloor$ epochs give success probability tending to zero. The leading feedback coefficient is bounded by $(8/5)h_2(1/32)<1/3$. Shuffled addresses require at least order $N\log N$ fields. With the particular fixed socket rule even unlimited time cannot suffice. [R559–560](GRAPH.md) do not assume Markovian graph dynamics or charge the same clean memory twice.
4. **The local translation has a separate limit.** At fixed duration per translation, support, gate arity and incident generator strength, a present commutator bounded below prevents arbitrarily good commutation over a later fixed window. [R563](ALT.md) gives a finite test grid and a size-independent floor by analytic continuation. Increasing support or physical time per translation evades this particular proof. Success still needs an actual working construction.

Each obstruction bounds the probability of the conjunction by itself. Multiplying the bounds would need another argument. The worst-fault criterion is stronger than retaining good copies with the chosen fair noise. Dropping that criterion changes the graph conclusion. Similarly, checking only a few time cuts changes the interval problem.

## What the paper establishes

In [Foundations 15](finite-interval-access.pdf), forward error measures how closely all allowed operations of a laboratory, after translation, can still be performed inside that laboratory. **Reverse separation** asks whether a particular observable remains beyond the reach of the translated laboratory. The same observable stays nearly maximally separated at every translation from 1 to 2. A single positive generator, a faithful state and a calibrated modular boost act on the same modes. This excludes the almost identical pair of laboratories in the [F14 control](../finite-modular-dilation/).

For $M$ detector groups, $K=\log M$ and $1\le L\le(M/2)^{1/3}$, Theorem 6 matches lower and upper orders of the best worst-case forward error on $[0,e]$.

| Allowed access | Forward error in the parity family | Commutator alone on the quiet reference |
|---|---|---|
| Product of at most L operations | $\Theta(\min\{L\sqrt{K/M},K\sqrt{L/M}\})$ | $\Theta(\sqrt{L/M})$ |
| L coherent queries with retained address | $\Theta(L\sqrt{K/M})$ | $\Theta(L/\sqrt M)$ |

The whole-window cost comes from following one packet through a continuum of translations. A projection which tracks that segment well yet misses the packet at the origin needs at least logarithmically many directions. Each direction couples to at least one detector, which limits the accuracy of the forward test. Coherent control can accumulate the trace across queries. The lower bound uses one controlled fermion parity coupling, the paper's calibrated mode list, a small vacuum adjustment, polynomially near-maximal separation and a common operator approximation on **all** inputs. A single state measurement would miss part of it. A reusable vacuum filter exposes order-one leakage in the example. Giving an observer the controller's private gates changes the problem.

A counterexample to the matched lower bound would have to satisfy those hypotheses and beat the indicated order along growing sizes. A different coupling could instead show why the extra cost is particular to this implementation. The compiled experiment consumes growing control time and highly conditioned states. It does not give an autonomous relativistic medium. The [offset tests](INTERVAL.md) give three jointly addressable cuts with shared observables. They leave the intersections of physical spacetime regions undetermined.

## What survived the controls

[P46 passed, P47 failed](TESTS.md). The first switch improved a pair statistic and changed a walk but was only a relabelling. The larger non-isomorphic examples passed every registered graph identity. The coherent probability forecast in P47 confused a rotation angle with the half-angle measured by the interferometer. It reached about 23% at the specified budget, below the stated 70% threshold. The equations agreed with independent calculations.

[R568](LEDGER.md) gives two energy-conserving rules that agree on all specified calibrations of one source, including the records and symmetry tests, but produce a one-tick versus zero delay for a second equal-energy source. An upstream probe separates them. This identifies a missing assumption about universal coupling. A geometry, an independently measured stress tensor and a gravitational response law are all still needed.

**Next questions.** Can a changing socket rule use the address information to overcome the counting cost at a longer paid deadline (D235)? Can a physical interaction enforce the access conditions while its own modes carry the tested signals, or avoid the logarithmic penalty (D236)? See the [restart plan](RESTART.md).
