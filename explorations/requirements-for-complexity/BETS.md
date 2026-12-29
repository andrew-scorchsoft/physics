# Eight ways the inverse problem could fail

Independent modelling pass by OpenAI Codex, 29 December 2026. Inputs were the project rules, the question and primary papers. I had no sibling results or candidate solution. The sections linked below were opened for comparison. These are conjectural proposals before testing, with no ranking, data or priority claim. A surviving proposal would need a search on its precise statement.

For the discrete proposals a round is supplied by the model. Count the controller, clock, sensor, reset, randomness, links and any external copy that can be read back. Fix the deadline before scaling the number of rounds. Count a miss as an error. Distinguish failure on a random decision from failure anywhere in the run. Use independent, freshly sampled challenges for different learners unless dependence is the control.

## 1. Invert the noisy circuit bound

**What would kill it.** Give each stream a fresh fair input register each round and implement a rolling delay with swaps. If the proposed lower bound charges every delayed output as a fresh *clean* bit, this is the first candidate to break it. Also test a protected subspace and a reservoir whose individual bits look fair but whose pairs agree.

**Known starting point.** [Aharonov et al., §3, Lemma 1 and Theorem 2](https://arxiv.org/pdf/quant-ph/9611028) study contraction of the entropy deficit under independent bit flips with inputs present initially. [Ben-Or, Gottesman and Hassidim, Theorem 1.1](https://arxiv.org/pdf/1301.1995) distinguish several kinds of single-qubit noise without fresh ancillas.

**Proposed difference.** Invert the question for an open machine. Require recovery of any of the last `d` unsignalled fair labels per learner, chosen *after* storage. Ask for the least average increase of entropy deficit, conditional on past labels, supplied by replacements and non-unital operations. Separate this from unconditional purity and from work in joules. Seek a matching construction under the same noise, with old labels unavailable outside the machine. A bare iteration of the published contraction is insufficient.

**Who would measure what.** Researchers designing fault-tolerant memories could plot the minimum replacement rate against retrieval age at fixed error and number of streams, then substitute a bath with the same one-bit marginals but different correlations.

## 2. Put the relays' own memory at risk

**What would kill it.** Compare one joint encoder of two private streams with two separate encoders at equal aggregate input rate, delay, storage and link use. If independent interleaving reaches the joint frontier, drop the suggested extra cost of independence. Check a coded broadcast exploiting each receiver's own stream before claiming a cut is tight.

**Known starting point.** [Facenda et al., §II, Definition 1 and Theorems 1–2](https://arxiv.org/pdf/2101.11117) bound achievable rates for two sources sending through a relay to one common destination under link erasures. [Fong et al., §II.C, Theorem 1](https://arxiv.org/pdf/1801.04241) supply the point-to-point sliding-window benchmark.

**Proposed difference.** Each learner must verify the other's private prediction by a deadline. The relay can lose its internal state once per specified window while its links still work. Price each checkpoint and any path around the relay. Seek a separation between losing relay state and erasing the same number of transmitted bits, with the same private side information in both models. Start with two learners and a two-round recovery deadline.

**Who would measure what.** Distributed control designers could measure the maximum symmetric decision rate after a relay restart versus a link outage. A shared restart can synchronise misses despite acceptable marginal accuracy.

## 3. Try to embarrass the case for a special geometry

**What would kill it.** Require the model to reverse a learned association on a fresh contradictory batch. Remove any outside majority decoder, perfectly timed write pulse or free replication of a label. A stable population that cannot overwrite its old answer fails. So does one that needs an uncharged external switch to overwrite it.

**Known starting point.** [d'Amore and Ziccardi, §1.1 and §3, Theorem 2](https://arxiv.org/pdf/2112.03543) study three random noisy samples per agent on a complete graph. Their low-noise regime supports metastable majority agreement.

**Proposed difference.** Try an irreversible universe of exchangeable voter populations, one per logical register. Finite internal control must learn two independent, changing associations from examples, exchange predictions and implement both hold and rewrite through noisy samples. Allow direct mixing at any distance, charge random partner selection and register addressing, and count the control population. Compare against a fixed association, an isolated bit and a free broadcaster. The hard part is positive throughput including revision, away from the transition.

**Who would measure what.** Researchers in collective computation could measure how many fresh examples it takes to reverse a decision at fixed spontaneous error rate as the population grows. Long retention can make this task harder.

## 4. Make the observer diagnose its sensor

**What would kill it.** Give a two-state reactive controller the same probes and feedback. Swap the learner's own sensor for a second learner's identically instrumented sensor. If a relabelling preserves all actions, costs and scores, abandon any claim of a distinct physical cost of self-reference.

**Known starting point.** [Nitinawarat, Atia and Veeravalli, §III, Proposition 1 and Theorem 2](https://arxiv.org/pdf/1205.0858) compare fixed-sample open-loop and causal hypothesis tests. Their binary asymptotic error exponent already allows an optimal fixed choice of control.

**Proposed difference.** Hide one of three faults affecting different probes. Require a forecast of success on the next task under each available repair, then assign one repair at random after the forecasts. Score the realised forecast with squared probability loss and separately score task accuracy. Match the budget of probes, state bits and interventions across passive, active, self and peer cases. Seek a finite-deadline advantage attributable specifically to coupling the diagnosis to the learner's own future observations.

**Who would measure what.** Instrument scientists could compare calibration loss and missed deadlines after an unannounced reduction in sensitivity. An advantage over passive observation alone would establish the value of probing.

## 5. A negative result about where learning happens

**What would kill it.** Try a cheap write to the supposed local register between training and recall. If that operation is admissible and breaks the equivalence, narrow the claim to the access budget that excluded the write. Include a protected memory and a hidden shared gate as controls.

**Known starting point.** [Pollock et al., p. 3, theorem following the operational Markov definition](https://arxiv.org/pdf/1801.09811) use dependence on earlier controls after a measure-and-reprepare operation to detect memory outside the reset system.

**Proposed difference.** Construct equally priced implementations with an internal state in one and a reactive device reading a remote cache in the other. Seek equality of every accessible adaptive transcript law below a cost threshold, followed by a positive total-variation gap for the cheapest selective reset above it. Count the apparatus to isolate the reset, the return channel and the cache. Distinguish the location of a physical memory from any interpretation of its contents.

**Who would measure what.** Experimentalists testing adaptive devices could measure recall of an unpredictable training label after resetting either component. The target is the minimum discriminating intervention cost, beyond the existence of a memory witness.

## 6. Import the stability criterion from feedback control

**What would kill it.** Let an unstable variable saturate at the edge of a finite register. A bounded-moment criterion can then become vacuous. Count overflow as an absorbing failure and test whether a controller that periodically starts over still passes. Charge the information in acknowledgements and the precision of all gains.

**Known starting point.** [Sahai and Mitter, Part I, §III, Theorem 3.3](https://arxiv.org/pdf/cs/0601007) infer a delay-dependent communication reliability requirement from bounded moments of an unstable scalar system for all bounded disturbances.

**Proposed difference.** Give each learner a finite integer reserve with unstable update, bounded correction and an absorbing overflow boundary. Ask for the joint survival frontier as register width grows logarithmically with horizon. Compare independent observation failures to equal one-step error rates with shared outages. Keep worst-case bounded disturbances separate from random innovations. This adds a model of maintenance and cannot by itself constrain systems lacking that instability.

**Who would measure what.** Engineers designing embedded feedback loops could measure the longest tolerable blackout at fixed probability of losing any learner, even when mean packet delivery is unchanged.

## 7. Make the observer pay to detect a reused source of randomness

**What would kill it.** Let the observer choose two widely separated observation times and retain a single comparison bit. This catches simple periodic reuse even if every short contiguous window looks right. Also test whether fresh challenges themselves secretly supply the required randomness.

**Known starting point.** [Cuff, Theorem II.1 and §III.D, equation (39)](https://arxiv.org/pdf/1208.4415) treats synthesis of a prescribed joint law and a weaker objective matching short contiguous windows.

**Proposed difference.** Compare a reversible simulator with a finite prepared seed to an irreversible stochastic device. Condition on interventions. Bound the seed needed to match a noisy adaptive task for every observer with a fixed number of state bits, charged clock, and at most a specified number of reads placed adaptively over the run. Compare with the cost for unrestricted transcript comparison. Equal short-window laws alone would settle neither case.

**Who would measure what.** Researchers validating stochastic hardware could measure the maximum distinguishing advantage as they increase retained bits and selectable sampling times. A seed bound for full transcripts can greatly overstate what a small embedded tester can demand.

## 8. Separate spontaneous maintenance from spontaneous prediction

**What would kill it.** Randomise the map from chemical species to output labels after the readout has been fixed, and separately scramble the temporal order of input pulses. If success survives both controls, look first for a biased target, contemporaneous leakage or an evaluator choosing the best species retrospectively.

**Known starting point.** [Mossel and Steel, §§4–5, Theorem 4.1 and the discussion of constructible sets](https://arxiv.org/pdf/q-bio/0406044) analyse when random catalytic systems contain self-sustaining reaction subsets. A structural existence probability supplies a baseline.

**Proposed difference.** Before drawing the network, fix the food set, kinetic rates, finite molecule cap, dilution, initial ensemble, pulse ports and readout. Ask for the conditional probability of timely prediction of a changing input regularity given autocatalytic closure. Compare independent catalysis to a correlated distribution with the same mean activity. Separate graph existence, ignition from food and success through repeated changes. Price all food, drive and readout.

**Who would measure what.** Origin-of-life modellers could compare the onset of frequent closure with that of successful prediction and recovery under dilution. A difference would concern those ensembles only.

## What remains open

Which candidate survives a matched comparison with a reactive instrument, delegated memory and common faults? Can a sharp lower bound be attained by a uniformly generated controller when the clock, input ports and recovery mechanism are themselves exposed to the stated noise? None of the proposals establishes a physical necessity or an emergence probability.
