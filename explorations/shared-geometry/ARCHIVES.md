# What the two readers actually keep

D197 · OpenAI Codex · 28 December 2026. A construction and adversarial checks for [P24](FREEZE.md). Standard quantum mechanics throughout. [Prior work on records](PRIOR-RECORDS.md) and [timing](PRIOR-PATHS.md).

**What would defeat the inference?** Reproduce the final records and the phase verdict without any return journey. A source told the deadline, routes and capture flags in advance can do this. First copy the word only to the arms designated late, then set the flag, then copy to the arms designated returned. The final joint state is identical to the prescribed circuit, since that circuit undoes all timely copies before setting the flag. This defeats verification by final contents alone. It need not reproduce independent inspections at release or arrival. A ranging experiment needs trusted ports.

## One actual pair of histories

Fix a finite directed acyclic circuit. An event is a designated writing port. Its order is directed reachability, including paths through omitted ports. At a port apply an instrument with operators $K_x$, $\sum_x K_x^\dagger K_x=I$. A dilation writes $\sum_x K_x|\psi\rangle|x\rangle$ into a fresh pointer. Controlled XORs into blank registers copy its **basis value** to the enabled readers. Use a separate presence bit so a zero word can be detected. For passive observation keep the pointers untouched or use only controls diagonal in their words. A classical capture choice at each port can have any joint law across readers. Independence conditional on position in [the volume calculation](VOLUME.md) is extra.

A concrete implementation with at most $N$ ports assigns opaque distinct tags by a random injection into a fixed pool of size $M\ge N$. For each reader forward the union of its ancestor tags down every edge, adding the current tag only on capture. Store the incoming set with each captured tag. By induction over the circuit these sets give precisely the two induced orders, even across misses. They can cost $O(N\log M)$ bits per edge per reader and $O(N^2\log M)$ bits per archive. Budget for the traffic, including transmission to a common future comparator, or provide the relations by separate trusted calibration. The forwarding network assumes the reachability it labels. It cannot discover all physically possible signalling paths.

For geometry release only the two induced orders and tag matches. Word checks can occur privately. Shuffle the lists, pad traffic and hide internal slots, counters, rejected attempts and timing. Any fixed number of visible tags is uniform without replacement regardless of the number missed. A finite cap cannot implement an unbounded Poisson draw exactly. Counting overflow as a separate output changes the ideal law by at most its probability, by coupling runs up to overflow. Publicly observable empty slots would change the experiment.

* **Consistency.** Check the matches are one-to-one and that matched words and comparisons agree. This suffices for a common labelled partial order. Identify matches and take transitive closure of the union. A path leaving one list and coming back traverses the other between matches. Agreement replaces that excursion by a comparison in the first list. Thus no new internal comparison or cycle is possible. This least extension can leave exclusive pairs unordered even if they were related in the apparatus. Two unmatched singleton lists allow either order or neither.
* **Probability.** For fixed actual settings the joint law is $\mathrm{tr}[(P_a^A\otimes P_b^B)\rho_{AB}]$ for the two final archive projectors. Earlier readings of untouched classical controls can be deferred to these records. Trace out private logs, including any internal decisions to skip writes. A coherent choice of write time that is later erased falls outside this reasoning ([D194, Theorem 3](https://github.com/andrew-scorchsoft/physics/blob/d0cd3326/explorations/persistent-histories/THEOREM.md)). An external list of all possible events plays no role in the inference.
* **Counterfactuals.** Separate experiments can each report a fair opposite pair for $XY,YZ,ZX$ by routing one fair bit and its complement according to the selected pair. The singles agree. No three bits are pairwise opposite. A common law for alternative settings would require nonnegative weights on joint assignments reproducing **each** context. Matching actual records supplies no such guarantee. Two copies of one faulty clock can also agree exactly.

## A timed coherence check

In the passive P24 models the three nonempty mark intensities coincide pointwise after doubling the second source rate. Independent Poisson marking therefore gives identical visible processes, hence identical induced histories for the same underlying order and independent identical word marks. A hidden event changing later outcomes would require a separate argument. A scheduled input gives a denominator. Even repeated basis pulses with both presence bits read can detect the different miss probabilities. The phase test additionally asks what coherence can reach a specified output.

Let $S$ be the enabled arms and $D_T$ the arms admitted by the return deadline. Start the clock at simultaneous release of the outward copies, after writing and transporting them. Use trusted classical flags independent of the input, known phases, lossless reversible transport, a retained source, no prior test of the input and no side channel into the flag circuit. The passive untouched pointer is now the source itself. A separate permanent pointer would spoil the test. Trace out **everything** outside its reach. If $S\setminus D_T$ is nonempty, an orthogonal full-word tag remains outside. Every off-diagonal source term then vanishes for the local test. Otherwise inverse XOR leaves the source intact. The coherent input $|u\rangle=|+\rangle^{\otimes3}$ and $I/8$ pass $P=|u\rangle\langle u|$ with probabilities 1 and $1/8$ in this second case. No effect can exceed their difference since $P-I/8$ has positive trace part $7/8$. Hence

$$
G(T)=\tfrac78\Pr(S\subseteq D_T).
$$

This is optimal for the stated cut. Pre-shared entanglement independent of the input cannot undo the identical marginal in the blocked case. Later sorting by remote results changes the scored observable.

| Admitted arms | I | II |
| --- | ---: | ---: |
| Neither | 7/64 | 63/128 |
| A only | 7/16 | 21/32 |
| B only | 7/32 | 35/64 |
| Both | 7/8 | 7/8 |

The two middle rows apply at steps 1 and 2 for opposite placements. Dividing by $7/8$ gives, respectively down the table, $p_{00},p_{00}+p_{10},p_{00}+p_{01},1$. The differences recover the four capture probabilities if moving the arms preserves the law.

On basis input $x$ the instrument has branches $P|x\rangle$ and $(I-P)|x\rangle$. Correct readout has probability $(1/8)^2+(7/8)^2$, so the source and rewritten copies err **together** with probability $7/32$. Conditional on a pass the error is $7/8$. Late copies retain $x$ perfectly. A returned cell can be blank during the test. These are [endpoint](../record-survival/CALIBRATION.md) scores. A permanent full copy gives zero gap at every step.

## What the clock and auditor must pay for

* A return hop takes $\Delta$ and carries three qubits. Parallel arms of lengths 1 and 3 cost up to 12 qubit-hops back, plus outward distribution, storage, classical controls and later comparison. Close the input gate at $T\Delta$ and isolate later arrivals. A stronger check would choose the shutter time privately after outward launch and before the earliest possible admission. Verify release and isolation separately.
* For one explicit local schedule charge duration $\tau$ per layer of disjoint H, X, controlled NOT or Toffoli gates. Reserve two layers of three parallel XORs each for initial writing and two for undo. Apply H then X across the source, compute the AND of two bits into a blank scratch bit and combine it with the third by a second Toffoli into a blank flag. The flag is set at $T\Delta+6\tau$ including undo. Uncompute scratch, reverse X and H, then use two layers to rewrite. The words are ready at $T\Delta+11\tau$. Pad unused slots. Charge readout separately. Measuring all Fourier bits would disturb the words more. With no shutter, even the next return may beat the physical flag unless $6\tau<\Delta$. Faster gates, earlier processing or another output location change the timing question.
* On separate hidden basis trials choose a uniform one of $K$ eligible checkpoints and read there, ending the trial. For each word, the mean error over slots is the audit failure probability $f$, so the worst slot error is at most $Kf$. Zero failures in $m$ independent audits gives the one-sided upper limit $1-\alpha^{1/m}$ for $f$ at confidence $1-\alpha$. Split the error budget for simultaneous bounds. This needs the same prefix up to inspection. It gives no trajectory between checks. Keeping a perfect audit copy on a phase trial itself kills the gap.
* For $m$ independent shots per hypothesis, the difference of pass frequencies deviates by $b$ in a specified direction with probability at most $\exp(-mb^2)$ by Hoeffding's inequality. If each pass probability has systematic error at most $\eta$, the early midpoint decision has margin $b=49/256-2\eta$ when positive. Count losses explicitly. Simulation tolerance is no laboratory error budget.

## How the inference fails outside this apparatus

A normalised inaccessible tag $|E_x\rangle$ leaves the specified projector gap $\sum_{x\ne y}\mathrm{Re}\langle E_y|E_x\rangle/64$ after otherwise ideal undo. One perfectly copied bit with no other leak gives $3/8$, all three give zero. For an imperfect sealed decoder use the [F08 bound](../record-survival/SEALED.md) only with its diagonal marginal hypothesis. Random dephasing can mimic an absent return. Calibration trials need the same capture behaviour as passive events to estimate passive efficiency.

A remote laboratory can instead measure each copy in the Hadamard basis and send its three outcome bits. Each result $z$ contributes phase $(-1)^{x\cdot z}$, removable using the XOR of the messages before setting the flag. This destroys the remote records and charges measurement, classical propagation and correction. It can attain the same gap without any quantum return. Even a verified jump therefore times access under a specified protocol. It does not measure a unique path length or spacetime metric.

**Open experimental distinction.** With bounded timing jitter and unobserved phase drift, which additional independently switched controls can separate a delayed return from an available but dephased one?
