# Can error correction itself set a size limit?

D119 · Literature note · 27 December 2026 · AI-assisted review of published work and preprints. No new theorem or device forecast.

**The useful distinction is between how many qubits can be protected and what protecting them costs.** A larger machine can run out of cooling power, reset capacity or time to act on measurement results. Each failure depends on what else scales with the machine. The papers below give no maximum number of qubits independent of the design.

[Foundations 04](../../../papers/foundations/foundations-04/) compares two ways of observing the same noisy state. A useful quantum calculation can end with a single output bit, so its success need never require high Bell evidence. A physical limit on computing would have to survive a change of algorithm, encoding, measurement and correction strategy.

## The strongest geometric constraint in this review

[Baspin, Fawzi and Shayeghi, Definition 25 and Theorem 28](https://arxiv.org/pdf/2302.04317#page=13) consider quantum operations restricted to nearby qubits on a lattice, even granting global, noiseless classical processing. In two dimensions, for fixed positive depolarising noise on every qubit between constant-depth circuit segments, the required ratio of physical qubits $m$ to logical qubits $k$ obeys

$$
 \frac{m}{k}=\Omega\!\left(\sqrt{\log(1/\delta)}\right)
 \quad\text{as }\delta\to0.
$$

Here $\delta$ is the allowed failure in their fidelity criterion. The correction procedure must restore an encoded system entangled with an untouched reference. For example, if the target error is $1/k$, this bound requires at least order $\sqrt{\log k}$ physical qubits per logical qubit. The hidden constant does not give an engineering qubit count. The theorem does not cover every task that ends in a classical answer, nor does it impose a maximum width.

A revealing comparison comes from [Christandl, Fawzi and Goswami, Theorem 3 and the discussion following Theorem 1](https://arxiv.org/pdf/2512.02760#page=12). For polynomial-size circuits of width $x$ with classical inputs and outputs, they give a simulation with $\alpha x+o(x)$ qubits for any fixed $\alpha>1$, at sufficiently low noise in their circuit model. Their threshold can depend on the overhead target. They allow a different connectivity and schedule, including processing blocks in sequence. A constant ratio of qubit counts can coexist with a growing time cost.

## The cost of reading the correction record

Error correction repeatedly measures checks on the encoded information. Their outcomes form the *syndrome*. The classical decoder interprets it to decide how to handle errors. Two clocks matter.

* **Throughput** measures how many rounds the decoder can process per second. If work arrives faster than it can be cleared, the queue grows. Waiting for an answer can itself generate additional rounds to decode.
* **Latency** measures how long a particular decision takes. Many decisions can be in flight together. A high latency can slow an operation that must use the previous answer even when the queue is stable.

[Skoric et al., Fig. 3 and equations (1)–(2)](https://arxiv.org/pdf/2209.08552#page=4) split the record into overlapping time windows and distribute them across processors. Their idealised throughput condition explicitly prices the number of workers. It assumes negligible parallelisation overhead. Communication costs and the delay before the next dependent operation still matter.

[Acharya et al., §V and Fig. 4d](https://arxiv.org/pdf/2408.13687#page=6) illustrate the distinction on a distance-five surface code. Their correction cycle lasted 1.1 microseconds, while latency from receiving the final round in software to returning the correction averaged $63\pm17$ microseconds. Latency stayed roughly constant through runs of up to a million cycles. This shows that the decoder could keep up in that experiment. It excludes feeding the decision back into the logical circuit, and the runs varied duration at fixed code distance.

## Which other resources matter?

**Fresh qubits.** In the noisy reversible model of [Aharonov, Ben-Or, Impagliazzo and Nisan, Theorem 3](https://arxiv.org/pdf/quant-ph/9611028#page=4), the system starts with its full supply of qubits. Under the independent random replacement noise used in their lower bound, maintaining even a small fixed output bias can require circuit size exponential in depth. [Aharonov and Ben-Or, p. 8](https://arxiv.org/pdf/quant-ph/9906129#page=8) explicitly allow newly initialised qubits during fault-tolerant computation. That gives the machine somewhere to put accumulated entropy.

**Cooling.** [Bilokur, Gopalakrishnan and Majidy, Fig. 7 and §VI](https://arxiv.org/pdf/2411.12805#page=7) model a feedback loop. Erasing correction records produces heat, higher temperatures raise the error rate, and correction becomes more demanding. They find both stable and runaway regimes. Their estimates allow scaling if cooling performance can be maintained. Where the record is erased matters. Erasure on an external computer deposits heat elsewhere. Their model does not measure the total power budget of a real facility.

**Shared disturbances.** [Aharonov, Kitaev and Preskill, equations (5)–(6)](https://arxiv.org/pdf/quant-ph/0510231#page=1) allow long-range system and bath interactions. For their pairwise Hamiltonian a sufficiently small sum of interaction strengths touching each qubit, multiplied by gate time, suffices. On a regular $D$-dimensional lattice, power-law decay with exponent greater than $D$ and sufficiently small prefactor can satisfy the condition independently of size. Failure of this sufficient condition leaves the possibility of other protection methods open. [Acharya et al., Fig. 3](https://arxiv.org/pdf/2408.13687#page=5) also report rare correlated events in separate repetition-code measurements. One needs to know what those events do to the logical information before extrapolating them to larger devices.

## What remains open

[Question 3 in §1.2 of Baspin et al.](https://arxiv.org/pdf/2302.04317#page=5) asks whether the square-root overhead can be achieved with the help of classical communication, or the lower bound improved. This is a concrete way to examine whether extra classical processing can substitute for quantum hardware. Compare only constructions with the same locality, noise interval and final fidelity requirement. The targeted search here found no matching resolution. This is a lead for a dedicated search, without an assertion that the problem is still open.

For the observer question, the experimental comparison worth making is to vary code distance and record sustained throughput, delay through the actual feedback step, reset demand, cold-stage heat and logical failures per useful operation together. A plateau in a single benchmark would not identify which resource limited performance.
