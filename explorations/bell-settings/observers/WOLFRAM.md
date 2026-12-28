# Does the cost of observing cancel quantum parallelism?

27 December 2026 · AI-assisted, no specialist review · Status labels as in `RESULTS.md`.

## What was claimed

Wolfram, [*Observer Theory*, section "The Cost of Observation" (2023)](https://writings.stephenwolfram.com/2023/12/observer-theory/):

> "if the observer tries to 'come to a conclusion' about what actually happened, they have to 'knit together' all those threads of history"

> "the number of 'elementary equivalencings' will have to be at least comparable to the number of 'elementary branchings'—making it seem that the 'effort of observation' will tend to be at least comparable to reduction of effort associated with parallelism"

His [2021 update](https://writings.stephenwolfram.com/2021/04/the-wolfram-physics-project-a-one-year-update/) calls this "the preliminary indication is that at least at a formal level, quantum computers aren't going to come out ahead."

Gorard, [*Some Quantum Mechanical Properties of the Wolfram Model*, Complex Systems 29 (2020), §2.4, p. 561](https://content.wolfram.com/sites/13/2020/07/29-2-2.pdf), makes a different argument. He predicts that "following appropriate coarse-graining (i.e., following the application of a Knuth–Bendix completion)... P = BQP", but adds that this "presumes that the computational complexity of the completion procedure itself is negligible". He says a rigorous proof "will be explored more fully in a future publication". On 27 December 2026 we found no such publication on arXiv, in Complex Systems or on the project's Q&A pages. The [Q&A answer on quantum computation](https://www.wolframphysics.org/questions/quantum-mechanics/how-does-quantum-computation-work-within-the-context-of-your-models/) only restates the mapping between Turing machines and multiway systems. We did not find the title "Quantum computation in the multicomputational paradigm". The two arguments differ. Gorard says the observer's completion turns the computation classical. Wolfram says completion costs about as much as the parallelism saves.

## Earlier critiques

Searched 28 December 2026 (web, arXiv). We found no published refutation of the 2023 cost-of-observation argument itself.

- Aaronson's thesis, [*Limits on Efficient Computation in the Physical World*, arXiv:quant-ph/0412143](https://arxiv.org/abs/quant-ph/0412143), Chapter 12, answers Wolfram's earlier scepticism about quantum computing in *A New Kind of Science* (2002, p. 771). It argues that the "long-range threads" Wolfram uses for Bell violations break his own causal and relativistic invariance. That is a different argument from the 2023 one.
- Samir Varma, [*The Only Thing a Quantum Computer Is Good At Is Being One*](https://samirvarma.substack.com/p/the-only-thing-a-quantum-computer) (Substack, 17 August 2026), section "The Case Against My Own Case", treats the observer-cost question as an unresolved test that Wolfram's framework must pass. He does not call it false.
- Wolfram's own wording is hedged: "putative quantum computers", "making it seem". So W1 below is our literal reading, not a claim he states as proved.

Refuting W1 uses only textbook facts: a BQP algorithm ends by measuring one qubit. It is a clarification of what the argument would need, not a significant result.

## 1. Precise versions

Let $n$ be the number of qubits and $G$ the number of gates. Count every cost: preparation, gates, error correction, measurement and classical post-processing.

* **W1 (literal, branch count).** The observer's cost is at least of the order of the number of branches. A branch is a nonzero computational-basis term of the final state, so a state can have up to $2^n$ of them.
* **W1′ (literal, branching events).** The observer's cost is at least of the order of the number of branching gates.
* **W2 (complexity form).** For every decision problem, the total cost of a quantum solution is at least polynomially related to the best classical cost. This is essentially BQP = BPP, with all physical costs counted.
* **W2-query.** The same claim in the black-box query model, with the readout and decision included.
* **W3 (certification form).** Checking that a quantum device did its task costs as much as classical simulation.
* **W4 (single-thread observer).** An observer who turns each copy of a system into classical records before touching the next copy needs exponentially more copies than an observer with quantum memory.
* **W5 (stepwise completion, Gorard's construction).** The observer equivalences every branch as it is created, so the branch register is dephased after each gate.

## 2. Tests against established results

**W1 is FALSE.** Under standard quantum mechanics, reading out a BQP decision means measuring one qubit. Example: Aaronson and Ambainis, [arXiv:1411.5729](https://arxiv.org/pdf/1411.5729), Proposition 6 with $k=2$ and Theorem 1. During the run the state has up to $N=2^n$ branches. The algorithm makes one query, uses $O(n)$ gates, and ends by measuring a single control qubit in the $\{|+\rangle,|-\rangle\}$ basis. Any classical randomised algorithm needs $\Omega(\sqrt N/\log N)$ queries.

*Proposition (PROVED, elementary).* Let $C$ be any cost of observation that the observer can reduce by applying gates first: $C(U\psi)\le C(\psi)+|U|$, where $|U|$ is the gate count of $U$. Suppose $C(\psi)\ge f(B(\psi))$, where $B$ counts branches. Then $f(2^n)\le C(|0^n\rangle)+n$. *Proof:* $H^{\otimes n}|0^n\rangle$ has $2^n$ branches and costs $n$ gates to undo. ∎ So the bound can grow at most like $\log B$. Branch count also depends on the basis chosen. It does not measure quantum advantage: stabilizer circuits produce exponentially many branches, yet a classical computer simulates them in polynomial time ([Aaronson and Gottesman, arXiv:quant-ph/0406196](https://arxiv.org/abs/quant-ph/0406196)).

**W1′ is true but harmless.** If observation costs about one operation per branching gate, the total cost is $O(G)$. A constant-factor overhead cannot cancel an exponential gap. Wolfram's inference needs W1 for its premise and W1′ for its plausibility. In the multiway picture, branches that merge again are interference, and the algorithm's own gates do that "knitting".

**W2 is OPEN, and FALSE in two restricted models.** The threshold theorem keeps error correction polylogarithmic, under its noise assumptions ([Aharonov and Ben-Or, arXiv:quant-ph/9906129](https://arxiv.org/abs/quant-ph/9906129), as used in [COMPUTATION.md](../scale/COMPUTATION.md)). So physical overheads do not change whether a problem is solvable in polynomial time. **W2-query is FALSE**, by the result above, unconditionally, with the readout counted. Its constant-depth analogue is also FALSE unconditionally. [Bravyi, Gosset and König, arXiv:1704.00690](https://arxiv.org/abs/1704.00690) give a problem that constant-depth quantum circuits solve with certainty, while classical bounded fan-in circuits need depth logarithmic in $n$. In general, W2 implies polynomial-time classical factoring. Refuting it would prove BPP ≠ BQP. Neither is in reach.

Interpreting the answer does not rescue W2. Shor's factors are checked by multiplication. [Mahadev, arXiv:1804.01082](https://arxiv.org/abs/1804.01082) gives a polynomial-time classical verifier for any efficient quantum computation, assuming learning with errors is hard for quantum computers.

**W3 is TRUE for sampling tasks only.** For random circuit sampling, the cross-entropy test needs ideal output probabilities. Computing them takes time growing like $2^n$ for the Schrödinger method ([Arute et al., Supplementary Information, arXiv:1910.11333, §X.G](https://arxiv.org/pdf/1910.11333)). At full size that experiment checked only by extrapolating from patch and elided circuits. The claim that classical computers cannot pass the test is conditional ([Aaronson and Chen, arXiv:1612.05903](https://arxiv.org/abs/1612.05903)). With a constant noise rate per gate, noisy random circuit sampling in the anti-concentration regime has a polynomial-time classical algorithm ([Aharonov et al., arXiv:2211.03999](https://arxiv.org/abs/2211.03999)). This is the case closest to Wolfram's intuition. It is a property of sampling tasks, not of quantum computation in general.

**W4 is TRUE and KNOWN.** Predicting all Pauli expectations of an $n$-qubit state takes $\Omega(2^n)$ copies without quantum memory ([Chen, Cotler, Huang and Li, arXiv:2111.05881, Theorem 1.2](https://arxiv.org/abs/2111.05881)). It takes $O(n)$ copies with two-copy measurements ([Huang, Kueng and Preskill, arXiv:2101.02464](https://arxiv.org/abs/2101.02464)). Testing purity needs $\Omega(2^{n/2})$ copies without memory (Theorem 1.3), but $O(1)$ copies with the SWAP test. [Huang et al., arXiv:2112.00778](https://arxiv.org/abs/2112.00778) observed the gap on 40 qubits. This is the precise sense in which an observer "like us" pays exponentially. It applies to quantum data arriving from outside. It does not apply to a computation where the processor itself is the coherent memory and only one bit is read.

**W5 is TRUE but empty.** Measure the computational basis after every gate and the register stays a basis string. Each gate on $k$ qubits then acts as a classical random step with $2^k$ outcomes, so the process is classically simulable (PROVED, elementary). With partial dephasing at rate $\eta$, the simulation of [Aharonov and Ben-Or, arXiv:quant-ph/9611029](https://arxiv.org/abs/quant-ph/9611029) is efficient above one constant and exponential below another. Below the threshold, fault tolerance is possible. So Gorard's conclusion holds exactly when completion is forced at every step. That turns the question into a physical one about noise rates, which the threshold experiments in COMPUTATION.md address. An observer allowed arbitrary non-physical "equivalencing" goes the other way. Postselection gives PostBQP = PP ([Aaronson, arXiv:quant-ph/0412187](https://arxiv.org/abs/quant-ph/0412187)). A precise version must therefore restrict the observer to physical (CPTP) operations, and then a final readout costs $O(1)$.

## 3. Five levels of access

| Adjacent pair | Separating example | Status |
|---|---|---|
| In the global state vs observable in principle by this observer | $\Phi^+$ vs $\Phi^-$, observer holds qubit A only: both reduced states are $I/2$ | PROVED, elementary |
| Observable in principle vs accessible with limited copies or joint control | All-Pauli prediction: $\Omega(2^n)$ copies without quantum memory, $O(n)$ with it (CCHL Thm 1.2; HKP) | KNOWN |
| Accessible with few copies vs accessible in polynomial time | Pseudorandom states ([Ji, Liu and Song, arXiv:1711.00385](https://arxiv.org/abs/1711.00385)), $2^\lambda$ keys, $n\ge\lambda+2$ qubits: projecting onto the support of the keyed mixture (rank $\le 2^\lambda$) accepts it with probability 1 and accepts one Haar-random copy with probability $\le 2^{\lambda-n}$. No polynomial-time algorithm distinguishes them with polynomially many copies if quantum-secure one-way functions exist | rank bound PROVED, elementary; hardness conditional, KNOWN |
| Accessible in polynomial time vs useful advantage | Clifford circuits: efficient quantum preparation and readout, efficient classical simulation | KNOWN, unconditional |

[Aaronson, arXiv:1711.01053](https://arxiv.org/abs/1711.01053) shows the copy and time levels really are separate. Shadow tomography needs only $\tilde O(\varepsilon^{-4}\log^4 M\log D)$ copies, but that procedure is not efficient in general. The [pseudoentanglement paper, arXiv:2211.00747](https://arxiv.org/abs/2211.00747) gives the same separation for entanglement.

## 4. Verdict

* **False:** W1, and Wolfram's inference as written. Measuring one qubit does not undo $2^n$ branches, and any cost that respects composing with gates can grow at most like $\log B$. W2-query and its constant-depth analogue are false unconditionally.
* **True and already known:** W3 for sampling, W4 for observers without quantum memory, and W5 for completion at every step. Each is a real cost of observation. None applies to a coherent computation that reads out one bit.
* **Genuinely open:** W2, which amounts to BPP versus BQP plus whether fault tolerance holds physically at scale. No observer-cost argument inside standard quantum mechanics can settle it. Wolfram's suggestion is therefore either false (W1), already known (W3 to W5), or a restatement of an open problem (W2). Only the last is a prediction: it implies no scalable advantage on a checkable task such as factoring.

**A theorem worth trying?** We found none that is both open and in reach here. The best-posed candidate is W4 restricted to Bell tests. Take an observer who must record each pair classically before the next, against one with $k$ qubits of quantum memory. What is the most Bell evidence per pair as a function of $k$? This builds on F03 and F05. It would be killed if the single-copy ceiling already equals the collective ceiling. F02's half-bit bound for independent settings suggests it does not, but that must be checked. The CCHL tradeoff (their Theorem 1.4, on bounded quantum memory) is the closest published result. We have not searched for this Bell version, so it is not yet a claim.

## What remains open

* Is there a sharp memory-versus-evidence tradeoff for Bell tests, as above? It needs a full search first.
* For dephasing at every step at rate $\eta$, where exactly does efficient classical simulation give way to fault tolerance? This is a known gap. We did not check how far recent work has narrowed it.
* Can "elementary equivalencing" in the multiway model be given a definition that does not depend on the basis? Without one, W1 cannot even be stated in that model.
