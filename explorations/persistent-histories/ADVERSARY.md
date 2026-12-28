# The case against: do lasting records force a classical world?

28 December 2026 · D181 and D194 · Claude, acting as designated adversary. AI argument and arithmetic, with no specialist review. Numbers come from [adversary_check.py](adversary_check.py) (one second, NumPy).

**Verdict.** The programme's main claim is false as stated. A register of many independent bits can stay readable at every gate, with an error as small as you like, while the coherence of a superposition of all its words stays almost perfectly visible. Two explicit circuits do it. The theorem candidate survives both, but it bounds the cost of a trick. It gives no mechanism for classicality.

Notation: $n$ register bits, $T$ layers, $e$ the word error. **Gap** means the acceptance probability on the uniform superposition of all words minus that on their uniform mixture, with the word read at the end.

## Objections, strongest first

### 1. Reliable records and full coherence of the same words coexist

**Circuit A, one gate layer on the register.** Couple bit $i$ to a meter by $\exp(-i\theta X_iY)$ with $\theta=\pi/2n$. On the superposition every $X_i=1$, so the kicks add up and the meter turns fully over. On a basis word each bit flips independently with probability $\sin^2\theta$. Therefore

$$e=1-\cos^{2n}(\pi/2n)\approx \frac{\pi^2}{4n},\qquad \text{gap}=\tfrac12\left(1+\cos^n(\pi/n)\right)\approx 1-\frac{\pi^2}{4n}.$$

At $n=1000$ the whole 1,000-bit word is right 99.75% of the time at every step, and the gap is 0.9975. As $n$ grows both become perfect. One shared meter takes $n$ gates in sequence. A cat-state meter takes a single register layer plus logarithmic ancilla depth. Both checked by state vector.

**Circuit B, patience instead of size.** Turn a control qubit by $\pi/2m$, let it switch on the full "is this the uniform superposition?" test, and repeat $m$ times. On a word the test flips the control's sign, so the turns cancel and the control stays near "off". On the superposition the turns add. The register is scrambled only in the "on" branch, so $e\lesssim(\pi/2m)^2+O(2^{-n})$ after every single gate. At $n=12$, $m=100$: worst word error 0.00073, gap 0.99976. This is the quantum Zeno interrogation of [Kwiat et al., first page](https://arxiv.org/pdf/quant-ph/9909083). [Lin and Lin, Theorem 1](https://arxiv.org/pdf/1410.0932) prove a matching query law: avoiding "explosions" squares the number of queries.

**Which hypothesis fails?** Neither circuit breaks "every word stays readable" or "the word is read at the end". What fails is the smallness of $\sqrt n\,T\sqrt e$. A shows the $\sqrt{n}$ is real. B shows the $T$ is real, up to a logarithm. Whether both are needed at once is open. So at any fixed $e$ persistence cannot force classicality.

**What I concede.** Between two *given* words the gap never exceeds about $\sqrt e$ (objection 4). The circuits collect signal from many words at once.

**For D181.** Circuit A works at logarithmic depth. A real blind read after the coupling does not harm it, because on the superposition the register and meter are then in a product state. With enough idle time afterwards, error of order $1/n$ suffices for a gap of one half. The candidate would make $1/(n\log^2n)$ necessary. Circuit B keeps a gap of 0.52 even with one real read after a random round ($n=8$, $m=20$).

### 2. The hypothesis is either a definition or a loophole

* **Strong version.** Require the later reading to match the original word for every input, including inputs entangled with a reference. That says the reading's effects are diagonal, which is dephasing in other words. At $e=0$ the proof is one line: each step commutes with the word, so dephasing can be moved to the end, where the final read does it anyway. [Walleghem, Theorem 19](https://arxiv.org/pdf/2612.24174) already has the algebraic form: whatever is accessible outside must commute with what is faithfully recoverable inside.
* **Weak version.** Test only on basis words. Objection 1 applies. Tiny flip amplitudes from many words add up on a superposition, and calibration never sees that.

What is left is robustness: local gates have bounded fan-in, so errors avoid the factor $2^{n/2}$. That is a plausible hybrid argument. I have not proved the candidate, and found no counterexample.

### 3. The final read does the work

Keep the word perfectly for every layer, with $e=0$, then apply Hadamards to it. The gap is $1-2^{-n}$. An observer who gives up the record last sees everything. The rest is complementarity.

### 4. For large redundant pointers, persistence adds nothing

A pointer with $N$ copies of one bit has two words, not $2^N$. The end check alone already gives a gap of at most $\sqrt{e(1-e)}$ ([CALIBRATION.md](../record-survival/CALIBRATION.md), formula 2). The $2^n$ problem only arises for many **independent** bits. So the theorem adds nothing about cats and measuring devices, the motivating cases.

### 5. Nobody could check a small enough $e$, and nature does not wait

| Case | Error needed, $1/(nT^2)$ | Reality |
| --- | --- | --- |
| Lab, $n=50$, $T=100$ | $2\times10^{-6}$ | 99.9% per-bit readout gives word error 0.05. The bound exceeds 1 and says nothing |
| Certifying that | $1.5\times10^6$ failure-free runs, per word, per time | There are $2^{50}$ words |
| One bit, one layer per Planck time for $4.35\times10^{17}$ s | $1.5\times10^{-122}$ | About 174 copies suffice *if* errors are independent at 1%. No data could confirm it |

"Every word" cannot be relaxed to an average. Run a destructive test only on words starting with 20 zeros: at $n=50$ the average error is $10^{-6}$, and the gap on superpositions of those words is 1. Correlated copies can share one error, so redundancy need not help ([PHYSICAL.md](../record-survival/PHYSICAL.md), item 5).

Ordinary decoherence acts far sooner. [Schlosshauer, §4.1.2, Table 1](https://arxiv.org/pdf/1911.06282) puts a dust grain in room-temperature light at about $10^{-18}$ s. That needs no observer, memory or audit.

### 6. Other ways round

* **Checks spaced apart, or at known times.** With $\log n$ free layers, erase the word, test and rebuild it. The endpoint error $2(d-1)/d^2$, with $d=2^n$, then suffices.
* **Checks really made.** If the word is actually read on every run, that read *is* dephasing.
* **Postselection.** With probability $e$, do a destructive $X$ test and announce it. Average word error is below $e$, yet on announced runs the coherence is fully visible.
* **Many copies.** With one bit and gap $\sqrt e$, about $2.7/e$ runs settle coherence at 5% error each way. That costs about three bad records in total.
* **Quiet encodings.** A coarse record, another basis or a protected logical qubit leaves other coherence untouched, so "full word recorded" fails. GHZ parity needs an $X$ read of every recorded bit, so "word read at the end" fails.
* **Entangled references and spare ancillas.** Neither breaks it at $e=0$. State it in diamond norm. Circuit B's control shows that ancillas matter at $e>0$.

### 7. Redundancy does not pick one reality either

One state can carry two incompatible observables, each recorded many times over. In the nine-qubit Shor code, logical $Z$ is readable on each of three disjoint blocks and logical $X$ on each of three disjoint "combs". All six records are perfect (check C). [Riedel, Appendix C](https://arxiv.org/pdf/1608.05377) shows this with arbitrary redundancy. Both families can sit there unchanged forever.

Uniqueness needs a further assumption:

* [Ollivier, Poulin and Zurek, Theorem V.2](https://arxiv.org/pdf/quant-ph/0408125): for $N$ environment parts, $R_0(B)R_0(C)>N$ implies $[B,C]=0$ on the support of $\rho_S$. With a reference qubit as $S$, the square Shor code has $R^2=N$, exactly on the boundary.
* Riedel, Main Result: compatible if no observable "pair-covers" another, meaning no two of its records together touch every record of the other. His corollary assumes a length scale he calls unexplained.

Locality does the selecting, not persistence.

## What it says about the big questions

| Question | Honest answer |
| --- | --- |
| Definite outcomes | **No.** A dephased state still contains every branch. A bound between two density matrices selects nothing. |
| Born rule | **No, assumed.** $e$, the gap and trace distance are all Born probabilities. |
| Observer-relative reality | **Only as different menus of measurements.** Two observers with perfect records in *disjoint* regions cannot hold incompatible facts about one system (Ollivier et al., Lemma V.3). |
| Arrow of time | **No.** Reverse the gates and the bound is the same. Making a record needs a blank register, so the low-entropy start is put in by hand. [Strasberg et al., §III.B](https://arxiv.org/pdf/2304.10258) find decoherent branches with entropic arrows either way, or none, and call the branching arrow "pure convention". |
| Spacetime | **No.** Give each causal diamond an algebra. Smaller diamonds have smaller algebras, and spacelike ones commute. That is just restriction, with the geometry as input. |

The nearest serious spacetime idea is published. [Bousso and Susskind, §2.4](https://arxiv.org/pdf/1105.3796) treat whatever leaves a causal diamond as the preferred environment. The boundary does the work there, without record-keeping.

## Is there a non-trivial resource-limited version?

I found no model where *keeping a history* is the restriction that hides the coherence.

* **Causality.** A photon that has left cannot be caught. But that is ordinary decoherence, and a mirror placed in advance defeats it.
* **Shallow circuits.** Bounded fan-in and depth below $\log n$ cannot see $n$-body parity. An observer with more time can, records or not.
* **No phase reference.** This hides coherence until a reference is supplied.
* **The observer's own memory.** For one bit, keeping it and testing its phase clash as $\sqrt{e(1-e)}$. True, and known. For many-bit memories objection 1 returns.

If the theorem holds, fixing $n$, $T$ and $e$ with $nT^2e\ll1$ does exclude every local circuit. But $e$ is the observer's own standard, and nothing in physics yet sets it.

## The strongest objection

**A record that is almost perfect at every moment need not hide a superposition of many words.** With 1,000 independent bits, one gentle shared nudge reveals the coherence of the whole superposition while the full word stays 99.75% readable throughout. More independent bits make this *easier*. Demanding intact records on superposed inputs too turns the claim into the definition of dephasing.

## What survives

1. **A cost law, if proved.** Seeing coherence while words stay readable at every layer needs roughly $nT^2e\gtrsim1$. Circuits A and B show each factor is needed separately, up to logarithms.
2. **A near answer to D181.** At logarithmic depth the needed error falls like $1/n$, up to logarithms. At an endpoint-only check it is exponentially small. The upper half is explicit here. The lower needs the theorem's proof.
3. **A clear negative.** Persistence, redundancy and verifiability together do not imply classicality. Something must be added: local records, a leak nobody can recover, or an actual read.
4. **Three questions to keep apart**: could be read, is read, and is held outside the tester's control ([SEALED.md](../record-survival/SEALED.md)). Being readable is too weak. A read before the test, or a sealed copy, suppresses coherence whatever the size or time.

**Left open.** Is $nT^2e\sim1$ reachable with both factors at once, or is the true threshold $e\sim1/(n+T^2)$? Is there a physical reason for a floor on $e$ that an observer cannot choose?

**Reach of this check.** I opened every paper linked here on 28 December 2026. One quick search found no paper with this cost law, which is not a full prior-art search.
