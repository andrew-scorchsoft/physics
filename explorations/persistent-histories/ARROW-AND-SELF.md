# Which way does memory point, and can it test itself?

28 December 2026 · Claude · Part of [this investigation](README.md), following [record-survival](../record-survival/README.md). Short proofs, unrefereed, with no specialist check. Run [arrow_check.py](arrow_check.py) for the numbers.

**Short answers.** Keeping a record gives no direction of time. Something blank, or known, must be supplied at one end. Nobody, inside or outside, can end up with both a sharp record of *which* outcome occurred and a sharp verdict on coherence between outcomes. Tests at the permitted times cannot tell a record that lasted from one wiped and perfectly rebuilt in between.

## A. The arrow of time

### What is already known

* **KNOWN.** [Norton 2000, §§4–5](https://sites.pitt.edu/~jdnorton/papers/memory.pdf) builds a reversible chart recorder. With no set-up condition it allows memories of the past and "anticipations" of the future equally. A blank chart at one *initial* time favours the past.
* **KNOWN.** [Wolpert and Kipper, §§3–5](https://arxiv.org/pdf/2309.10927) sort memories into three types. Two are time-symmetric. The third needs a "ready state", which need not have low entropy. They give "no formal proof" that this type only concerns the past.
* **KNOWN, under an assumption.** [Mlodinow and Brun, §III](https://arxiv.org/pdf/1310.1095) align memory with the thermodynamic arrow by requiring it to work for many states and survive small disturbances. But their condition 4 "is a reflection of our assumption that there exist a thermodynamic arrow of time".
* **KNOWN.** [Rovelli, §§II–III](https://arxiv.org/pdf/2003.06687) derives traces from a past temperature difference.
* **FALSE as a general claim.** [Maccone's argument](https://arxiv.org/pdf/0802.0438) that entropy decreases always erase the memory of them. [Jennings and Rudolph](https://arxiv.org/pdf/0909.1726) give a three-qubit counterexample.
* **KNOWN.** [Schulman](https://arxiv.org/pdf/cond-mat/9911101) already simulates two weakly coupled systems with opposite entropy arrows by fixing one at the start and the other at the end. [Zeh, §§1–2](https://arxiv.org/pdf/physics/0306083) accepts the logic but calls it unrealistic, because records spread. See also [Gell-Mann and Hartle, §§III–IV](https://arxiv.org/pdf/gr-qc/9304023) and [Hartle, §IV](https://arxiv.org/pdf/gr-qc/0403001), on a robot that remembers the future.
* **The serious exception.** [Barbour, Koslowski and Mercati](https://arxiv.org/pdf/1409.0917) find that typical Newtonian *N*-body solutions with zero energy and angular momentum have a midpoint, with structure and local records growing away from it on both sides. They impose no special initial state. [Lazarovici and Reichert](https://arxiv.org/pdf/1809.04646) discuss the measure of typicality this needs. The finite results below do not refute it.

### Persistence is time-symmetric

**PROVED (elementary).** Prepare word $x$ as $\rho_x$ and run steps $U_1,\dots,U_n$. Suppose readout $E^{(k)}_x$ on register $R$ has error $e_k$ after step $k$. Let $\Theta$ be time reversal, acting separately on each register. Start the reversed circuit from $\Theta\rho_x^{(n)}\Theta^{-1}$ and use readouts $\Theta E^{(k)}_x\Theta^{-1}$. Each trace is unchanged, so the errors are the same in reverse order. "Readable at every step" holds forwards exactly when it holds backwards.

**PROVED (standard reciprocity).** Give the whole finite system a maximally mixed state, with reversible dynamics $\Theta U\Theta^{-1}=U^\dagger$. For $\Theta$-invariant projectors $P$ on the world and $Q$ on the memory,

$$\Pr(P\text{ at }0,\,Q\text{ at }t)=\tfrac1N\operatorname{tr}(QUPU^\dagger)=\tfrac1N\operatorname{tr}(PUQU^\dagger)=\Pr(Q\text{ at }0,\,P\text{ at }t).$$

The memory says exactly as much about the later world as about the earlier one. **So persistence alone gives no arrow.** Requiring records to be *extended* needs unused room at one end, as counted below.

### Two observers facing opposite ways

**PROVED by construction, and simulated.** A 14-bit world is scrambled reversibly. At each of eight steps one world bit, "event $k$", is copied by controlled-NOT into cell $k$ of Alice and of Bob.

* **Boundary data.** Alice's cells are all 0 at the start. Bob's are all 0 at the finish. That is 16 constraints on 30 bits. Equivalently, Bob starts already correlated with the events.
* **Result.** At every moment Alice holds every past event exactly and no future one. Bob holds every future event and no past one. Alice's entropy climbs from 0 to 8 bits while Bob's falls from 8 to 0. The total stays at 14.
* **Robustness is symmetric too.** Redraw the world at the start and Alice stays perfect while Bob drops to 50%. Redraw it at the finish and the roles swap. So robustness picks an arrow only after you say which end is held fixed.
* **What it adds.** This is Norton's blank chart with Schulman's two-ended conditions, in exact form. Bob's cells satisfy Wolpert and Kipper's Definition 3 with the time labels reversed. So reversible dynamics alone cannot supply their missing proof.

**Loops.** Also fix the world bit at the start, and let Bob's record influence the event. If the world does the opposite of what Bob's record says, **no** history fits. If it does the same, two do. [Schulman](https://arxiv.org/pdf/cond-mat/0102014) already found both kinds of case. In 200 random linear two-way couplings both sets of records stayed exact (**NUMERICAL**). Linear examples are kind, since all-zeros always fits.

### What must be supplied

**How good can one copy be?** **PROVED.** Take $d$ equally likely words held in a $d$-level source that must still hold them perfectly afterwards. The memory has dimension $D$ and starting eigenvalues $\lambda_1\ge\lambda_2\ge\dots$. With $k=\lfloor D/d\rfloor$, the best average reading accuracy over all unitaries is

$$F=\sum_{j\le k}\lambda_j+\left(\tfrac Dd-k\right)\lambda_{k+1}.$$

*Proof.* A preserved source forces, up to relabelling, $|x\rangle\otimes\tau\mapsto|x\rangle\otimes U_x\tau U_x^\dagger$. For any readout $\{P_x\}$, von Neumann's trace inequality bounds each success by $\sum_j\lambda_jp_{xj}$, with $p_{xj}$ the ordered eigenvalues of $P_x$. These lie in $[0,1]$ and total $D$ over all $x$. Filling the largest $\lambda_j$ first gives $F$. To attain it, give each word $k$ private dimensions holding $\lambda_1,\dots,\lambda_k$. Hold $\lambda_{k+1}$ in one of $d$ evenly spread vectors (a harmonic frame) in the leftover $D-dk$ dimensions. ∎

**KNOWN core.** For unbiased measurements with thermal pointers and $d\mid D$ this is $C_{\max}$ in [Guryanova, Friis and Huber, Eq. (5)](https://arxiv.org/pdf/1805.11899). [Cesário and Debarba, Theorem 3](https://arxiv.org/pdf/2503.16646) make it a guessing probability. Allowing any spectrum and any $D$ is a small extension.

**How many perfect copies?** **PROVED.** Suppose $K$ separate registers, the source included, all end up perfectly readable, starting from a pure source and a memory of rank $r$. Then $r\le D/d^{K-1}$, and this is reached whenever $d^{K-1}$ divides $D$. In bits, **each extra perfect copy uses up $\log_2d$ bits of blankness.**

*Proof.* For word $x$ let $a_i(x)$ be the rank of register $i$'s final state, and let everything left over have dimension $E$. Perfect reading makes the supports in register $i$ orthogonal, so $\sum_xa_i(x)\le\dim A_i$. Unitarity gives $r\le E\prod_ia_i(x)$. Hölder's inequality then gives $d\,(r/E)^{1/K}\le(\prod_i\dim A_i)^{1/K}$, so $d^Kr\le dD$. A permutation of basis states attains it when the division is exact. ∎

[Debarba, Huber and Friis, Theorem 1](https://arxiv.org/pdf/2403.07660) already rule out ideal redundant copies in full-rank memories. We found no earlier statement of this exact count, but it is a short step from theirs.

Three warnings about circularity:

* **A blank memory already contains the asymmetry.** The formulae price it without explaining it.
* **"Blank" means "known".** A fully mixed memory records perfectly for a reader who knows its value at *some* other time. If that time is later, it is a record of the future.
* **Moving needs nothing.** A swap puts the word in any memory, however noisy, and empties the source. Only having it in two places costs blankness.

## B. Can an observer test itself?

**PROVED (known trade-off, short proof).** Take a bit. Run *any* single protocol whose final classical output includes a guess $\hat b$ and a verdict. Let $e\le\frac12$ be the average error of $\hat b$ on the two definite inputs. The probability that the verdict says "coherent" then differs, between the equal superposition and the equal mixture, by at most $\sqrt{e(1-e)}$.

*Proof.* Pull the outputs back to effects $M_{\hat bv}$ on the input. The gap is $|\mathrm{Re}\sum_{\hat b}(M_{\hat bv})_{01}|$, and is the same for either verdict. Positivity gives $|M_{01}|\le\sqrt{M_{00}M_{11}}$. Sum over verdicts and use Cauchy–Schwarz: twice the gap is at most $\sqrt{(1-e_0)e_1}+\sqrt{e_0(1-e_1)}\le2\sqrt{e(1-e)}$. ∎

The proof never says who owns what. It is [F08's](../record-survival/SEALED.md) two-label curve, and a form of the joint-measurement limit for [qubit effects](https://arxiv.org/pdf/0802.4167). With more labels, reach matters a great deal. In F08's 1,024-word example a tester who controls the record scores 99.95%, against 52.26% when a witness is out of reach.

| Arrangement | What it can hold at the end | Status |
| --- | --- | --- |
| External tester, exact record kept elsewhere | Record yes, coherence no. Recoverable and exported information must commute: [Walleghem, Theorem 19](https://arxiv.org/pdf/2612.24174). | KNOWN |
| Friend's note says *whether* she knows, not *which* | The note survives and full interference is visible. [Deutsch, pp. 34 and 37](https://boulderschool.yale.edu/sites/default/files/files/Deutsch.pdf) says part of the memory "is necessarily erased". | KNOWN |
| Self-tester with a verdict register | Memory matches the system **and** the verdict is right with certainty, if each is checked alone. Reading the memory first cuts the pass rate to 1/2. | KNOWN, reproduced |
| Memory erased for the test, then rebuilt | Start with a definite outcome, test, then read: the match is 50%. A rebuild helps only if a copy survived, and that copy spoils the test. | PROVED from the bound |
| Sealed backup | Same as the external record. A perfect one makes the gap zero. | KNOWN |
| Outcome split between two people | Neither knows it alone. If both shares are out of the tester's reach, the gap is still zero. | PROVED: treat them as one record |

The third row is Albert's 1983 automaton, as described by [Breuer 1995, §3.3](https://cqi.inf.usi.ch/qic/Breuer95.pdf). Breuer's own theorem is that no observer can distinguish *all* states of a system properly containing it.

**Is inside different from outside?** Not once the registers are listed. What matters is whether the record lies within the test's reach, and whether it is read again afterwards. A private copy outside spoils the joint test. One inside need not, because the test acts on it.

**Agreement now is not evidence of the same outcome earlier.** Under the assumptions of [Allard Guérin et al., Theorem IV.1 and §V.B](https://arxiv.org/pdf/2009.09499), earlier and later readings cannot in general share a joint distribution. Even where the test leaves the state unchanged, the memory flips half the time. [Baumann and Brukner](https://arxiv.org/pdf/2305.15497) show that a friend aware of such a change would conflict with no-signalling.

## C. Lasted, or rebuilt?

Fix the registers $R$ and times $t_1<\dots<t_n$ at which anyone may intervene. The process tensor, or comb, $\Upsilon$ lists the statistics of every possible set of interventions there.

**Proposition.**

1. **KNOWN.** Two mechanisms agree under every such test, including adaptive ones with entangled probes, exactly when their $\Upsilon$ agree. See [Chiribella, D'Ariano and Perinotti, Theorem 3 and Eq. (38)](https://arxiv.org/pdf/0904.4483) and [Pollock et al., Theorem 2](https://arxiv.org/pdf/1512.00589), who note that the underlying unitaries are not unique.
2. **PROVED.** Every $\Upsilon$ has one mechanism in which $R$ is untouched between $t_k$ and $t_{k+1}$ apart from its given dynamics, and another in which $R$ is blank for part of that interval.

*Proof of 2.* Take any mechanism. Between access times, swap $R$ with a blank register in the inaccessible part, then swap back. The two swaps multiply to the identity, so every later global state is unchanged. ∎

Hence "it lasted" is not a function of $\Upsilon$. The swap leaves no trace *anywhere*, so widening access afterwards does not help. We found no earlier statement phrased for records, but it follows directly from known results.

* **Not decidable.** A word sits in $R$ with a backup in $B$. Subtract $B$ from $R$, leaving it blank, then add it back. The final state is identical.
* **Decidable by adding a time.** Read $R$ during the gap. For $d$ equally likely words a blank matches with probability $1/d$. If the blank lasts a fraction $f$ of the run, one check at a uniformly random time catches it with probability $f(1-1/d)$.
* **Decidable by adding a place.** An eraser that dumps the old copy into heat leaves evidence there.
* **Decidable by asking for coherence.** A memory that was read and rebuilt from the classical answer differs from a coherent one. For $d$ levels an entangled probe sees a gap of $1-1/d$. Words alone show none. [Rosset, Buscemi and Liang](https://arxiv.org/pdf/1710.04710) develop faithful tests of this kind. They certify that quantum information got through, not which carrier held it.

## What this rules out, and what is left

**Ruled out.** An arrow of time from record persistence alone. Certifying literal persistence from any finite list of access times. "Internal observer" as an extra physical resource.

**Left open.**

1. How short can an undetected blank be for a memory of bounded energy and coupling, and how often must one then check? Only a limit like that turns finite checks into evidence of persistence.
2. Can opposite-facing observers survive when both have dissipative memories *and* talk? Our memories never dissipate.
3. In the *N*-body model, what plays the part of the blank memory in the count above?

**Search, 28 December 2026.** Web and arXiv for memory arrows, two-time boundary conditions, records of the future, mixed-pointer copying, self-measurement, friend's memory, comb dilations and memory certification. Closest papers opened. Not opened: Wolpert 1992, Albert 1983, Peres 1984, Dalla Chiara 1977, and a preprint on an "evidential arrow" that refused access. Nothing here meets the project's bar for a step forward in physics.
