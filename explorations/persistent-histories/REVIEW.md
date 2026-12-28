# Hostile review of THEOREM.md

28 December 2026 · Claude, acting as a separate referee. I read only `THEOREM.md`, `circuits.py` and F08's formula. No specialist has checked this. My code is [review_check.py](review_check.py) and shares nothing with `circuits.py`.

**Overall.** The main inequalities are right. **Theorem 3 as written has a counterexample** and needs one more assumption. Three other places need a stated condition, and one summary sentence says the wrong thing. The factor 2 in the corollary can't be removed.

| Statement | Verdict |
|---|---|
| Lemma 1 | Correct |
| Lemma 2 | Correct for disjoint gates. Needs a line for measured results that steer several gates |
| Theorem 1 | Correct |
| Corollary, factor 2 | Correct, and 2 is the best constant. "Q maximised over words" needs a condition |
| Sharpness, both examples | Correct. One summary sentence is wrong |
| Theorem 2 | Correct. Define $e$ |
| Theorem 3 | **Wrong as written.** Correct after fix 1 |
| Theorem 4 | Correct after fixes 2 and 5 |
| D181 bounds | Correct for the unaudited circuit. Audited version and crossover need rewording |

## Required fixes

**1. Theorem 3: when a cell gets written must not be a secret.** Take one cell and a control qubit in $(|0\rangle+|1\rangle)/\sqrt2$. Step 1 writes "1" if the control is 0. Step 2 writes "1" if it is 1. No written entry ever changes, so $Q=0$ and $W=0$, and the cell always ends as "1". Unwatched, the control stays in its superposition. Watched, the reading after step 1 shows whether the cell is still blank, and that destroys the superposition. The distance is 1/2 and the theorem says 0. (Not reading blank cells doesn't help, because the watcher learns which cells there were to read.)

The proof breaks at "they occupy orthogonal subspaces". Two histories that differ only in write time can end as the same cells.

*Fix:* assume that which cells are written at each step is fixed in advance, **or decided only by entries already written**. Two histories then first differ in an actual entry and stay orthogonal. A circuit that decides off the record must also write "nothing written at this step" as an entry.

With that added, the proof works. Other worries are fine:

* *A gate that writes new cells and changes old ones.* Let $P_\alpha$ act on old cells only and use $B=\sum_\alpha(1-P_\alpha)GP_\alpha$. At most $c(G)$ terms meet at each final value of the old cells, whatever is written in the new ones. The sum over new entries $\beta$ stays coherent in $\sum_\alpha P_\alpha GP_\alpha$, as it should. If the choice of cells depends on the history, "the old cells" differ between histories. Then define $c(G)$ as the largest number of histories $\alpha$ that can lead to one full pattern $y$ that doesn't extend $\alpha$.
* *Reading old cells coherently* is diagonal in them, so it costs nothing. Reading them in another basis is a change and is counted.
* *Blankness* isn't really used. A cell is just part of $A$ until its scheduled write.
* *Partial watching* is right, provided the log cells are never altered later.

**2. Measured results that steer gates.** The setting postpones measurements and calls everything unitary. But one result can steer many gates in one layer. Once postponed, those gates share a control and aren't disjoint, so Lemma 2 doesn't literally apply. *Fix:* apply the lemma separately for each value of the control, since the layer is a product for each one, and let $C$ be the largest $\sum_jc_j$ over the values. Theorems 1 and 2 survive unchanged. In **Theorem 4** the influence count $b$ must include classical messages. Otherwise shared entangled pairs plus messages carry out distant gates in constant depth. F08's flag then fits on a block of $k$ qubits in $O(\log k)$ layers on any grid, far beyond $\tau^D$. State "no classical signalling outside the light cone". Shared entanglement alone does no harm.

Resetting, measuring in another basis, or swapping out a record qubit is a gate with a fresh ancilla and has $c=1$ per qubit. That is covered.

**3. "Q maximised over words".** This is right only if the circuit never acts on the reference and every other wire starts in a fixed state. If $A$ takes a quantum input, or gates touch $r_x$, then $Q$ depends on $r_x$ and the maximum must include it. For fixed $p$ and $r_x$ nothing changes. Entangled ancillas are fine.

**4. "How many wrong words each step could write" is the wrong way round.** $c(G)$ counts how many words can turn into the **same** word. These can differ: `fanin` builds a permutation gate on 6 words where one word can become 5 others, yet no word has more than 2 sources. Say "how many different words each step could turn into the same word".

**5. Smaller repairs.**

* Theorem 2 uses $e$ without defining it. Say $e=\max_s\varepsilon_s^2$.
* Theorem 4 needs a check at the final layer too, when $\tau$ doesn't divide $T$.
* On audits: averaging $\beta_s+\varepsilon_s^2/2$ over the audit time gives *averaged gap* $\le(2\sqrt C+1)T\sqrt{\bar e}+\bar e/2$, where $\bar e$ is the mean error over audit times. This is the unaudited bound exactly. The text should say that it is the averaged gap that is bounded.
* The averaged gap of the weak-pulse circuit is $1-O(1/C)-O(1/n)$. It needs the pulse placed early and idle layers afterwards.
* The $1/(nT^2)$ law is matched by *repeated* pulses, and the text never shows that these survive a random audit. They appear to. In my simulation with four record qubits and eight rounds, one random audit cuts the averaged gap from 0.94 to 0.40. Idling for as long again after the pulses raises it to 0.67. Either add that argument or say that the general law is for unaudited runs.
* "Until $T$ is of order $2^{n/2}/\sqrt n$" is only known up to the factor $\log n$, because the circuit needs $K\sim2^{n/2}/\sqrt n$ rounds of $O(\log n)$ layers.

## The factor 2 is needed

Put $n$ record qubits in the uniform state and use a clean meter. Apply $J$ weak gates $\exp(-i\theta X_1Y_c)$. Then, only if the meter reads 1, apply $(2|u\rangle\langle u|-1)X_1$ to the word. Here $W=J+d-1$ and $Q\simeq J\theta^2$. The meter turns by $+J\theta$ on the coherent input and by $-(1-2/d)J\theta$ on a basis word. So the distance is $(2-2/d)J\theta$ against $\sqrt{WQ}\to J\theta$ for $J\gg d$ and $J\theta\ll1$. The ratio tends to 2 as $d$ grows.

This also beats $\sqrt{WQ}+Q/2$ in small circuits: by 1.13 with two record qubits and five gates, and by 1.57 with three qubits and $J=30$. With four qubits and $J=1000$ the ratio is 1.86, which is 0.93 of the stated bound $2\sqrt{WQ}+Q$. The reason is that correcting a flagged error moves the dephased run away from the watched run too.

So constant 1 is right for watched against unwatched and constant 2 for coherent against dephased. The two sharpness examples happen to give 1 for both.

## What I checked by hand

* **Lemma 2.** $C$ is the word-diagonal part of $U$. $K_j^\dagger K_j$ has the stated product form. The sum telescopes. Gates with $c=0$ have $B_j=0$. Two-record gates give 3 per pair, so $3n/2$ holds for odd $n$ as well.
* **Theorem 2.** The recursion holds term by term. The cross terms vanish because $\alpha_T(x)$ and $b_T(x)$ lie in different words.
* **Theorem 4.** $B_r^\dagger B_r=\frac14(2-U^\dagger Z_rUZ_r-Z_rU^\dagger Z_rU)$ lives on the backward light cone and commutes with $Z_r$. That gives $2^{b-1}$. The averaging step is right, because composing the single-qubit averages gives exactly $\sum_xP_xUP_x$. The converse is right for $b'\le n$, with word error $2(d'-1)/d'^2$ where $d'=2^{b'}$.
* **F08.** Its formula does give $F_d^2\simeq(d-1)e$.

## Numerics

* `lemmas`: found the worst input exactly (an eigenvalue) for random layers, including partial swaps with ancillas, word-controlled gates and two-record gates. Worst constants were 2.9998 for bound 3, 2.0000 for 2, and 3.89 for 4. No violation. Two brick layers on four qubits gave 4.6, against 128 from Theorem 4.
* `search`: nine runs of 75 seconds with random restarts and evolutionary search, up to 3 record qubits, 3 ancillas and 6 gates. Starting weights and reference vectors varied too, and $Q$ was steered from near 0 to 0.6. The largest ratios were 0.9997 for Theorem 1, 0.503 for the corollary and 0.37 for Theorem 2. This search is weak: it missed the 0.93 example above. For the inequalities, the proofs carry the weight.
* `sharp`: both examples reach ratio 1 to four figures at small angle, and $Q$ matches.
* `pulses`: word error at every sub-layer, including mid controlled-$H$, for 2 to 6 record qubits and up to 128 rounds. It never exceeds $\pi^2/(16nK^2)+2/2^n$, and errors don't build up with rounds.
* `clock`: the Theorem 3 counterexample, distance 0.5.

I found no evidence on whether $2\sqrt C+1$ in Theorem 2 is the best constant. The text rightly doesn't claim it.

## Second pass

28 December 2026, same referee, on the revised `THEOREM.md`. I also read `BLIND.md` §§2–5 and `BLIND-WATCHED.md` §§1, 4 and 6. New checks are the `pairs`, `continuous` and `steered` modes. I didn't check the "known already" paragraph, since I ran no literature search.

| Item | Verdict |
|---|---|
| Setting, steered gates | Right bound, but the reason given isn't quite a proof (fix A) |
| Theorem 3 | Correct when the schedule is fixed or decided by entries. **The escape clause is still too loose** (fix B) |
| "The 2 is needed" | Correct |
| Pair couplings | Correct for even $n$ (fix C) |
| D181, $c_2/(Cn\log_2n)$ | Correct |
| Audited paragraph | The bound is correct. The matching circuit needs rewording (fix D) |
| Theorem 4, messages | Correct |
| Continuous time | Correct, and it can be made stronger (fix E) |

**Fix A.** Theorem 1 can't be applied "for each value of the result", because the watched and unwatched runs give those results with different probabilities. Say instead: "apply Lemmas 1 and 2 for each value and keep the results in a log. Then $W$ is the largest total along any sequence of results." This holds. A gate's $c_j$ depends only on earlier results, so Cauchy–Schwarz can be done separately for each full sequence. The later gates preserve the norms, and the sum is at most $W_{\max}Q$. For Theorem 2, $C$ is the largest layer sum over all values.

**Fix B.** Suppose the entry "nothing written now" goes into one shared cell at whichever step nothing was written. A control in superposition makes step 1 write "1" and step 2 write "nothing", or the reverse. Both histories end the same, so $Q=W=0$ and the distance is again 1/2 (`steered`). Say: "**Each such step has its own cell, fixed in advance, and always writes there whether or not it wrote anything else.**" With that, two histories first differ in an entry of the same cell and the proof is complete. The bracketed definition of $c(G)$ for varying schedules is right.

**The factor 2.** I checked §4 line by line. The return term costs at most 1 per gate because the $P_xv$ are orthogonal. The last gate has none. The worst example works, including its fixed cost of $2n-1$ one-qubit-touching gates. It agrees with my own circuit.

**Fix C.** Circuit B's proof is right. Products over different pairs are uncorrelated, so the variances add. The CZ gates are diagonal in the word, so they don't affect it. Say "for even $n$" (or leave one qubit out). The depth assumes the final bit comes from single-qubit measurements with their parity worked out afterwards, which this setting allows.

Numerically, the logical-$Y$ gap is exactly 0.5 in all five cases below. The worst word error at any layer, against $\pi^2/(8nt)$, is:

| $n$ | $t$ | Worst error | Bound |
|---|---|---|---|
| 4 | 1 | 0.271 | 0.308 |
| 4 | 2 | 0.141 | 0.154 |
| 6 | 1 | 0.188 | 0.206 |
| 6 | 2 | 0.098 | 0.103 |
| 6 | 3 | 0.065 | 0.069 |

All words have the same error. The lower limit and the ratio of order $C\log n$ are right too.

**Fix D.** "A fraction $O(1/C)$ of the gap is lost" is true for the *one weak pulse* and gives only $e\le c/n$. Pair couplings reach $c_2/(Cn\log_2n)$ by spending a fixed fraction of the run on pulses, and an audit during them does cost signal. Their gap is also exactly one half, with nothing to spare. The scaling still holds: use $\theta=\pi/(tn)$, twice the angle, with $t=\lfloor\delta C\log_2n\rfloor$, then idle. The unaudited gap is at least $1-\pi^2/(2nt)$, the error at most $\pi^2/(2nt)$, and the averaged gap at least $1-\delta-O(1/C)-O(1/(nt))$. That uses only that an audit during the pulses never gives a negative gap, which held at every audit time I ran. In BLIND §5, the audited upper bound is right, and so is Circuit C, which it relies on. Its circuit gives $\frac12-O(e')$, just under one half. Running it in the first quarter instead of the first half repairs that.

**Theorem 4.** The message condition is what was missing. The $O(\log b')$ claim is right by gate teleportation, with the entangled pairs shared in advance.

**Fix E.** Theorem 5's proof is right. As written, $\eta$ must bound *all* of $H$, including the surroundings' own Hamiltonian, which could be huge. That isn't needed. Move to the frame that rotates with the record-preserving part of $H$. This commutes with every reading and leaves $W_H$ unchanged. So **$\eta$ need only bound the part of $H$ that changes the record.** In 60 random models with two record and two ancilla qubits, record-preserving parts up to norm 30 and 4 to 256 looks, the distance never exceeded 0.85 of this stronger bound. Also say that $T/\tau$ is a whole number, that $W_H$ counts changes possible at any time in the run, and that $D$ "need not shrink" as $\tau\to0$ (it can be zero). Report $W_HQT/\tau$ when comparing different machines.

**Late addition.** Theorem 5 (imperfect records) appeared in `THEOREM.md` while I was finishing. I read its proof by hand only and found no error: the polar form, $\|\sqrt G-1\|\le\|G-1\|$, Gershgorin and the one-at-a-time replacement all hold. I ran no numerics on it and didn't check what it says about Strasberg's paper. It inherits fix B through Theorem 3. Say that $e^{(k)}$ may be a joint basis of all $N$ copies, so reading it can need a collective measurement.
