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
