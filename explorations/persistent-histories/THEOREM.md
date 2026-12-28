# The price of seeing interference while a record stays readable

28 December 2026 · D181 and D194 · Claude, lead derivation. Two agents given only the question reached the same bounds: [unwatched](BLIND.md) and [watched](BLIND-WATCHED.md). A [hostile referee](REVIEW.md) found one false statement in the first version, now [corrected and kept below](#what-the-referee-changed). No specialist has checked it. Born probabilities are assumed throughout.

**What is known already.** The skeleton of Theorem 1 is not ours. [Mulherkar, Lemma 8](https://arxiv.org/pdf/2609.04503) splits a run by first detection and uses Cauchy–Schwarz to get (chance at the end) ≤ steps × (chance of ever being caught), for one fixed target. [Lin and Lin, (A.8)–(A.10)](https://arxiv.org/pdf/1410.0932) have the same kind of sum for a quantum bomb tester, and the slow rotations that match it. Cryptographers' "one-way to hiding" lemma has it for a marked set, with gap at most $\sqrt{(d+1)P[\text{Find}]}$ for $d$ rounds of queries ([Czajkowski et al., Theorem 10](https://arxiv.org/pdf/1904.11477), after Ambainis, Hamburg and Unruh). [The search](PRIOR-PERSISTENCE.md) found no earlier example for a record of unknown content, where the count becomes the fan-in $W$ below, or of Theorems 2 to 5 and the matching circuits. For Theorem 5 the method is ordinary telescoping.

## Setting

A record register $R$ has orthogonal word projectors $P_x$ with $\sum_xP_x=1$. Everything else, including any reference system, is $A$. A circuit applies gates $G_1,\dots,G_N$. Measurements and resets can be postponed using fresh ancillas, so gates are unitary. If a measured result steers several gates at once, keep the results in a log and apply the lemmas below for each value. Then $W$ is the largest total along any one sequence of results, and in Theorem 2 $C$ is the largest layer sum over all values. This holds because a gate's $c_j$ depends only on earlier results, so the Cauchy–Schwarz step can be done separately for each sequence. The initial state is

$$\Psi=\sum_x\sqrt{p_x}\,\psi_x,\qquad \psi_x=|x\rangle_R|r_x\rangle|0\rangle ,$$

with any weights $p$ and any unit reference vectors $r_x$. At the end $R$ is read in the word basis and anything may be done to $A$. The last reading is what makes this a test that **keeps** the record.

* **Watched run.** $R$ is also read at the start and after every gate, and the readings are logged. $Q$ is the probability that the logged word ever changes.
* **Unwatched run.** The same circuit with no reading until the end.

**Fan-in.** For a gate $G$ let $c(G)=\max_y\#\{x\neq y:P_yGP_x\ne0\}$, the largest number of different words it can turn into the **same** wrong word. A gate touching $m$ record qubits has $c\le2^m-1$. A gate that only uses record qubits as controls has $c=0$. Let $W=\sum_jc(G_j)$.

**Lemma 1.** Write $B=\sum_x(1-P_x)GP_x$. For any vector $\phi$, $\|B\phi\|^2\le c(G)\sum_x\|BP_x\phi\|^2$.

*Proof.* $P_yB\phi=\sum_{x\ne y}P_yGP_x\phi$ has at most $c(G)$ nonzero terms. Apply Cauchy–Schwarz and sum over $y$. ∎

## Theorem 1 · Watched against unwatched

**The final states of the two runs, with $R$ read, differ in trace distance by at most $\sqrt{WQ}+Q/2$.** The number of words does not appear.

*Proof.* Let $C_j=\sum_xP_xG_jP_x$ and $B_j=G_j-C_j$. Put $a_j=C_j\cdots C_1\Psi$. Each $P_xa_j$ equals $\sqrt{p_x}\,C_j\cdots C_1\psi_x$, the unnormalised state of the watched run when the word was $x$ throughout. The probability that the watcher first sees a change at gate $j$ is therefore $q_j^2=\sum_x\|B_jP_xa_{j-1}\|^2$, and $\sum_jq_j^2=Q$. Telescoping,

$$E:=G_N\cdots G_1\Psi-a_N=\sum_jG_N\cdots G_{j+1}B_ja_{j-1},\qquad
\|E\|\le\sum_j\|B_ja_{j-1}\|\le\sum_j\sqrt{c_j}\,q_j\le\sqrt{WQ}.$$

The unwatched output is $\mathcal D(|a_N+E\rangle\langle a_N+E|)$, where $\mathcal D$ is the final reading. The watched output is $\mathcal D(|a_N\rangle\langle a_N|)+\tau$ with $\tau\ge0$ and $\mathrm{tr}\,\tau=Q$. Since $\|a_N+E\|=1$ and $\|a_N\|\le1$, the trace norm of the difference is at most $2\|E\|+Q$. Halve it. ∎

**Layers.** Suppose the watcher looks only after each layer $U=\bigotimes_jG_j$ of disjoint gates. The same result holds with the same $W$. Replace Lemma 1 by the following, with $C=\bigotimes_jC_j$ and $K=U-C$.

**Lemma 2.** $\|K\phi\|^2\le(\sum_jc_j)\sum_x\|KP_x\phi\|^2$ for each $\phi$.

*Proof.* $K=\sum_jK_j$ with $K_j=(\bigotimes_{i<j}G_i)\otimes B_j\otimes(\bigotimes_{i>j}C_i)$. By Cauchy–Schwarz with weights $c_j$ (terms with $c_j=0$ vanish), $K^\dagger K\le(\sum c_j)\sum_jc_j^{-1}K_j^\dagger K_j$. Let $\mathcal P(M)=\sum_xP_xMP_x$. Lemma 1 says $B_j^\dagger B_j\le c_j\mathcal P(B_j^\dagger B_j)$. Unitarity and $\mathcal P(C_j^\dagger B_j)=0$ give $\mathcal P(B_j^\dagger B_j)=1-C_j^\dagger C_j$. So
$\sum_jc_j^{-1}K_j^\dagger K_j\le\sum_j1\otimes(1-C_j^\dagger C_j)\otimes\bigotimes_{i>j}C_i^\dagger C_i$,
which telescopes to $1-C^\dagger C=\mathcal P(K^\dagger K)$. ∎

With one- and two-qubit gates a layer has $\sum_jc_j\le3n/2$, so $T$ layers give $W\le3nT/2$.

**Corollary (does the record hide a definite past?).** Apply the theorem to $\Psi$ and to each $\psi_x$. The unwatched runs from $\Psi$ and from the dephased input $\sum_xp_x|\psi_x\rangle\langle\psi_x|$ have the same watched run and the same $Q$. Their distance is at most $2\sqrt{WQ}+Q$. References were allowed, so this also bounds the difference as channels, with $Q$ maximised over words, provided the circuit never acts on the reference and every other wire starts in a fixed state.

**The 2 is needed.** Correcting a flagged error can push the dephased run away from the watched run in the opposite direction. A circuit with many weak leaks and one correction inside the flagged branch approaches $2\sqrt{WQ}$ ([proof](BLIND-WATCHED.md), §4, and [independently](REVIEW.md)). So the constant is 1 for watched against unwatched and 2 for coherent against dephased.

**Leading constant.** Theorem 1 can't be improved as $Q\to0$ at fixed $W$, in two different ways.

* *Many small gates.* Put a cat state $(|0^n\rangle+|1^n\rangle)/\sqrt2$ on controls and apply $\prod_j\exp(-i\theta X_jZ_{c_j})$ for $T$ layers. Here $W=nT$, $Q=1-\cos^{2nT}\theta\simeq nT\theta^2$. From the uniform word state every $X_j=1$, and the cat state turns through $2nT\theta$. In the watched run, when no change is seen it does not turn at all. The distance is $nT\theta$ to leading order, equal to $\sqrt{WQ}$.
* *One global gate.* Let $u$ be the uniform word state and rotate a clean meter by a small angle $\vartheta$ only on $u$. Then $W=d-1$ with $d=2^n$ and $Q=\sin^2\vartheta\,(d-1)/d^2$ up to terms of higher order. [F08's endpoint formula](../record-survival/CALIBRATION.md) at small error reads $F_d(e)^2\simeq(d-1)e$, the same law with $W=d-1$.

So the exponential factor in F08 and its absence behind a sealed witness are two ends of one rule. **What matters is how many different words each step could turn into the same one, added over the steps.**

## Theorem 2 · A word that is readable at every step, with nobody watching

Now let $e_s(x)$ be the probability that reading $R$ after layer $s$ of the unwatched run on input $x$ gives a wrong word, and $\varepsilon_s^2=\sum_xp_xe_s(x)$. Put $e=\max_s\varepsilon_s^2$ and let $C$ bound the sum of the $c_j$ in each layer.

**The final reading distinguishes $\Psi$ from its dephased version with trace distance at most**

$$\beta+\varepsilon_T^2/2,\qquad \beta=(2\sqrt C+1)\sum_{s=1}^T\varepsilon_s\ \le(2\sqrt{3n/2}+1)\,T\sqrt e .$$

*Proof.* Write $V_s$ for the first $s$ layers, $\alpha_s(x)=P_xV_s\psi_x$, $b_s(x)=(1-P_x)V_s\psi_x$. For a family $f(x)$ put $S[f]=\sum_x\sqrt{p_x}f(x)$ and $|||f|||^2=\sum_xp_x\|f(x)\|^2$, so $|||b_s|||=\varepsilon_s$ and $\varepsilon_0=0$. For layer $U$,
$b_{s+1}(x)=(1-P_x)U\alpha_s(x)+Ub_s(x)-P_xUb_s(x)$. Apply $S$. The last term has orthogonal pieces, so its norm is at most $\varepsilon_s$. The first is $K S[\alpha_s]$. By Lemma 2 its norm is at most $\sqrt C\,|||(1-P_x)U\alpha_s|||\le\sqrt C(\varepsilon_{s+1}+\varepsilon_s)$. Hence $\|S[b_{s+1}]\|\le\|S[b_s]\|+\sqrt C(\varepsilon_{s+1}+\varepsilon_s)+\varepsilon_s$, and $\|S[b_T]\|\le\beta$. The coherent output is $\mathcal D(|S[\alpha_T]+S[b_T]\rangle\langle\cdot|)$. The dephased one is $\sum_xp_x|\alpha_T(x)\rangle\langle\alpha_T(x)|$, which is $\mathcal D(|S[\alpha_T]\rangle\langle\cdot|)$, plus a positive term of trace $\varepsilon_T^2$. Conclude as in Theorem 1. ∎

**This separates two effects.** No audit happens in the runs being compared. The loss of interference comes from the record being readable, not from an auditor's disturbance. If an audit does happen after layer $s$, the same bound with $T$ replaced by $s$ applies, whatever the circuit does afterwards.

**The final reading is essential.** Hold the word perfectly, then apply Hadamards to it at the very end. The gap is $1-2^{-n}$ with $e=0$. The theorem is about keeping the record, not about having kept it until now.

## Theorem 3 · Histories written along the way

Let $R$ consist of cells that are scheduled to be written at certain steps. **Which cells are written at a step is fixed in advance or decided only by entries already written.** A step that decides on other grounds must have its own cell, fixed in advance, and always write there whether or not it wrote anything else. The watched run reads all written cells after each step. $Q$ is the probability that an entry already written is ever seen to change. In $c(G)$ count only changes of entries already written.

**The unwatched and watched runs, with all cells read at the end, again differ by at most $\sqrt{WQ}+Q/2$, whatever the number of possible histories.**

*Proof.* Index the unnormalised watched branches by the history $\alpha$ written so far, $a_j(\alpha)$. Two different histories first differ in an entry of the same cell, because the schedule depends only on earlier entries. They therefore occupy orthogonal subspaces of the written cells. A step sends $a_{j}(\alpha)$ to $\sum_\beta P_{\alpha\beta}Ga_j(\alpha)$, where $\beta$ is any new entry, plus $(1-P_\alpha)Ga_j(\alpha)$, where $P_\alpha$ acts on the old cells only. The first part is the watched branch with no change. Sum the second over $\alpha$. At fixed final value $y$ of the old cells at most $c(G)$ histories contribute, so Lemma 1 applies. The rest is Theorem 1. A step controlled by written cells is block diagonal in them and adds nothing to $c$. (If the choice of cells varies with the history, let $c(G)$ be the largest number of histories $\alpha$ that can lead to one full pattern not extending $\alpha$.) ∎

**Why the condition is there.** Let a qubit in superposition decide whether the entry "1" is written now or one step later. No entry ever changes and the final record is always "1", so $Q=W=0$. Yet looking in between reveals whether anything has been written, and that destroys the superposition. The runs differ by 1/2. Writing "nothing yet" in one shared cell doesn't help, because both histories then end with the same entries. *When* a record appeared is itself a fact, and it has to be on the record.

Copying a reading into a separate log is itself a step with $c=0$. So any pattern of partial watching is also within $\sqrt{WQ}+Q/2$ of the fully watched run. The statistics of all recorded events are then close to those of one ordinary probability distribution over histories, the watched one, and leaving out a reading changes the others by at most $2\sqrt{WQ}+Q$. This is approximate Kolmogorov consistency, including for adaptive experiments. **It covers only questions put to the records.** Unrecorded quantum systems in $A$ can stay as quantum as they like. A per-step triangle inequality already avoids the number of histories if each step's disturbance is bounded on *every* input ([prior art](PRIOR-HISTORIES.md)). What this adds is a bound from what a watcher would actually see.

## Theorem 5 · Imperfect records add over events, not over histories

Now let the records themselves be imperfect. Event $k$ has $m_k$ outcomes, given by projectors $\Pi^{(k)}_i$ on anything except a fresh fragment $F_k$, which has dimension at least $m_k$. It is written as $V_k=\sum_i\Pi^{(k)}_i\otimes|\xi^{(k)}_i\rangle_{F_k}$ with unit vectors satisfying $|\langle\xi^{(k)}_i|\xi^{(k)}_j\rangle|\le B_k$ for $i\ne j$. Any unitary steps may come between the events, and they may depend on earlier records.

**There is an orthonormal basis $e^{(k)}_i$ of record states for each event such that the following holds. Let the ideal circuit write $e^{(k)}_i$ in place of $\xi^{(k)}_i$, and let $Q$ and $W$ refer to it as in Theorem 3. Then the real unwatched run and the ideal watched run, with every record read in its basis at the end, differ in trace distance by at most**

$$\sum_k(m_k-1)B_k+\sqrt{WQ}+Q/2 .$$

*Proof.* Let $A=\sum_i|\xi_i\rangle\langle i|$, so $G=A^\dagger A$ is the matrix of overlaps. Take the polar form $A=O\sqrt G$ with $O$ an isometry, and put $e_i=O|i\rangle$. Then $\|A-O\|=\|\sqrt G-1\|\le\|G-1\|\le(m-1)B$, the last step by Gershgorin's theorem. The difference between the two writing steps is $\sum_i\Pi_i\otimes(A-O)|i\rangle=(1\otimes(A-O))\sum_i\Pi_i\otimes|i\rangle$, an isometry followed by $A-O$. Its norm is at most $(m-1)B$. Change the events one at a time. The final vectors differ by at most $\sum_k(m_k-1)B_k$, and so does the trace distance. Theorem 3 does the rest. ∎

If nothing disturbs the fragments after they are written, $Q=0$ and only the sum is left. The ideal watched run has an ordinary probability for every history. So adding up over an unread event, or leaving out a check, changes any other statistics of the records by at most twice the bound.

**Why this matters.** Take $L$ events with $m$ outcomes and $N$ independent copies of each, so $B=b^N$. A total error $\delta$ needs only $N\ge\ln(L(m-1)/\delta)/\ln(1/b)$ copies, which grows as $\log L$. If records are judged by a single look at the end, a count of histories can't be avoided. [Strasberg](https://arxiv.org/pdf/2610.09845) bounds the sum-rule violation by $\tfrac12\sum_{x\ne x'}\sqrt{p_xp_{x'}}B\le m\max B$ for $m$ alternatives (39), and asks for many more fragments than the number of possible histories when there are several events (§V.B). F08's circuit shows that a factor of this kind is needed there ([check](SIDEWAYS.md)). **What removes it is knowing that each record was made in its own place and then left alone.** The comparison is between different assumptions, not a correction of that paper. Records here are pure states of the fragments. When a fragment is many copies, $e^{(k)}$ may be a joint basis of all of them, so reading it can need a collective measurement. Mixed or shared fragments are open.

## How close to optimal is Theorem 2?

*One weak pulse.* Use the cat state above with one layer and $\theta=\pi/(2n)$. The uniform state flips the cat's phase. On a basis word the error at every layer is at most $1-\cos^{2n}\theta\le\pi^2/(4n)$. The gap is $\tfrac12[1+\cos^n(\pi/n)]\to1$. Depth is $2\lceil\log_2n\rceil+O(1)$.

*Pair couplings.* The [blind derivation](BLIND.md) (Circuit B) does better at small depth. For even $n$, couple different pairs of record qubits in each of $t\le n/2$ layers. Each layer flips different pairs, so flip probabilities add while the phase on the uniform state builds up. A gap of one half then needs only $e\le\pi^2/(8nt)$ in $\lceil\log_2n\rceil+t+2$ layers.

*Repeated pulses.* Let $w=\exp(-i\eta X_{\rm tot}Y_c)$ with $X_{\rm tot}=\sum_jX_j$ and a clean meter $c$. Let $s$ flip the sign when $c=1$ **and** some $X_j=-1$. Then $w\,s\,w\,s$ equals $\exp(-2i\eta nY_c)$ on the uniform word state and the identity on every other $X$ pattern. While $s$ is computed the word is disturbed only in the branch $c=1$, which a basis word enters with probability at most $n\eta^2$. After $K$ rounds with $4\eta nK=\pi$ the meter has flipped on the uniform state, with gap $1-2^{-n}$. The word error at every layer is $O(1/(nK^2)+2^{-n})$ and the depth is $T=O(K\log n)$. [Gate-level simulation](circuits.py).

**D181.** For a gap of one half in $T=C\log_2n$ layers, with $C$ large and fixed, the smallest per-word error satisfies

$$\frac{c_1}{C^2n\log_2^2n}\ \le\ e\ \le\ \frac{c_2}{Cn\log_2n}.$$

F08's endpoint error, about $2/2^n$, is nowhere near enough. At that error the gap is at most of order $\sqrt n\,\log n\;2^{-n/2}$. For longer circuits the threshold is $1/(nT^2)$ up to logarithms, until $T$ is of order $2^{n/2}/\sqrt n$, again up to logarithms. There F08's endpoint limit takes over.

*With one real audit at a uniformly random layer in every run*, let $\bar e$ be the word error averaged over the audit times. Averaging the bound over those times gives an averaged gap of at most $(2\sqrt C+1)T\sqrt{\bar e}+\bar e/2$. So the lower limit on $e$ is unchanged. For the upper one, use the pair couplings at twice the angle for $\lfloor\delta C\log_2n\rfloor$ layers and then idle. An audit during the pulses can destroy the signal and a later one doesn't, so the averaged gap is at least $1-\delta-O(1/C)-O(1/(nt))$ while the error keeps the same scaling. The [blind note](BLIND.md), §5, proves the same for long circuits.

## Theorem 4 · How often must someone look?

Require readability only after every $\tau$-th layer and after the last. Let $b$ be the largest number of record qubits, counting itself, that can influence one record qubit within $\tau$ layers. Classical messages count as influence. Then Theorem 2 holds for the $\lceil T/\tau\rceil$ windows with $\sqrt C=n\,2^{(b-1)/2}$.

*Proof.* Let $U$ be a window and $B_r=U-\sum_bP^r_bUP^r_b$ the part that flips record qubit $r$. $B_r^\dagger B_r$ commutes with $Z_r$ and acts on at most $b$ record qubits, so $\|B_r\phi\|\le2^{(b-1)/2}(\sum_x\|B_rP_x\phi\|^2)^{1/2}$ by the argument of Lemma 1. Removing flips one qubit at a time gives $K=\sum_r\Lambda_{<r}(B_r)$. Here $\Lambda_{<r}$ averages conjugations by $Z$ on the qubits before $r$. These only change phases of words, so $\|\Lambda_{<r}(B_r)\phi\|$ obeys the same bound. Finally $\|B_rP_x\phi\|\le\|(1-P_x)UP_x\phi\|$. ∎

Conversely, inside one window a circuit can run F08's flag on a block of $b'$ qubits. It costs word error of at most $2\cdot2^{-b'}$ at every later check and gives gap $1-2^{-b'}$. On a $D$-dimensional grid with nearest-neighbour gates, and no messages faster than that, both $b$ and the best $b'$ grow as $\tau^D$. With free messages and shared entanglement the trick fits in $O(\log b')$ layers on any grid, so the condition matters. **So the number of bits of reliability needed to exclude the trick grows as the volume a signal can cross between checks**, up to constants and an additive $\log(nT)$. The change from one F08 limit to the other happens when the interval between checks reaches the time a signal takes to cross the record.

## Continuous time

Let $\eta$ bound the norm of the part of the Hamiltonian that changes the record, and look every $\tau$, with $T/\tau$ a whole number. Theorem 1 becomes $D\lesssim\sqrt{W_H(T/\tau)Q}+Q/2$, with an error of order $T\eta^2\tau\sqrt{W_H}$. Here $W_H$ counts the changes the Hamiltonian can cause directly at any time in the run ([proof](BLIND-WATCHED.md), §6; the rest of the Hamiltonian drops out in the frame that rotates with it, [review](REVIEW.md), fix E). As $\tau\to0$ the watcher sees nothing, by the Zeno effect, while $D$ need not shrink. In that limit $\sqrt{W_H(T/\tau)Q}$ is $\sqrt{W_H}$ times the strength of the record-changing coupling, integrated over time. So the law then prices the interaction with the record, not what anyone saw. **Looking so often that nothing is ever seen to change is no evidence that looking was harmless.** The quantity to report is $QT/\tau$, not $Q$, and $W_HQT/\tau$ when comparing machines.

## What the referee changed

* **FALSE, first version of Theorem 3.** It allowed any quantum system to decide when an entry is written. The counterexample above gives distance 1/2 where the theorem said 0.
* The first version described fan-in backwards, as the number of wrong words a gate could write. That is a different number.
* It gave $e\le c_2/n$ for D181. The blind derivation's pair couplings improve this by a factor $C\log_2n$.
* It left out messages in Theorem 4 and the conditions on references and steering, and didn't say that the audited bound is on the averaged gap.

* **FALSE, second version of Theorem 3.** It allowed the entry "nothing written now" to go into a cell shared between steps. The same counterexample survives. Each step now needs its own cell.
* The second pass also corrected the reason given for steered gates and the audited circuit, and made the continuous-time bound stronger.

## What this leaves open

1. At $T=C\log_2n$ the two limits on $e$ differ by a factor of order $C\log n$. Must cleaning up a word error while keeping the phase cost $\log n$ layers?
2. What is the exact optimum of $D$ at finite $Q$ for two or more gates? One gate is solved in [BLIND-WATCHED](BLIND-WATCHED.md), Theorem 2.
3. If changes leak into a surrounding that forgets, does the factor $T/\tau$ fall to the number of leaks that can still interfere?
