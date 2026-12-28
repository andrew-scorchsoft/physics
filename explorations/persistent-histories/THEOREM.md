# The price of seeing interference while a record stays readable

28 December 2026 · D181 and D194 · Claude, lead derivation · **Status: written proof. See [README](README.md) for how it was checked.** Born probabilities are assumed throughout.

## Setting

A record register $R$ has orthogonal word projectors $P_x$ with $\sum_xP_x=1$. Everything else, including any reference system, is $A$. A circuit applies gates $G_1,\dots,G_N$. Any later measurement on $A$ can be postponed, so gates are unitary. The initial state is

$$\Psi=\sum_x\sqrt{p_x}\,\psi_x,\qquad \psi_x=|x\rangle_R|r_x\rangle|0\rangle ,$$

with any weights $p$ and any unit reference vectors $r_x$. At the end $R$ is read in the word basis and anything may be done to $A$. The last reading is what makes this a test that **keeps** the record.

* **Watched run.** $R$ is also read at the start and after every gate, and the readings are logged. $Q$ is the probability that the logged word ever changes.
* **Unwatched run.** The same circuit with no reading until the end.

**Fan-in.** For a gate $G$ let $c(G)=\max_y\#\{x\neq y:P_yGP_x\ne0\}$, the largest number of other words it can turn into one word. A gate touching $m$ record qubits has $c\le2^m-1$. A gate that only uses record qubits as controls has $c=0$. Let $W=\sum_jc(G_j)$.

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

**Corollary (does the record hide a definite past?).** Apply the theorem to $\Psi$ and to each $\psi_x$. The unwatched runs from $\Psi$ and from the dephased input $\sum_xp_x|\psi_x\rangle\langle\psi_x|$ have the same watched run and the same $Q$. Their distance is at most $2\sqrt{WQ}+Q$. Since references were allowed, this bounds the difference as channels, with $Q$ maximised over words. For $p$ fixed use the average.

**Leading constant.** Theorem 1 can't be improved as $Q\to0$ at fixed $W$, in two different ways.

* *Many small gates.* Put a cat state $(|0^n\rangle+|1^n\rangle)/\sqrt2$ on controls and apply $\prod_j\exp(-i\theta X_jZ_{c_j})$ for $T$ layers. Here $W=nT$, $Q=1-\cos^{2nT}\theta\simeq nT\theta^2$. From the uniform word state every $X_j=1$, and the cat state turns through $2nT\theta$. In the watched run, when no change is seen it does not turn at all. The distance is $nT\theta$ to leading order, equal to $\sqrt{WQ}$.
* *One global gate.* Let $u$ be the uniform word state and rotate a clean meter by a small angle $\vartheta$ only on $u$. Then $W=d-1$ with $d=2^n$ and $Q=\sin^2\vartheta\,(d-1)/d^2$ up to terms of higher order. [F08's endpoint formula](../record-survival/CALIBRATION.md) at small error reads $F_d(e)^2\simeq(d-1)e$, the same law with $W=d-1$.

So the exponential factor in F08 and its absence behind a sealed witness are two ends of one rule. **What matters is how many wrong words each step could write, added over the steps.**

## Theorem 2 · A word that is readable at every step, with nobody watching

Now let $e_s(x)$ be the probability that reading $R$ after layer $s$ of the unwatched run on input $x$ gives a wrong word, and $\varepsilon_s^2=\sum_xp_xe_s(x)$. Let $C$ bound the sum of the $c_j$ in each layer.

**The final reading distinguishes $\Psi$ from its dephased version with trace distance at most**

$$\beta+\varepsilon_T^2/2,\qquad \beta=(2\sqrt C+1)\sum_{s=1}^T\varepsilon_s\ \le(2\sqrt{3n/2}+1)\,T\sqrt e .$$

*Proof.* Write $V_s$ for the first $s$ layers, $\alpha_s(x)=P_xV_s\psi_x$, $b_s(x)=(1-P_x)V_s\psi_x$. For a family $f(x)$ put $S[f]=\sum_x\sqrt{p_x}f(x)$ and $|||f|||^2=\sum_xp_x\|f(x)\|^2$, so $|||b_s|||=\varepsilon_s$ and $\varepsilon_0=0$. For layer $U$,
$b_{s+1}(x)=(1-P_x)U\alpha_s(x)+Ub_s(x)-P_xUb_s(x)$. Apply $S$. The last term has orthogonal pieces, so its norm is at most $\varepsilon_s$. The first is $K S[\alpha_s]$. By Lemma 2 its norm is at most $\sqrt C\,|||(1-P_x)U\alpha_s|||\le\sqrt C(\varepsilon_{s+1}+\varepsilon_s)$. Hence $\|S[b_{s+1}]\|\le\|S[b_s]\|+\sqrt C(\varepsilon_{s+1}+\varepsilon_s)+\varepsilon_s$, and $\|S[b_T]\|\le\beta$. The coherent output is $\mathcal D(|S[\alpha_T]+S[b_T]\rangle\langle\cdot|)$. The dephased one is $\sum_xp_x|\alpha_T(x)\rangle\langle\alpha_T(x)|$, which is $\mathcal D(|S[\alpha_T]\rangle\langle\cdot|)$, plus a positive term of trace $\varepsilon_T^2$. Conclude as in Theorem 1. ∎

**This separates two effects.** No audit happens in the runs being compared. The loss of interference comes from the record being readable, not from an auditor's disturbance. If an audit does happen after layer $s$, the same bound with $T$ replaced by $s$ applies, whatever the circuit does afterwards.

## Theorem 3 · Histories written along the way

Let $R$ consist of cells that are blank until written. A step may write new cells, and may choose what to do using cells already written. The watched run reads all written cells after each step. $Q$ is the probability that an entry already written is ever seen to change. In $c(G)$ count only changes of entries already written.

**The unwatched and watched runs, with all cells read at the end, again differ by at most $\sqrt{WQ}+Q/2$, whatever the number of possible histories.**

*Proof.* Index the unnormalised watched branches by the history $\alpha$ written so far, $a_j(\alpha)$. They occupy orthogonal subspaces of the written cells. A step sends $a_{j}(\alpha)$ to $\sum_\beta P_{\alpha\beta}Ga_j(\alpha)$, where $\beta$ is any new entry, plus $(1-P_\alpha)Ga_j(\alpha)$, where $P_\alpha$ acts on the old cells only. The first part is the watched branch with no change. Sum the second over $\alpha$. At fixed final value $y$ of the old cells at most $c(G)$ histories contribute, so Lemma 1 applies. The rest is Theorem 1. A step controlled by written cells is block diagonal in them and adds nothing to $c$. ∎

Copying a reading into a separate log is itself a step with $c=0$. So any pattern of partial watching is also within $\sqrt{WQ}+Q/2$ of the fully watched run. The statistics of all recorded events are then close to those of one ordinary probability distribution over histories, the watched one, and leaving out a reading changes the others by at most $2\sqrt{WQ}+Q$. This is approximate Kolmogorov consistency, including for adaptive experiments. **It covers only questions put to the records.** Unrecorded quantum systems in $A$ can stay as quantum as they like.

## How close to optimal is Theorem 2?

*One weak pulse.* Use the cat state above with one layer and $\theta=\pi/(2n)$. The uniform state flips the cat's phase. On a basis word the error at every layer is at most $1-\cos^{2n}\theta\le\pi^2/(4n)$. The gap is $\tfrac12[1+\cos^n(\pi/n)]\to1$. Depth is $2\lceil\log_2n\rceil+O(1)$.

*Repeated pulses.* Let $w=\exp(-i\eta X_{\rm tot}Y_c)$ with $X_{\rm tot}=\sum_jX_j$ and a clean meter $c$. Let $s$ flip the sign when $c=1$ **and** some $X_j=-1$. Then $w\,s\,w\,s$ equals $\exp(-2i\eta nY_c)$ on the uniform word state and the identity on every other $X$ pattern. While $s$ is computed the word is disturbed only in the branch $c=1$, which a basis word enters with probability at most $n\eta^2$. After $K$ rounds with $4\eta nK=\pi$ the meter has flipped on the uniform state, with gap $1-2^{-n}$. The word error at every layer is $O(1/(nK^2)+2^{-n})$ and the depth is $T=O(K\log n)$. [Gate-level simulation](circuits.py).

**D181.** For a gap of one half in $T=C\log_2n$ layers, with $C$ large and fixed, the smallest per-word error satisfies

$$\frac{c_1}{nC^2\log_2^2n}\ \le\ e\ \le\ \frac{c_2}{n}.$$

F08's endpoint error, about $2/2^n$, is nowhere near enough. At that error the gap is at most of order $\sqrt n\,\log n\;2^{-n/2}$. More generally the threshold is $1/(nT^2)$ up to a factor $\log^2n$, until $T$ is of order $2^{n/2}/\sqrt n$, where F08's endpoint limit takes over. With one uniformly timed audit in every run, $\sum_se_s\le Te$ on average, and Cauchy–Schwarz gives the same bound. In the pulse circuit audits before the pulse destroy the signal and later ones don't, so the averaged gap is $1-O(1/C)$.

## Theorem 4 · How often must someone look?

Require readability only after every $\tau$-th layer. Let $b$ be the largest number of record qubits, counting itself, that can influence one record qubit within $\tau$ layers. Then Theorem 2 holds for the $\lceil T/\tau\rceil$ windows with $\sqrt C=n\,2^{(b-1)/2}$.

*Proof.* Let $U$ be a window and $B_r=U-\sum_bP^r_bUP^r_b$ the part that flips record qubit $r$. $B_r^\dagger B_r$ commutes with $Z_r$ and acts on at most $b$ record qubits, so $\|B_r\phi\|\le2^{(b-1)/2}(\sum_x\|B_rP_x\phi\|^2)^{1/2}$ by the argument of Lemma 1. Removing flips one qubit at a time gives $K=\sum_r\Lambda_{<r}(B_r)$. Here $\Lambda_{<r}$ averages conjugations by $Z$ on the qubits before $r$. These only change phases of words, so $\|\Lambda_{<r}(B_r)\phi\|$ obeys the same bound. Finally $\|B_rP_x\phi\|\le\|(1-P_x)UP_x\phi\|$. ∎

Conversely, inside one window a circuit can run F08's flag on a block of $b'$ qubits. It costs word error of at most $2\cdot2^{-b'}$ at every later check and gives gap $1-2^{-b'}$. On a $D$-dimensional grid both $b$ and the best $b'$ grow as $\tau^D$. **So the number of bits of reliability needed to exclude the trick grows as the volume a signal can cross between checks**, up to constants and an additive $\log(nT)$. The change from one F08 limit to the other happens when the interval between checks reaches the time a signal takes to cross the record.
