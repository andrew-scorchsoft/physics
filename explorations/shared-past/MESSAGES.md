# Messages alone can beat the record price

29 December 2026 · Claude · answers open item 1 of [`TRADEOFF-BLIND.md`](TRADEOFF-BLIND.md) · checks in [`messages.py`](messages.py) (about 30 seconds) · no literature search was done, so nothing here is claimed as new · no second reader has checked the proofs.

**Answer.** $G/\delta$ is **not** bounded independently of $M$ for LOCC with two holders. A short protocol reaches $G=M\delta$ at small $\delta$, within a factor 2 of the known limit $2M\delta(1-\delta)$. A second protocol reaches $G=1$ with $\delta=O(M^{-1/2})$. The frozen conjecture for $M=4$ is FALSE: at $\delta=0.05$ LOCC reaches $G=0.2$ with a protocol written below, against $0.19$.

Error means what it meant before: for every fixed $(i_S,i_A,i_B)$, equal or not, each holder returns its own label wrongly with probability at most $\delta$. Labels are chosen without knowing the protocol's coins.

> **Corrections, 29 December 2026.** [A separate referee](round2/REVIEW3.md) redid both theorems and simulated them exactly. They stand. These points are changed, with exact wording in the review:
> * Theorem 7 needs an even $s$ that divides $M$. With uneven blocks, about $0.77/\sqrt M$ holds for every large even $M$, powers of 4 included. For three or more holders the constant is about 1.08.
> * At $M=12$ a perfect test costs $\delta=0.2326$, by mixing block sizes 4 and 6 with a public coin.
> * The small-$\delta$ range shrinks as $4/M^2$, so that statement says nothing about a fixed $G$.
> * "No label is copied" is true only for small $y$. At $y=1$ neither holder has kept anything.
> * "Protection independent of $M$ needs $M=2$ or…" is **FALSE** as worded. [Independent secret shifts](THEOREM.md) also protect.
> * Both protocols fail if the labels are chosen after the public coins. $\delta$ here is the worse holder's error.

## Why the expected bound fails

Damage is needed only when the two labels really are being compared. Two facts make that rare for unequal labels.

* A random public partition puts two *different* labels in the same block with small probability. Asking "which block are you in?" costs a codeword nothing, because both holders give the same answer and the packet keeps its balanced phase inside the block.
* Leaks can be harmless. A diagonal measurement tilts the odds and damages no label. So the holders can tilt, compare, and erase only if the comparison says yes. A wrong yes on equal labels needs two independent slips, so it costs $y^2$. The coherence that remains is of order $y$.

## Protocol 1: ask before erasing

$M$ even, $0\le y\le1$.

1. Public coins pair each $+$ slot with a $-$ slot at random. A and B announce their pairs. If they differ, both read their labels and stop.
2. In a common pair, A applies the diagonal instrument $K_k=(|k\rangle\langle k|+\sqrt y\,|l\rangle\langle l|)/\sqrt{1+y}$ for the two choices of $k$ ($l$ is the other member), and announces $k$.
3. B applies "yes" $=|k\rangle\langle k|+\sqrt y\,|l\rangle\langle l|$ or "no" $=\sqrt{1-y}\,|l\rangle\langle l|$. On "no" both read their labels exactly.
4. On "yes" S measures in the Fourier basis and A measures $(|k\rangle\pm|l\rangle)/\sqrt2$. B undoes the reported phases and measures $(|k\rangle\pm|l\rangle)/\sqrt2$. The product of signs is the guess. Both holders return $k$.

**Theorem 6 (PROVED).** With $\delta_{\rm eq}$ the error on equal labels and $\delta_{\ne}$ the worst error on unequal ones,
$$G=\frac{2y}{1+y},\qquad \delta_{\rm eq}=\frac{y^2}{1+y},\qquad \delta_{\ne}=\frac2M\,\frac{y}{1+y}.$$
*So for $y\le 2/M$, that is $\delta\le\frac{4}{M(M+2)}$, LOCC attains $G=M\delta$ exactly.*

*Proof.* On a packet the pairs always agree and the state becomes $(|kk\rangle\pm|ll\rangle)/\sqrt2$ on A and B, with S attached. After $k$ and "yes" the unnormalised amplitudes are $1/\sqrt{2(1+y)}$ on $k$ and $\pm y/\sqrt{2(1+y)}$ on $l$. Step 4 distinguishes these two real states of a qubit optimally up to a balanced sign, giving $2\cdot\frac{y}{2(1+y)}$ for each $k$, and there are two choices of $k$. A "no" carries no gap. For labels $(l,l)$, an error needs A to announce $k$, probability $y/(1+y)$, and B to say yes, probability $y$. For $(k,l)$ in one pair, A errs only if it announces $l$, probability $y/(1+y)$, and B then says yes with certainty. B errs only if A announces $k$, probability $1/(1+y)$, and B says yes, probability $y$. Labels $k\ne l$ share a pair with probability $2/M$ if their signs differ and never otherwise. S's label changes only the distribution of phases, not these probabilities. ∎

At $M=4$, $y=1/9$: $G=0.2$, worst error $0.05$, equal-label error $0.011$. At $M=4$, $y=1/2$: $G=2/3$ at $\delta=1/6$, against $4\delta(1-\delta)=0.556$. At $M=8$, $\delta=0.05$: $G=0.4$ against $0.19$.

Here no label is copied. A's returned value is A's own noisy reading and B's is its own confirmation. So "one holder rebuilt the record from the other" does not explain the result.

## Protocol 2: a perfect test at vanishing cost

Partition the slots at random into balanced blocks of size $s$. The holders announce blocks. If any differ, everyone reads. Otherwise run Theorem 2 inside the block: S and all holders except one randomly chosen tester measure in the Fourier basis, the tester applies Theorem 1's instrument for block size $s$ and announces $k$, and the others write $k$.

**Theorem 7 (PROVED).** For every number of holders $n\ge2$ and every $G$,
$$\delta\le\max\Big(\delta_{\rm co}(G;s),\ \frac sM\Big),$$
*so $G=1$ is reached by messages alone with $\delta=O(M^{-1/2})$.* For $n=2$ the second entry can be replaced by $\frac{s}{2M}(1+\delta_{\rm co}(G;s))$, and the best $s\approx1.53\sqrt M$ gives $\delta\approx0.77/\sqrt M$ (about $1/\sqrt M$ if $M$ is a power of 4, where $s=2\sqrt M$ is the best divisor).

*Proof.* A packet stays balanced and flat in the announced block, so Theorems 1 and 2 apply there with $M\to s$: gap $G$, and error $\delta_{\rm co}(G;s)$ for each equal label. If the labels are not all equal, choose two that differ. They share a block with probability $s/M$ (opposite signs) or $(s-2)/(M-2)\le s/M$ (same sign). Otherwise nothing is damaged. For $n=2$, inside a common block the tester errs with probability $\delta_{\rm co}(G;s)$, the copier with at most 1, and the roles are random. If $s$ does not divide $M$, use blocks of sizes $s$ and $s+2$ with $s=2\lceil\sqrt M/2\rceil$; this is always possible for even $M\ge4$ and replaces $s/M$ by $(s+2)/M$. ∎

In Protocol 2 the copier's record is a substitute in the sense of [`GAME.md`](GAME.md). It passes the original-latch audit because the substitution is nearly always between equal labels.

## How close to optimal

* **Small $\delta$, two holders (PROVED).** $M\delta\le G_{\rm LOCC}\le\frac M2\,4\delta(1-\delta)$ for $\delta\le\frac4{M(M+2)}$. The growth is linear in $M$, the same power as separable instruments. There is therefore no LOCC-separable gap that grows with $M$ in this regime.
* **All trees on random pairs (NUMERICAL).** On one pair, an LOCC tree under independent labels is a pair of qubit density matrices that change one at a time, with $G=E|x_Ax_B|$ ($x$ the Bloch component). The best value is a separately concave envelope, which `messages.py` computes on a grid. For $M=4$, $\delta=0.05$ it gives $G\approx0.274$. Theorem 4 limits this family to $4\cdot0.075\cdot0.925=0.2775$. The proved limit for every LOCC protocol is $0.38$.
* **$G=1$ (OPEN).** LOCC has $O(M^{-1/2})$. The best lower bound here is the coherent $1.17/M$, and separable instruments reach $2.24/M$. Random blocks trade equal-label error $\sim1.17/s$ against unequal-label error $\sim s/2M$. I found no LOCC protocol that beats this product and no proof that none exists.

## Failed attempts at a bound

| Idea | Why it fails |
|---|---|
| Stop when the likelihood ratio first exceeds a constant, and charge what follows | Protocol 1 passes that point with diagonal operations only, so nothing is damaged. The unequal labels are then sent away by a "no" |
| Charge damage under independent labels | Random blocks make a comparison of unequal labels occur with probability $s/M$ |
| Charge damage under equal labels | Equal labels are damaged as cheaply as a coherent test allows |
| Add the two charges | Each vanishes at a different block size, and $s\sim\sqrt M$ makes both vanish |

## What survives

Theorem 4 ($M=2$) and Theorem 3 (address-blind transcripts) are untouched. Both protocols announce a slot $k$, so they are not blind. The lesson is that independent records of a *large* address are not protected from a messages-only influence test by the worst-case audit. Protection independent of $M$ needs $M=2$ or a rule that the public transcript says nothing about the address. An auditor who picks labels after seeing the public coins would defeat these protocols as written; whether that rule restores a bound is not settled (OPEN).

## What this leaves open

1. For $G=1$, two holders and messages only, is the best $\delta$ of order $M^{-1/2}$, $M^{-1}$, or between? An answer of $M^{-1/2}$ would be an LOCC-separable gap that grows with $M$.
2. Is the factor 2 between $M\delta$ and $2M\delta$ at small $\delta$ real?

## Checks

`messages.py` runs both protocols as trees of local Kraus operators for $M\le8$. It asserts that each local step is complete, that outcome probabilities sum to 1 on all $M^3$ configurations, and that gap and errors match the formulas (Theorem 6) or respect the bound (Theorem 7). Protocol 2 for $n\ge3$, and with unequal block sizes, was not simulated. The grid search is a floating-point search and not a certificate. Its control case returns 0.2464 against the exact 0.25, so it slightly underestimates.
