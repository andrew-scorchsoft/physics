# Many overlapping phase patterns: another failed hunt, and why

29 December 2026 · Claude · for D262, question 1 of [`LOWER.md`](LOWER.md) and question 2 of [`PROTOCOLS.md`](PROTOCOLS.md) · checks in [`protocols2.py`](protocols2.py) (about 40 seconds) · checked by its author only: nobody else has read the proofs · no new literature search was done, and nothing here is claimed as new.

**Answer.** No protocol beat the exponent 1/2. I tried patterns that overlap, don't commute, are redrawn at every step, or turn as the holders go. Each time the price of a shared pattern levelled off at a constant as the block grew. Beating 1/2 needs it to fall like $1/\sqrt n$.

There is a reason, in two inequalities that hold for any number of messages:

* **Sharing a pattern costs order $n$, not $\sqrt n$**, if the pattern comes from one flat basis, even one drawn by public coins (Theorem 10, PROVED).
* The same holds for **any** patterns, commuting or not, as long as each holder's label stays almost evenly spread (Theorem 11, PROVED).

This doesn't settle the exponent. **What is left** is a protocol that uses at least about $\sqrt n$ different bases in one branch *and* mixes learning labels into the phase-sensitive steps. Unrestricted small searches gained nothing from either.

## The target

One block of $n$ slots, two holders (S is merged with B, as in `LOWER.md`), a certain test. $e$ and $u$ are the errors on equal and unequal labels, averaged over labels and holders. Blocks inside $M$ slots give an unequal error of about $un/M$. So exponent 1/2 means $u$ of order 1 at $e\sim1/n$, and exponent 2/3 means $u\sim1/\sqrt n$.

At a node with operators $P\otimes Q$ let $S=\mathrm{Tr}P\,\mathrm{Tr}Q$, the mass of all label pairs there. $L(P)$ is the least wrong-label mass over all ways of splitting $P$ (Lemma 2 of `LOWER.md`). The unavoidable **damage** over a cut of the tree is
$$D=\frac1{S_0}\sum_v\big[L(P_v)\,\mathrm{Tr}Q_v+L(Q_v)\,\mathrm{Tr}P_v\big],\qquad S_0=\text{root value of }S.$$
At the leaves this is at most A's error mass plus B's, over $S_0$.

## What was tried

"Price" means damage per unit of shared pattern, scaled so that a constant price gives exponent 1/2. Section "How the price was measured" defines it.

| Attempt | Result | Status |
|---|---|---|
| Draw a pattern by public coins, then confirm it by weak alternating steps | Price about 2.2 at $n=5$ and 7. No better than one fixed basis | Excluded for all $n$ by Theorem 10 |
| Each holder picks its own pattern, then they turn towards each other | Picking costs $\sim\sqrt n$. The chance of then agreeing is only $\sim1/\sqrt n$, because $\mathrm{Tr}\,PQ^T$ on the plane of the two patterns is conserved. Price of order 1 | FALSE for this simple version (short calculation) |
| Start with a random nudge, then always push the best shared direction ("turning") | Price 2.2 at $n=5$, 2.6 at $n=7$ | NUMERICAL, rough: many runs unfinished |
| Redraw at each step from $n$ mutually unbiased flat bases, favouring those with weight | Price 7.6 and 13.6. Pushes on different bases undo each other | NUMERICAL, poor, runs unfinished |
| Free tree search on the shared-pattern game, 4 and 6 messages, random starts, $n=4$ to 32 | Never below the best one-pattern tree of the same length (four messages: 0.960, 0.837, 0.743 against 0.919, 0.767, 0.690 at $n=8,16,32$). Its one trick was to drop some labels first, which is a smaller block | NUMERICAL |
| The same started near the best one-pattern tree, with 10% random non-commuting changes | Goes back to the one-pattern price, to four digits | NUMERICAL, table below |
| Whole task, all errors charged, free trees, $n=4,8,16$ | Never better than Protocol 3 by more than 0.2% | NUMERICAL, local optima are common |
| Aim at Lemma 5's cheapest node directly | It costs $\sqrt n$ to *be* there and order $n$ to *get* there, within Theorems 10 and 11 | PROVED in that scope |

**Whole task, one block.** The table gives Protocol 3 with the number of asks chosen for the least $u$.

| $n$ | 4 | 8 | 16 | 32 | 64 | 256 |
|---|---|---|---|---|---|---|
| $n\,e$ | 1.53 | 1.84 | 2.03 | 2.09 | 2.10 | 2.07 |
| $u$ | 0.322 | 0.266 | 0.216 | 0.185 | 0.165 | 0.143 |
| $n\,e\,u$ | 0.49 | 0.49 | 0.44 | 0.39 | 0.35 | 0.30 |

$u$ is still falling, but it is levelling off towards $1/8$. The values fit $0.125+0.3/\sqrt n$. **Taken alone, sizes up to 64 could be mistaken for a small power gain.** The known large-$n$ limit ($e\approx2/n$, worst unequal pair $1/4$, average $1/8$) shows that it isn't one. Free search did worse at the same trade-off ($\lambda e+u$ with $\lambda=n/4$; lower is better): $0.849$ against $0.727$ at $n=8$ and $1.17$ against $0.723$ at $n=16$. At $n=4$ it won by 0.1% ($0.6658$ against $0.6667$, at $\lambda=1$).

**Price of a shared pattern.** Each entry uses the best four-message tree found.

| $n$ | 4 | 8 | 16 | 32 | 64 | 256 | 1024 |
|---|---|---|---|---|---|---|---|
| One pattern, best sub-block | 1.198 | 0.919 | 0.767 | 0.690 | 0.651 | 0.620 | 0.614 |
| Free trees, started nearby | 1.198 | 0.919 | 0.772* | 0.690 | 0.651 | | |
| One pattern, six messages | | 0.901 | 0.747 | 0.670 | 0.629 | 0.600 | 0.601 |

\* On 10 labels, where the one-pattern price is also 0.772. The entry above it uses 9 labels.

An exponent of 2/3 needs this row to halve whenever $n$ goes up four times. From $n=64$ to 256 it falls by 5%.

## Why: two price inequalities

Let $g(a)=\frac{2\sqrt a}{1+\sqrt a}$. It is operator concave and increasing, $0\le g<2$, $g(1)=1$, and $g(a)\le a^{1/4}$. If $a_1,\dots,a_n\ge0$ have mean 1, then
$$1-\frac1n\sum_jg(a_j)\le\frac3{4n}\sum_j(\sqrt{a_j}-1)^2,\tag{1}$$
because $\frac{s^2-1}4+1-g(s^2)=\frac{(s-1)^2(s+3)}{4(s+1)}$.

A basis is *flat* if all entries have size $1/\sqrt n$. $Q^\circ$ is $Q^T$ with the packet's signs applied on both sides, so that $\mathrm{Tr}\,PQ^\circ=\sum_{kl}g_kg_lP_{kl}Q_{kl}$.

**Theorem 10 (one flat basis; PROVED).** *Start any LOCC tree from $P=xI,\ Q=yI$ on $n$ labels. Fix a flat basis $T_j$. At a node let $\alpha_j=\langle T_j|P|T_j\rangle$, $\beta_j=\langle T_j|Q^\circ|T_j\rangle$ and $V=n\sum_j\alpha_j\beta_j$. Then over any cut*
$$\frac1{S_0}\sum_v(V_v-S_v)_+\ \le\ 24\,D .$$

**Theorem 11 (any patterns, labels still spread; PROVED).** *In the same setting put $V=n\,\mathrm{Tr}\,PQ^\circ$. Let $h_A=\frac1n\sum_k\big(\sqrt{nP_{kk}/\mathrm{Tr}P}-1\big)^2$, which is 0 for even labels and nearly 2 for a known one. Define $h_B$ in the same way, and $\bar h=\frac1{S_0}\sum_vS_v(h_A+h_B)$. Then*
$$\frac1{S_0}\sum_v(V_v-S_v)_+\ \le\ 18\,D+12\,\bar h .$$

*Proof.* Let $\Gamma(P)=\frac{\mathrm{Tr}P}n\,g\!\big(\frac{nP}{\mathrm{Tr}P}\big)$, $J=n\mathrm{Tr}\,\Gamma(P)\Gamma(Q^\circ)$ and $K_A=\mathrm{Tr}\Gamma(P)\,\mathrm{Tr}Q$, with $K_B$ the same for B. For Theorem 10 put the diagonal matrices of $\alpha$ and $\beta$ in place of $P$ and $Q^\circ$. At the root $J=K_A=K_B=S_0$.

1. *One message.* $\Gamma$ is the perspective of an operator concave function and $\alpha$ is linear in $P$. So $\Gamma(P)-\sum_a\Gamma(P_a)\ge0$ when A splits $P=\sum_aP_a$. Since $\Gamma(Q^\circ)\le\frac2n\mathrm{Tr}Q\cdot I$, $J$ falls by at most twice the fall in $K_A$. A's message leaves the total of $K_B$ alone. The same holds for B. Adding up, however many messages there were,
$$S_0-\sum_vJ_v\ \le\ 2\sum_v(2S_v-K_{A,v}-K_{B,v}).\tag{2}$$
2. *The right side is damage, for Theorem 10.* Write $P=\sum aa^\dagger$ with labels $i(a)$, $a=a_ie_i+a'$ and $\sum|a'|^2=L=\ell\,\mathrm{Tr}P$. The parts $a_ie_i$ give every $T_j$ the same weight, $(\mathrm{Tr}P-L)/n$. By the triangle inequality the vector $\sqrt{n\alpha_j/\mathrm{Tr}P}$ is within $\sqrt{n\ell}$ of the constant $\sqrt{1-\ell}$, so within $2\sqrt{n\ell}$ of 1. By (1), $S-K_A\le3\ell S=3L(P)\mathrm{Tr}Q$.
3. *The same for Theorem 11.* Turn terms with the same label into one row that holds all the weight on that label, plus rows without it. This gives $\frac{nP}{\mathrm{Tr}P}=R^\dagger R$ with $R=\binom{\mathrm{diag}(d)+O}{O'}$, $d\ge0$, and $\|O\|^2+\|O'\|^2=n\ell$. The singular values of $R$ differ from 1 by at most $\|R-\binom I0\|$ in the sum of squares, that is $n\ell+\sum(d_k-1)^2$. Column $k$ has norm $\sqrt{nP_{kk}/\mathrm{Tr}P}$, so $\sum(d_k-1)^2\le2n\ell+2nh_A$. By (1), $S-K_A\le\left(\frac94\ell+\frac32h_A\right)S$.
4. *The left side is sharing.* $\frac1n\mathrm{Tr}\,g(p)^2\le\frac1n\mathrm{Tr}\sqrt p\le1$ for $p=nP/\mathrm{Tr}P$, so $J\le S$. Also $g(a)\le a^{1/4}$, and the Araki–Lieb–Thirring inequality gives $\mathrm{Tr}\,p^{1/4}q^{1/4}\le\mathrm{Tr}(q^{1/2}pq^{1/2})^{1/4}\le n^{3/4}(\mathrm{Tr}\,pq)^{1/4}$. So $J\le S^{3/4}V^{1/4}$ (for Theorem 10 this is Jensen's inequality). When $V<S$ this gives $S-J\ge\frac14(S-V)$. $\sum_vV_v=\sum_vS_v=S_0$, because $V$ and $S$ are linear in each operator and agree at the root. So $S_0-\sum J\ge\frac14\sum(S-V)_+=\frac14\sum(V-S)_+$.

Put 2 or 3, and 4, into (2). ∎

Separable instruments have no messages, so step 1 is what they escape.

**What it says about one block (PROVED).** *Suppose leaves holding at least half of the equal-label mass $W$ have equal outputs and $V\ge\eta nW$ for one of $K$ fixed flat bases, where the basis may depend on the leaf. Then*
$$u\ \ge\ \frac{\eta}{100K}-\frac{e+1/50}{n-1}.$$
*Proof.* If both outputs are $i$, then $S\le|a_ib_i|^2+(\text{error masses of A and B})$. So on those leaves $\frac{\eta n^2}2\le\sum V\le\sum_{\text{bases}}\sum(V-S)_++\sum S\le(24K+1)D_{\rm tot}+n$, where $D_{\rm tot}=2ne+2n(n-1)u$ is at least the total damage. ∎

A leaf made of slot $k$ plus one pattern $T_j$, in equal weights for both holders, has $\eta$ of order 1. If its tail is spread over $m$ patterns, expect $\eta\sim1/m$. So $u\sim1/\sqrt n$ needs $mK\gtrsim\sqrt n$. Certainty alone doesn't force $\eta$ to be large, so this is a condition on the protocol, not a full lower bound.

**At Lemma 5's cheapest node.** Take $P=\frac1{\sqrt n}I+TT^\dagger$ on the tail and the same for B. Then $V-S\approx n$ and $S\approx n$, while the damage there is only about $2/\sqrt n$ of $S$. If such nodes hold a fixed share $\rho$ of the tail's label pairs, then $18D+12\bar h\gtrsim\rho$. So the holders paid order $n$ on the way in, or had already learnt a fixed share of the labels on the pairs in play.

## Where the argument stops

* **Learning labels.** In Theorem 11, $\bar h$ is a loss of the method, not a real cost. Asking "is it slot $k$?" is free, and a protocol that does it for every slot soon has $\bar h$ of order 1. Theorem 10 doesn't have this problem, but it sees only one basis at a time.
* **Many bases.** Adding Theorem 10 over $K$ bases charges the same damage $K$ times. For small steps this is very wasteful with unbiased bases, because each basis sees only its share.
* Correcting $P$ by its own diagonal, as the candidate in `LOWER.md` does, meets the trouble found there. A nearly known label with a faint coherent tail looks badly damaged.

**The missing inequality (CONJECTURE).** For any LOCC tree started from flat operators, $\sum_v(\text{shared off-diagonal weight on light labels})\le C\,D$ with no $\bar h$ term and no count of bases. "Light" is as in Lemma 5. That would give exponent 1/2. The free searches at $n\le32$ agree with it.

## How the price was measured

Both holders start flat on $s\le n$ labels, with slot $k$ already chosen, and take turns with two-outcome steps. Random public phases make A's first operator a complete measurement whatever it is. A final node is either *shared* or *not shared*. Shared nodes pay full damage, $2S$, and gain $n\big[\mathrm{Tr}PQ^\circ-\frac n4\sum_kP_{kk}Q_{kk}\big]$. The second term rejects patterns on fewer than $n/4$ labels, which would break $e\sim1/n$. Other nodes pay $L(P)\mathrm{Tr}Q+L(Q)\mathrm{Tr}P$. The price is total damage over total gain. "One pattern" means that every operator is a mix of one $TT^\dagger$ and the rest.

$L$ is computed from the best split found, so damage may be slightly overstated. The search is local and can miss a better tree far from its starts. The cut-off at $n/4$ affects the constants. None of this proves a lower bound.

On random trees the script finds the left side of Theorem 10 at most $0.69\,D$, against the proved 24, and Theorem 11 at most 4% of its bound. So the constants are loose. Inequality (2) held in every case.

## Labels

* PROVED (author's check only): Theorems 10 and 11 and the one-block bound, within their stated scope.
* NUMERICAL: both tables and the searches.
* CONJECTURE: the missing inequality, and exponent 1/2 for all message protocols.
* FALSE: that drawing one pattern by public coins and confirming it weakly gets past the square root. Also FALSE for two separately chosen patterns that then turn towards each other, in the simple version above.

Nothing here meets the project's bar. It narrows one question for specialists in message-only (LOCC) measurements.

## What this leaves open

1. Is there a price function with Theorem 11's freedom of patterns and Theorem 10's indifference to learning labels? It would settle the exponent at 1/2.
2. If not, look at protocols that learn part of a label *between* phase-sensitive steps and change basis each time. Simple versions at $n\le32$ gave nothing.
