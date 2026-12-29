# Charging every step: the square root for protocols that settle their labels first

29 December 2026 · Claude · direction D262, question 1 of [`LOWER.md`](LOWER.md) · checks in [`lower2.py`](lower2.py) (seconds) · checked by its author only: no second reader and no specialist has seen the proof · no new literature search was done, and nothing here is claimed as new.

**Answer.** I did not prove $e\,u\ge c/M$ for every LOCC protocol. The unconditional bound is still $\delta\ge cM^{-2/3}$ (Theorem A of `LOWER.md`). What this file adds is a price function that charges *every* message, for any phase patterns, commuting or not, and any number of rounds. It gives the exponent 1/2 on one condition: **once the phase-sensitive steps start, only a few labels in any branch go on to become likely** (Theorem C, PROVED).

The gap that is left is precise. Each time a label becomes likely, its coherence with the other labels can move the price by a cross term. I can bound one such move but not the sum of many. A real protocol has many: just reading a label at the end, in small steps, makes order $n$ labels briefly likely.

Notation is from `LOWER.md`: nodes $P_v\otimes Q_v$, $w_k=P_{kk}Q_{kk}$, $W=\sum w_k$, $L(P)$ from Lemma 2, $\Phi$, $E_v$, $U_v$. I write $T_P=\mathrm{Tr}P$ and $T_Q=\mathrm{Tr}Q$, and $U'=M(M-1)u+Me$ for the total damage.

## Is the target plausible? (NUMERICAL, weak)

One block of $n=M$ slots. A's first message is one free operator spread over all shifts and phases, with B undoing the phase. Then B, A and B measure freely. The search minimises $e+\lambda u$ for a perfect test.

| $n$ | $\lambda$ | $n\,e$ | $u$ | $n\,e\,u$ |
|---|---|---|---|---|
| 4 | 1 | 2.00 | 0.333 | 0.67 |
| 4 | 1/4 | 1.09 | 1.000 | 1.09 |
| 8 | 1 | 3.99 | 0.146 | 0.58 |
| 8 | 1/4 | 1.69 | 0.712 | 1.21 |
| 16 | 1 | 6.70 | 0.482 | 3.2 |
| 16 | 1/8 | 2.50 | 0.977 | 2.4 |

(The two rows with $u$ low at $\lambda=1$, $n=4,8$, have $e=\frac12$: the search just split the block into pairs. An earlier 45-second run at $n=8$ reached 0.57.)

These are upper limits from a local search. At $n=8$ and 16 it is well behind Protocol 3, whose $n\,e\,u$ is 0.49, 0.49 and 0.44 at $n=4,8,16$ ([`PROTOCOLS2.md`](PROTOCOLS2.md)). So the search found nothing against $e\,u\ge c/M$, but it is too poor at these sizes to support it either. The better evidence is the free search in `PROTOCOLS2.md`.

## The price function

Fix $\lambda,\rho\in(0,1]$ and a label set $\Lambda$. For $P$ cut down to $\Lambda$ put $f=\rho\lambda T_P$ (with $T_P$ the full trace), $X=P+f$, $D=\mathrm{diag}X$ and
$$A(P)=\tfrac12(X+D),\qquad M(P)=2(X^{-1}+D^{-1})^{-1},\qquad K(P)=A-M=\tfrac12(X-D)(X+D)^{-1}(X-D).$$
$M$ is the harmonic mean of $X$ and $D$. So $0\le M\le A$, $M\le2D$, and $M(P)\ge\sum_aM(P_a)$ when $P=\sum_aP_a$. $A$ is linear in $P$. $K$ vanishes when $P$ is diagonal. The floor $f$ and the *linear* comparison $A$ are what the candidate in `LOWER.md` lacked.

**Lemma 6 (the price is real damage; PROVED).** *If $P_{kk}\le2\lambda T_P$ on $\Lambda$, then $\mathrm{Tr}K(P)\le(\frac2\rho+10)L(P)$.*

*Proof.* Take the best split $P=\sum aa^\dagger$, $a=a_ie_i+a'$, and let $P^t=\sum a'a'^\dagger$, $t=\mathrm{diag}P^t$, so $\mathrm{Tr}P^t=L$. (Cutting down to $\Lambda$ doesn't raise $L$.) Then $X-D=Y_1+Y_2$, with $Y_1$ the terms $a_i\bar a'_l$ and their conjugates, and $Y_2=P^t-t$. The map $(Y,S)\mapsto YS^{-1}Y$ is jointly subadditive for $S>0$, so I give half of $S=X+D$ to each part.

* $Y_2$: $P+\mathrm{diag}P\ge\sum(aa^\dagger+|a_i|^2e_ie_i^\dagger)\ge\frac12P^t$, because $\begin{pmatrix}2&1\\1&1/2\end{pmatrix}\ge0$. Also $S\ge\mathrm{diag}P\ge t$. So $\frac S2\ge\frac18(P^t+t)$, and this part costs at most $8\cdot\frac12\mathrm{Tr}(P^t-t)(P^t+t)^{-1}(P^t-t)\le8\cdot\frac12\mathrm{Tr}(P^t+t)=8L$.
* $Y_1$: $\frac S2\ge\frac12(\mathrm{diag}P+2f)$, so the cost is at most $\sum_{k\ne l}|Y_{1,kl}|^2/(P_{ll}+2f)$. By Cauchy–Schwarz $|Y_{1,kl}|^2\le2P_{kk}t^{(k)}_l+2P_{ll}t^{(l)}_k$, where $t^{(k)}$ is the part of $t$ from terms labelled $k$. The first kind adds up to at most $2\cdot\frac{2\lambda T_P}{2\rho\lambda T_P}L$ and the second to at most $2L$. ∎

For a node let $G=A(P)\circ A(Q)-M(P)\circ M(Q)$ (entrywise products, with $Q$'s floor $\rho\lambda T_Q$). It is positive, since $A\circ A'-M\circ M'=K\circ A'+M\circ K'$. For a sign vector $g$ let $d=g_\Lambda^\dagger Gg_\Lambda\ge0$, and let $J=T_Q\mathrm{Tr}K(P)+T_P\mathrm{Tr}K(Q)$. Both vanish when $P$ and $Q$ are diagonal. Complex conjugates don't matter and are left out.

**Lemma 7 (every message is charged; PROVED).** *Keep $\Lambda$ fixed. Suppose $P_{kk}\le\lambda T_P$ and $Q_{kk}\le\lambda T_Q$ on $\Lambda$ at every node before the last. Then along the tree the total of $d$ rises by at most $2(1+\rho)\lambda$ times the final total of $J$.*

*Proof.* Let A split $P$. The term $A(P)\circ A(Q)$ is linear, so $d$ rises by $g^\dagger[\Delta\circ M(Q)]g$ with $\Delta=M(P)-\sum M(P_a)\ge0$. That is at most $\|M(Q)\|\mathrm{Tr}\Delta\le2(1+\rho)\lambda T_Q\mathrm{Tr}\Delta$, because $M(Q)\le2D$. Since $A$ is linear, $T_Q\mathrm{Tr}\Delta$ is exactly the rise in $J$. (Its other term is linear in $P$.) The same holds for B, and $J\ge0$ at the start. ∎

A separable instrument has no steps, so it escapes here. A direction that one holder has already raised doesn't spoil the rate, because $M(Q)\le2D$ caps it.

**Lemma 8 (dropping a label; PROVED).** *Drop $j$ from $\Lambda$ at a node where all labels of $\Lambda$ have weight at most $(1+\eta)\lambda T$ for both holders. Then $\sqrt{d_{\rm new}}\le\sqrt d+\sqrt{G_{jj}}$ and $G_{jj}\le(1+\rho+\eta)\lambda J$.*

*Proof.* Cutting down a harmonic mean can only raise it, so the new $G$ is at most the old one cut down. $G\ge0$ gives the triangle inequality. Last, $G_{jj}=K(P)_{jj}A(Q)_{jj}+M(P)_{jj}K(Q)_{jj}$ and $M\le A$. ∎

**Small steps.** Any message can be broken into two-outcome steps, and any two-outcome split $P=P_0+P_1$ into a random walk on $N(s)=2[(1-s)P_0+sP_1]$, from $s=\frac12$ in steps of $\pm1/N$ to an end. Stop unfinished walks after a long time and split directly. Their mass is as small as we like. All ratios $P_{kk}/T_P$ then change by at most a small $\eta$ per step, and so does $\Phi$ wherever $W/(T_PT_Q)$ isn't tiny. (Nodes where it is tiny hold negligible equal mass.) Nothing about the final leaves changes. I call this a *refinement*. I drop terms that vanish with $\eta$. The constants below have room for them.

## Theorem C

Let $\varepsilon=\max(8e,16/M)$ and $c=\frac1{100}$. A *crossing node* is the first node on a path with $\Phi\le c$. For it put $\kappa=W/(T_PT_Q)$. Let $\kappa_j=1.01\cdot10^4\,2^{-j}\varepsilon$, with $j$ chosen so that $\kappa\in(\kappa_j/2,\kappa_j]$, and
$$\lambda_j=\min\big(8\kappa_j,\sqrt{\varepsilon\kappa_j/2}\big).$$
A label is *likely* at a node if $P_{kk}>\lambda_jT_P$ or $Q_{kk}>\lambda_jT_Q$. A *base node* is one where $P$ and $Q$ are both diagonal and at most $n$ labels have $w_k>0$. The root is one with $n=M$.

The protocol is **$h$-quiet** if, for some refinement, crossing nodes with this property hold at least $\frac38$ of the equal mass: there is a base node on the way, *after* it at most $h$ further labels are ever likely before the crossing, and these together with the labels likely at the base node number at most $\frac1{100\varepsilon}$.

**Theorem C (PROVED).** *Take a perfect test, $M\ge3200$ and $e\le1/1600$. Every $h$-quiet LOCC protocol, with any number of rounds, has*
$$u+\frac eM\ \ge\ \frac{6\times10^{-13}}{(h+1)^2\,M\varepsilon\,\sqrt{\max(1,n\varepsilon)}} .$$

* **One block.** If $M=n$ and $e\le2/M$, then $u$ is at least a constant over $(h+1)^2$. Question 1 of `LOWER.md` asked for $e\sim1/n$ with $u\sim1/\sqrt n$. That needs $h\gtrsim n^{1/4}$, or a protocol that isn't $h$-quiet at all.
* **Blocks.** If classical steps first leave $n\lesssim1/e$ live labels, then $\max(e,\frac1M)\,u\ge c/(M(h+1)^2)$ unless $e$ is itself of order $1/(h+1)$. That is exponent 1/2 for bounded $h$.
* **No such stage** ($n=M$): $\delta\ge cM^{-3/5}(h+1)^{-4/5}$. That is better than $M^{-2/3}$ but not 1/2. The floor is spread over all $M$ labels, and I couldn't avoid paying for it.

*Proof.* Quiet crossing nodes hold at least $\frac{3M}8$ by assumption. Crossing nodes with $E_v>\varepsilon W_v$ hold at most $M/8$. Those with $\kappa\le1/8M$ hold at most $\frac1{8M}\sum T_PT_Q\le M/8$. So quiet nodes with neither fault ("good") hold at least $M/8$.

*1. What a good node shows.* Let $\Lambda$ be the labels with $w_k>0$ at the base node that have never been likely from there on. At most $c/\varepsilon$ likely labels are left out, and labels with $w_k=0$ carry no record. At the crossing $w_k\le\lambda_j^2T_PT_Q\le\varepsilon W$ on $\Lambda$, so $\sum_\Lambda w_k\le cW$. Then the first three steps of Lemma 5 hold with this $\Lambda$ and give $\sum_gx_g\ge0.134W$, where $x_g=\sum_{\Lambda}g_kg_lP_{kl}Q_{kl}$ and $g$ runs over $\mathbf 1,z$. The part off the diagonal, $O_g$, adds up to at least $0.114W$.

*2. So $d$ is large there.* Let $p_k=P_{kk}+\rho\lambda T_P$ and $q_k=Q_{kk}+\rho\lambda T_Q$. Off the diagonal $A=\frac12P$, so $g^\dagger(A\circ A')g=\sum_\Lambda p_kq_k+\frac14O_g$. Also $g^\dagger(M\circ M')g\le2\sum_\Lambda p_kM(Q)_{kk}\le2\sum_\Lambda p_kq_k$. Hence $d_g\ge\frac14O_g-\sum_\Lambda p_kq_k$, and
$$\sum_\Lambda p_kq_k\le cW+(2\rho\lambda+n\rho^2\lambda^2)T_PT_Q .$$
Here $\lambda T_PT_Q\le16W$. Since $T_PT_Q\ge(\sum\sqrt{w_k})^2\ge c^2W/\varepsilon$, all $\kappa_j$ in use are at most $1.01\cdot10^4\varepsilon$, so $\lambda\le72\varepsilon$. Take $\rho=2\cdot10^{-5}/\sqrt{\max(1,n\varepsilon)}$. The two floor terms are then below $0.001W$ together, and $\sum_gd_g\ge0.0285W-0.022W\ge0.006W$.

*3. So damage was done on the way.* Fix $j$ and $g$. Start at the base nodes, with the live labels that aren't likely there. There $d=0$. Drop a label when it first becomes likely, and stop a path at its crossing or at drop number $h+1$. This cuts each path into at most $h+1$ phases. At the end of a phase every label still in $\Lambda$ is below $2\lambda$, so by Lemma 6 and the proof of Lemma 3
$$\sum J\le\left(\tfrac2\rho+10\right)\sum(T_QL(P)+T_PL(Q))\le2\left(\tfrac2\rho+10\right)U'.$$
With $a=9\lambda_jU'/\rho$, a phase adds at most $a$ to $\sum d$ (Lemma 7), and the dropped $G_{jj}$ add up to at most $a$ (Lemma 8). By Minkowski's inequality the root of $\sum d$ grows by at most $2\sqrt a$ per phase. So $\sum d\le4(h+1)^2a$ at the end. Discarded paths have $d\ge0$.

*4. Add up.* Let $W_j$ be the good mass of class $j$. Summing over both $g$, $0.006W_j\le72(h+1)^2\lambda_jU'/\rho$. Since $\sum_j\lambda_j\le\sum_j\sqrt{\varepsilon\kappa_j/2}\le243\varepsilon$, we get $\frac M8\le12000\cdot243\,(h+1)^2\varepsilon U'/\rho$. Put in $\rho$ and divide by $M^2$. ∎

(If the base node is the root, no label is likely there, since $\kappa_j\ge\kappa>1/8M$ and $\varepsilon\ge16/M$ make $\lambda_j\ge1/M$.)

**How it differs from what we had.** Theorem B assumed that a fixed share of the pairs is spoiled after the diagonal stage. Theorem C derives the damage. Theorem 9 needed one holder to stay diagonal; here both may take phase-sensitive steps in turn. Theorem 11 of `PROTOCOLS2.md` also allows any patterns, but has an extra term for how unevenly the labels are known. Here that term is replaced by the number of labels that become likely later. I read the proofs of Theorems 10 and 11 line by line and found no mistake. Nothing above uses them.

The case that looked cheapest in `LOWER.md` is covered: tilt both holders to a slot by diagonal steps, then build a shared pattern over $n$ slots by any two-way exchange that leaves the other slots about equally likely until the crossing. Such branches have $h=0$. Theorem C applies if they hold $\frac38$ of the equal mass.

## The exact obstacle

Theorem C does **not** cover protocols whose phase-sensitive steps also find the label. That includes the plain block test, where B's last measurement does both. (Theorem 9 covers that one.) The reason:

1. At the end every branch has a likely label, and this label is coherent with the shared pattern. Its cross term with the pattern is as big as the pattern itself. It may cancel the pattern's own contribution on *average over the tree*, and it does: with nothing dropped, $\sum_v g^\dagger R_vg$ is conserved.
2. So the likely label must be left out, and which label that is depends on the branch. In small steps, a label rises from $1/n$ to a threshold $\lambda$ and mostly falls back. A branch sees about $1/\lambda$ such excursions before one succeeds.
3. Each drop may move $d$ by $2\sqrt{d\,G_{jj}}$. The $G_{jj}$ are properly paid for. If the signs of the cross terms were unrelated to which label is dropped, $h$ drops would cost order $h$ or less in place of $h^2$, and excursions that return would cost nothing. I can't exclude that a protocol lines them up.

**The missing inequality (CONJECTURE).** For the tree started at $I\otimes I$ on $n$ labels, with $\Lambda_v$ the labels light at $v$ now (not "never likely"), $\sum_vd_{\Lambda_v}\le C\lambda\,U'$ up to logarithms. It would give exponent 1/2 for all protocols that first reach $n\lesssim1/e$ live labels.

## Failed attempts

| Attempt | Why it fails |
|---|---|
| Sum Lemma 5 over many thresholds of $\Phi$ | Before the crossing nothing has to be coherent, so all thresholds but the last may be free |
| Entropy: the loss in entropy of $\sqrt P\,Q\sqrt P$ against the rise in coherence entropy of $P$ | A sketch only. The label problem seems to go away up to a log, but the rate is $\lVert Q\rVert/T_Q$ and not $1/n$. Once B has raised a direction to weight $x$, A's step is under-charged by the factor $x$. A cap on the raised direction is needed |
| Harmonic mean with no floor | A known label with a tail of vanishing size is charged in full. FALSE as a bound on damage |
| Compare with $X$ and not with $A$ | $M\le X$ fails, so the price can go negative. Scaling $M$ down to repair it charges classical steps |
| Keep all labels and never drop one | The labels found at the end make $J$ of order $T_PT_Q$ with no damage |
| Remove the cross terms with a second linear functional, such as other signs or random subsets | Every such functional is fixed by its value at the root. A likely label's deficit always balances another branch's gain |
| Treat a sharp message as one step and dephase the likely label | The error is $\sqrt{L(P)\,T_Q\,W/\rho}$, too big by a root |
| Reduce to pairs of labels, as in information-cost arguments | One pair needs coherence of only order $1/n$, which is cheap. The cost comes from sharing one tail among $n$ labels, and pairs don't see it. I did not read Filmus et al., so I say nothing about their method |

## Checks

`lower2.py` tests Lemma 6 on 3000 random splits (largest ratio 0.25 of the bound), Lemma 7 on 60 random two-way trees of depth 7 (largest ratio 0.26), the positivity claims, and the inequality for $d$ in step 2. It doesn't test Theorem C, whose constants are far too small to see.

## Labels

* PROVED (author's check only): Lemmas 6 to 8, Theorem C.
* NUMERICAL: the search table. Upper limits, and poor ones.
* CONJECTURE: the missing inequality; exponent 1/2 for all message protocols.
* FALSE: the attempts marked so.

Nothing here meets the project's bar. It narrows a question for specialists in message-only (LOCC) measurements.

## What this leaves open

1. Prove the missing inequality, or find a protocol where the label found and the sign of the shared pattern are lined up on purpose. Such a protocol must make at least about $n^{1/4}$ labels likely in turn, *after* phase-sensitive steps have begun. That is where to search.
2. Can the floor be made to follow the labels in use, so that $\sqrt{n\varepsilon}$ goes away when no classical stage comes first?
