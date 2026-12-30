# Finding a hidden influence doesn't need a perfect clock

29 December 2026 · Claude, kill tests for direction D266 · checks in [`clock.py`](clock.py). The proofs are complete but **nobody has refereed them**. No specialist has checked anything. [SEARCH-CLOCK](SEARCH-CLOCK.md) found that *detection* without knowing where the pattern sits is **KNOWN** (Deutsch and Jozsa), and so in essence is a phase check that ignores shifts of the rows ([1909.08979](https://arxiv.org/abs/1909.08979)). It found no earlier example of the *price in record error* by messages alone, which is what this note is about.

**Answer.** No perfect clock is needed anywhere, and S's clock hardly matters. S can read its slot in the Fourier basis. Its unknown offset then becomes an overall phase and drops out. What counts is how well *the two records agree with each other*. If $h-g$ is known to a fraction $f$ of a flat packet, messages find any balanced sign, missing it with chance of order $f$, at a record error of order $f$. The lock does not come back.

**Kill condition 1 is met.** Round two's condition "S knows its slot exactly" can be dropped. The price is that the test is almost certain and not certain, unless the pattern is slow: if its runs are at least as long as the clock errors, it stays exactly certain.


> **Corrections, 29 December 2026.** [A separate referee](REVIEW8.md) redid all five proofs and their constants, and simulated Statements 2 and 4 with correlated offsets. The proofs hold. These sentences don't:
> * **FALSE:** "Finding it needs the records to agree." Finding the influence needs **no clock at all**, if the records may be destroyed (KNOWN). Finding it *and keeping both records readable* needs the two records to agree about time to within a small fraction of the packet's length.
> * **FALSE:** "run length marks the line" for certainty. Slow patterns are always certain in this protocol. Some fast ones are too.
> * **FALSE:** "the tails can be hit harder." Slots near the peak are hit hardest.
> * **The comparison with DATED was too kind.** The general bound beats the lock only for f below about 0.029, or clocks good to about 1.5% of the packet each. One perfect clock buys certainty, works up to 12.5%, and has a guaranteed record error about five times smaller.
> * In Statement 2 the partition must be drawn afresh, independently of the offsets. A sign built against one fixed partition gives G = 0. Drawn afresh, the sign needn't even be known.
> * The floor is about 0.12 w₁/M for independent windows of w₁ slots each, so about 0.06f here.
> * If one keeper's offset is uniform round the circle, fresh on every run and independent of the other two, the full lock stands, even with a perfect S.
> * Statement 1 is a direct corollary of KNOWN tests (Li, Han and Zhu, 1909.08979, sections III.B and IV.B).

## Setting and definitions

Slots form a circle of $M$. For slot $i$, S reads $i+s$, Alice $l=i+g$, Bob $i+h$. The offsets are drawn afresh on every run from any joint law and stay constant during one run. The signal state is $\sum_ic_iz_i^x|i+s\rangle|i+g\rangle|i+h\rangle$, with $c_i=1/\sqrt M$ if flat. The pattern $z$ is known and balanced, $\sum|c_i|^2z_i=0$.

* $G$ is the chance of saying "influence" when there is one, minus the chance when there isn't, averaged over the offsets.
* **Record error.** On audit runs all three name one slot $i$, drawn from $|c_i|^2$. $\delta_A$ is the chance that Alice's row afterwards returns anything but *her own* reading $i+g$, and $\delta_B$ the same for $i+h$. Nobody corrects either row to the event's frame. S's row is not audited: the protocol destroys it.
* $w$ is the number of consecutive values $h-g$ can take, and $f=w/M$. For independent windows $w=w_A+w_B-1$.

## 1. The lead's renaming

Right as algebra: with $j=i+s$, S is perfect, the keepers have offsets $g-s$ and $h-s$, and the sign is $z_{j-s}$. **But the three new unknowns are tied together, and dropping the tie gives wrong answers.** If Alice's clock is perfect, $g-s$ tells you $s$, so the pattern isn't lost at all. It is simpler not to rename, and to remove S.

**Statement 1 (PROVED; the phase check itself is KNOWN). S's clock can be removed.** *S reads its Fourier label $q$ and announces it. Whatever the law of $s$, what is left is $\sum_ic_iz_i^x|i+g\rangle|i+h\rangle$, up to an overall phase and a known local correction.*

*Proof.* S's reading multiplies slot $i$ by $e^{-2\pi iq(i+s)/M}$. The part with $s$ is an overall phase. Alice applies $e^{2\pi iql/M}$ to her row, which removes the rest up to another overall phase. On audit runs only phases change, so there is no record error. ∎

Two consequences, both PROVED:

* **A useless S clock is as good as one locked to Alice's.** After the step above Alice copies $l$ into a spare register, which then plays S with $s=g$. She can run S's part of any protocol.
* **If either keeper knows its offset exactly, S's clock is worth nothing.** Alice then writes $l-g=i$, which is a perfect S. So every protocol made for a perfect S works with any S. In particular [DATED](../round2/DATED.md) holds unchanged with $G=1$ and $\delta\le2.34(w_B/M+1/M)$, under its conditions $4w_B\mid M$, $M\ge8w_B$.

If $s$ is uniform and independent of $g,h$, reading $q$ loses nothing at all, because the averaged state is already diagonal in $q$.

**All clocks synchronised, one shared unknown offset (PROVED; the detection is KNOWN).** Then $h-g$ is known. S and Alice read in Fourier bases and Bob asks "flat or not?" on all $M$ slots. $G=1$ and $\delta=2(M-1)/M^2$ on a flat packet, for every balanced sign and *every* shared offset, even a wholly unknown one. Alice's row is rebuilt from Bob's announced slot and the known $h-g$. A shared offset costs nothing. Only disagreement costs.

## 2. Flat packet, all clocks uncertain

**Statement 2 (PROVED, not refereed).** *Flat packet, any balanced sign, $M\ge4w$, $J=\lfloor(M-w)/3w\rfloor$. $h-g$ lies in a known window of $w$ values. Everything else about the offsets is arbitrary, wholly unknown offsets from the event included. Then messages reach*
$$1-G\le14f+\frac{16f}{3J},\qquad \delta_A=\delta_B\le6f .$$

*Protocol.*
1. S reads and announces its Fourier label (Statement 1).
2. A public partition of *Alice's own* slots has blocks whose slots are at least $w$ apart round the circle. Alice announces her block $B$.
3. The ranges $l+[r_0,r_0+w)$ for $l\in B$ don't overlap, so Bob reads $r=h-g$ without learning the slot.
4. Alice reads in the Fourier basis of $B$ and announces the result. Bob corrects the phases and measures "flat on $B$" or not, then reads his row and announces the slot $k\in B$ left. Alice writes $k$. Bob holds $k+r$.

*Error.* Named slots in a block of $n$ return wrongly with chance $1-\frac1{n^2}-(1-\frac1n)^2=\frac{2(n-1)}{n^2}$. Without influence, Bob always finds "flat". With it, he wrongly finds "flat" with chance $m_B^2$, where $m_B$ is the mean of $z_{l-g}$ over $B$. So $1-G$ is the average of $m_B^2$.

*Partition.* Cut $3Jw$ slots into $3J$ arcs of $w$ slots, in $J$ triples. The $R$ slots left over, $w\le R<4w$, sit together and are blocks of one slot. There are three groups of $w$ blocks. In each triple the groups take one arc each, in random order. The order is uniform among those that don't give two neighbouring arcs to one group. Inside each arc a random one-to-one map gives each of the group's $w$ blocks one slot. Arcs of one group are never neighbours, and $R\ge w$ guards the seam, so the spacing holds.

*Average.* Fix the offset $g$ and let $S_a$ be the sum of $z_{l-g}$ over arc $a$. For one group let $X_j$ be the sum over its arc in triple $j$. The position of the arc in its triple is a Markov chain on three places, with rows $(\frac12,\frac14,\frac14)$, $(\frac12,\frac14,\frac14)$, $(0,\frac12,\frac12)$. Its uniform law is stationary. On functions of mean zero it is $uv^T$ with $u=(1,1,-2)$, $v=(\frac16,-\frac1{12},-\frac1{12})$, so its $r$-th power has norm $\frac12 4^{-(r-1)}$. Since $|S_a|\le w$,
$$\operatorname{Var}\sum_jX_j\le Jw^2\Big(1+2\sum_{r\ge1}\tfrac12 4^{-(r-1)}\Big)=\tfrac73Jw^2 .$$
The mean of $\sum_jX_j$ is a third of the sum of $z$ over all the arcs, so at most $R/3$ in size. Picking one random slot per arc adds at most 1 per arc. So a block's squared sum averages at most $J+\frac73J+\frac{R^2}{9w^2}$. Each block has $J$ slots and there are $3w$ of them. Counting the left-over runs as total losses,
$$1-G\le\frac{3wJ}{M}\Big(\frac{10}{3J}+\frac{R^2}{9w^2J^2}\Big)+\frac RM\le10f+\frac{16f}{3J}+4f .$$
$\delta\le\frac{3wJ}M\cdot\frac2J=6f$. The bound holds for each $g$, so for any law. $\delta$ is the same for every draw, so one fixed partition does as well as the average. ∎

**From below (KNOWN here, PROVED in round two).** For independent flat windows of $w$ slots for $g$ and $h$, the box in [PARTIAL-SHIFTS](../round2/PARTIAL-SHIFTS.md) applies whatever S's clock does, if $s$ is independent of them. So $\delta$ must be of order $f$, both for $G=1$ (at least about $0.12f$) and for $1-G$ of order $f$ when $f$ is small. The price is of order $f$ from both sides.

### Exact balance and near balance are different questions

Statement 2 needs only *near* balance, and that works for every sign and every window. Certainty needs *exact* balance for every common offset that can occur. Say it ranges over $W$ consecutive values. In this protocol $W$ is the window of the keeper who announces the block, **not S's**.

**Statement 5, slow signs (PROVED, not refereed).** *Flat packet. Let every run of equal signs have at least $\max(W,w)$ slots, and put $V=\max(W,w)-1$. Suppose at least $w$ slots of each sign lie outside the first $V$ of their run. Then messages reach $G=1$ exactly, with*
$$\delta\le\frac{2V+4w+2}M .$$

*Proof.* Count offsets from the start of the window, $0\le g<W$.
* *Slots near a flip.* For $0\le d<V$ let $Z_d$ hold the slot $d$ places after the start of each run. As $g$ grows each of its slots changes sign at most once, all at the same $g$. Runs alternate in sign, so $Z_d$ sums to zero before and after. Its slots are at least one run apart, so at least $w$. That is $V$ blocks.
* *The other slots* keep one sign for all $g$, since they lie at least $V\ge W-1$ places into their run. Each $Z_d$ is balanced, so there are equally many of each sign, say $P\ge w$. A plus and a minus among them are at least $V+1\ge w$ apart. So only slots of the same sign can be too close.
* List the pluses in order round the circle, and the minuses likewise. With $t=\lfloor P/w\rfloor$, colour each list by $t$ stretches of length $\lfloor P/t\rfloor$ or one more, each stretch running through the colours $1,2,\dots$ in order. Equal colours are then at least $w$ places apart in the list, also across the seam, so at least $w$ slots apart. Each colour has as many pluses as minuses. That is at most $w(1+\frac1t)+1\le2w+1$ blocks.
* A block adds at most $2/M$ to the averaged error. ∎

Checked on 396 random slow signs: every one exact at every offset, with the spacing right.

**Rough signs.** With $W=w$, exact balance stops at windows of order $\sqrt M$:

| $M$ | $\sqrt M$ | largest $w$ with even one exact block, six random signs | where the expected number of blocks drops below 1 |
|---|---|---|---|
| 16 | 4.0 | 4 to 5 | 5 |
| 24 | 4.9 | 5 to 8 | 7 |
| 36 | 6.0 | 7 to 14 | 8 |
| 48 | 6.9 | 8 to 14 | 9 |
| 64 | 8.0 | 9 to 14 | 11 |
| 256 to 16384 | | not run | $1.25\sqrt M$ |

(NUMERICAL. The searches are an exact integer programme. The last column counts blocks as if a block's sums at different offsets were independent. They are, for independent random signs.) So the $\sqrt M$ guessed in SEARCH-CLOCK from the theorem on independent vectors does carry over. That it can't be much more is proved below. One exact block isn't a whole exact partition, so the true limit for certainty may be lower.

**Near balance** shows no such threshold (NUMERICAL). With $w=W$ from $\frac12\sqrt M$ to $M/16$ and $M$ up to 4096, the loss stays at $3.9f$ to $5.0f$ for random signs and $1.2f$ to $4.5f$ for two long runs. The proof's partition isn't tuned to slow signs. Statement 5's is, and loses nothing.

### When is the test exactly certain?

* **Four sufficient cases (PROVED).** The pattern is slow, as in Statement 5. Or one of the three clocks is perfect (with DATED's conditions on $M$ and $w$). Or $h-g$ is known. Or there is a partition into blocks, spaced by $w$, that balances for every common offset that can occur. One case of the last: $z$ sums to zero on every class modulo some $c\ge w$ that divides $M$.
* **For almost every sign no such block exists (PROVED).** *Let the common offset range over $W\le w$ consecutive values. For a random balanced sign the chance that even one block is balanced for all of them is at most $(M+1)^{1+M/w}2^{-W}$.* With $W=w$ this goes to zero once $w$ is well above $\sqrt{M\log_2M}$, so at any fixed $f$. *Proof.* Slots of $B$ are $w$ apart, so the slots used at different offsets are all different. For independent signs the $W$ sums are independent, and each is zero with chance at most ½. There are at most $(M+1)^{M/w}$ blocks, and a random sign is balanced with chance at least $1/(M+1)$. ∎
* That rules out certainty *for this kind of protocol*. Whether some other message protocol is certain at order $f$ is **OPEN**.

### Numbers (NUMERICAL)

**Full simulation**, $M=12$, all operators on $M^3$ dimensions, S's offset 0, 1, 5 and 11: $G$ and both errors are the same to six decimals for every $s$ and match the formulas. With $w_A=w_B=2$: $G=1$ for the alternating and two-run signs, 0.833 for the near-periodic and random ones, error 0.375.

**PPT limits**, which no message protocol can beat. $M=4$, G at mean error 0.1, then the least error for $G=1$:

| Sign, $w_A,w_B$ | $w_S=1$ | $w_S=2$ | $w_S=4$ | S reads Fourier only |
|---|---|---|---|---|
| +−+−, 1, 2 | 0.671, 0.360 | same | same, 0.671, 0.360 | 0.671, 0.360 |
| +−+−, 2, 2 | 0.622, 0.383 | 0.517, 0.411 | 0.499, 0.412 | 0.499, 0.412 |
| ++−−, 2, 2 | 0.652, 0.403 | 0.520, 0.460 | 0.502, 0.465 | 0.502, 0.465 |

The first row is Statement 1's second consequence. When both keepers are unsure, S's clock helps somewhat at these tiny sizes. Statement 2 says it is only a matter of constants, plus exact certainty. (A few exact-certainty runs stopped at reduced accuracy.) At $M=6$ the least error for $G=1$ is still below ½ in every case with $w_A=w_B\le3$, so PPT does not show a full lock.

**Unrestricted joint test (KNOWN: Deutsch and Jozsa)**, flat packet: $G=1$ for every window, by measuring $h-g$ and asking "flat or not?". It isn't free for the records: a named slot is misread with chance $2(M-1)/M^2$.

**The proof's partition**, worst common offset out of all $M$, in units of $f$:

| Sign | $(1-G)/f$ | $\delta/f$ |
|---|---|---|
| two long runs | 1.3 to 2.1 | 4.8 to 5.7 |
| alternating | 3.7 to 4.1 | same |
| near-periodic, random | 4.2 to 4.7 | same |
| waves of half-period $w$, $2w$, $4w$ (built to resonate) | 4.0 to 5.4, 3.1 to 3.6, 2.4 to 2.9 | same |

$M$ from 48 to 768, $w=3,6,12$. At fixed $f$ the figures don't grow with $M$. So slow patterns are cheaper than fast ones, by a constant. A searched partition does better: at $M=96$, $w=5$, common offset wholly unknown, a random sign costs $1-G=0.8f$ and $\delta=2.9f$. The alternating and two-run signs cost no loss at all.

**A sign with no good block.** $M=16$, $w=3$, common offset in a window of 6: `+-+-+---++-+--++` has not one balanced block, so this kind of protocol can't be certain. The joint test is. No sign makes messages fail by more than order $f$: Statement 2 excludes it.

## 3. Packets that are not flat

**S's own offset still costs nothing**, because Statement 1 never used flatness. The lead expected a cost here, and that is **FALSE** if a keeper knows where it is. What costs is the offset *common to all the readings*, relative to the event. That blurs the packet's shape for a joint test too.

**Statement 3, joint test (PROVED).** *Let $\eta$ be the overlap between the packet's shape moved by the true offset and by the best guess of it. If $h-g$ is known, $1-G\le2(1-\eta^2)$ on average, for every balanced sign.* *Proof.* Test for the guessed packet $\tau$. The true one fails with chance $1-\eta^2$. The signed one is orthogonal to the true one, so it passes with chance at most $1-\eta^2$. ∎

For a bell shape with standard deviation $\sigma\gg1$ slots and a common offset uniform over $W$ slots this is $(W^2-1)/24\sigma^2$: quadratic. For a flat packet with hard ends on a line it is at most of order $W/M$.

**Statement 4, messages (PROVED, not refereed).** *Let $|c_i|^2$ be single-peaked with greatest value $m$, and $\theta=wm\le\frac1{20}$. With the partition above and the test for the guessed shape in each block,*
$$1-G\le28\,\theta+5(1-\eta^2)\ \text{(averaged)},\qquad\delta\le12\,\theta .$$
For a bell shape $\theta\approx0.4\,w/\sigma$.

*Proof.* Put $P=|c_{l-g}|^2$, $Q=|c_{l-g_0}|^2$, $D=\sqrt{PQ}\le m$, with $g_0$ the guess, and $q_B=\sum_BQ$. The amplitudes are taken positive.
* *Block weight.* $q_B$ is at least the sum over triples of the least $Q$ in each. $Q$ rises and falls once, so its total variation is at most $2m$, and the left-over slots hold at most $4\theta$. So $q_B\ge\frac1{3w}(1-10\theta)\ge\frac1{6w}$.
* *Flat packet refused.* The chance is $1-\sum_B(\sum_BD)^2/q_B\le1-(\sum_lD)^2=1-\eta^2$ by Cauchy–Schwarz.
* *Signed packet accepted.* The chance is $\sum_B(\sum_BzD)^2/q_B\le6w\sum_B(\sum_BzD)^2$. The arcs' sums satisfy $\sum_aS_a^2\le\theta$, so the chain gives variance at most $\frac79\theta$ per group. The mean per group is at most $\frac13(\kappa+4\theta)$, where $\kappa$ is the overlap of the guessed packet with the signed one, and $\kappa^2\le1-\eta^2$ as in Statement 3. So the total is at most $6w[m+\frac3w(\frac79\theta+\frac19(\kappa+4\theta)^2)]\le20\theta+4\kappa^2+64\theta^2\le24\theta+4(1-\eta^2)$. Left-over runs add at most $4\theta$.
* *Record error.* At most $2Q/q_B\le12wQ\le12\theta$. ∎

**Which scale decides? (NUMERICAL)** Loss of the *joint* test, bell packet, $\sigma=24$ slots. $\ell$ is the pattern's run length:

| $W/\sigma$ | 0.3 | 1.0 | 2.0 | 8.0 | wholly unknown |
|---|---|---|---|---|---|
| one flip in the middle | 0.002 | 0.029 | 0.10 | 0.28 | 0.32 |
| $\ell=2\sigma$ | 0.001 | 0.016 | 0.055 | 0.12 | 0.14 |
| $\ell=\sigma$ | 0.0000 | 0.0001 | 0.0002 | 0.001 | 0.002 |
| $\ell\le\sigma/2$ | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| ceiling | 0.004 | 0.045 | 0.17 | none | none |

The last column is a separate calculation. With the origin unknown only the two momentum distributions count, and the loss is one minus their total variation distance.

* **Records against each other:** $w/\sigma$. Sets the message price, for every pattern. The random-arc protocol gave $\delta\approx1.6\,w/\sigma$, and $1-G$ up to about $0.9\,w/\sigma$ when $W\ll\sigma$.
* **Clocks against the event:** $W/\sigma$, squared, and only if the pattern is slow. If its runs are shorter than about $\sigma$, the origin needn't be known at all for a joint test.
* **Clock error against the pattern's own scale:** doesn't set the price. A clock error of many runs costs only order $w/\sigma$, or $f$ on a flat packet. This ratio decides one thing: whether a flat packet can be tested with *exact* certainty (Statement 5). So the plan's guess that it sets the price is **FALSE**, but it does mark the line between certain and nearly certain in this protocol.

## 4. Does finding a hidden cause need one perfect clock somewhere?

**No. It needs the two records to agree about time to within a small fraction of the packet's length.** They needn't be right about the event, only about each other. The signal's holder needs no clock, only a careful Fourier reading and the willingness to share it. If the packet has a shape and the influence varies slowly across it, someone must also know roughly where the event sat, again to a fraction of the packet. A perfect clock buys only the last step, from "almost certainly" to "certainly", and in the protocols we have it is needed only for patterns that change faster than the clock error.

If neither keeper's clock can be tied to the other's, the [full lock](../THEOREM.md) stands, even with a perfect S. So the missing resource is agreement between keepers, not a master clock.

## What was tried and failed

| Attempt | Outcome |
|---|---|
| Treat S's uncertainty as an independent shift of the pattern | FALSE. It is tied to $g-s$ and $h-s$ |
| S announces its block, as in DATED | Spoils the balance when $s$ is unknown. Alice should announce it |
| Fixed arcs, every second one | A wave of half-period $w$ then fills a block with one sign: $G=0$ at some offsets |
| A fair coin per pair of arcs, even and odd pairs kept apart | Spacing right, but a wave of half-period $2w$ defeats it |
| Blocks balanced for every offset at once | Works for slow signs. Fails for almost every sign once $w=W$ is well above $\sqrt{M\log_2M}$ |
| Find a sign where messages fail outright | None exists, by Statement 2 |

## Limits

* The offset must be constant during a run. A clock that runs fast or slow across the packet is not a shift, and Statement 1 does not cover it.
* The circle matters. Hard ends or a shape are Statement 4's business.
* $z$ and the packet's phases are known, all three cooperate, and the window for $h-g$ is certain.
* One row is a handled original and one a rebuilt copy, as in DATED. Audits cover only runs where the rows name the same slot.
* The errors are averages. Left-over slots give no information, and slots in the tails of a bell packet can be hit harder.

## What this leaves open

1. Can messages be *exactly* certain at a record error of order $f$ when no clock is perfect and the sign is generic? PPT at $M=4$ and 6 doesn't forbid certainty below ½. This matters only to specialists in local operations.
2. A clock whose *rate* is uncertain. The phase S reads then depends on the slot, so S's clock may matter after all. This is closer to real hardware than a constant offset.
3. A lower limit on the message price for packets that are not flat.

## Running it

`OPENBLAS_NUM_THREADS=1`, one process. `sim` 2 s, `balance` 11 s, `exact` 6 s, `bell` 3 s, `blocks` 45 s, `sdp3` 60 s, `sdp2 0`, `1` or `2` about a minute each.
