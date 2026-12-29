# Looking for a message protocol that beats the square root

29 December 2026 · Claude · for D262, open item 1 of [`MESSAGES.md`](../MESSAGES.md) · checks in [`protocols.py`](protocols.py) (about 20 seconds) · nothing here is claimed as new · no second reader has checked the proofs.

**Answer.** I did not beat the exponent. A new protocol lowers the constant, from $0.77/\sqrt M$ to about $0.71/\sqrt M$, and at $M=12$ from $0.2326$ to $0.2055$. A proof shows that a whole class of protocols can't do better than order $M^{-1/2}$: all those in which one holder finishes its measurement while the other has only sorted, tilted or hashed its label. That covers hashes, nested blocks, designs, adaptive block sizes and many weak comparisons. What is left is a protocol where **both** holders take phase-sensitive steps in turn. A simplified model says that gains a constant too. I now believe the exponent is $1/2$, but that is a CONJECTURE.

$E$ is the error on equal labels, $U$ on unequal ones, $\delta$ the worse holder's worst case. Everything below is at $G=1$ unless stated.


> **Corrections, 29 December 2026.** From [a separate referee](REVIEW5.md), who redid the arguments with separate code. Exact wording is in the review.
> * Theorem 9 stands, and needs only average errors. Lemma 8 must say that S's label follows one holder's.
> * In Protocol 3 the two holders' errors differ, so a public coin must swap their roles for the table to give the worse one. From M = 12 up the table rests on the formula, not on simulation.

## What was tried

| Attempt | Result | Where it sticks |
|---|---|---|
| Nested or repeated hashes, overlapping blocks, designs, adaptive size | FALSE as a way past the root (Lemma 8, Theorem 9) | Only the final spread of the packet matters, not how it was reached |
| Many weak comparisons that keep coherence, then one test | Same | Same |
| Tilt to one slot $k$ with tails $1/M$, B confirms, repeat about $\log_2M$ times | FALSE. Errors fall like $\log M/M$, but the gap goes too: even with generous scoring $G\le0.046$ at $M=1024$ | The branch is nearly all on one sign, so the two packets are no longer orthogonal |
| The same with signs kept balanced: **Protocol 3** | Works. Constant falls about 8% | Balance needs tails that weigh as much as $k$ |
| S does more | No gain in Theorem 9's class, whatever S does | S's reports are free, but a report sharp enough to repair a holder's label also collapses the packet |
| Asymmetric roles | Only averages the two holders' errors | One holder is still nearly always wrong when unequal labels are tested |
| Turn Theorem 5 into messages | No exact version found | Its leaves need both holders tightly tilted to $k$ **and** sharing one random phase pattern. The first to choose the pattern does so while the other's label is still spread out |
| Alternate many tiny phase-sensitive steps ("buzzers") | Model only: price falls from 1 to $1/e$, whatever $s$ is | Each step pays in proportion to the other holder's remaining spread |
| Computer search over trees of 2 to 5 messages, $M=4,6$ | Gains at most 1% on Protocol 3 | See the table below |

## Why hashing costs what it costs

**Lemma 8 (PROVED).** *Suppose only diagonal steps have been taken. In some branch let $p,q$ be the holders' distributions for independent uniform labels, and $\psi_i^2\propto p_iq_i$ the packet's. If a packet reaches the branch with probability $P$, independent labels reach it with probability at least $P\,\|\psi\|_1^2/M$.*

*Proof.* If independent labels reach it with probability $w$, then $P=wM\sum p_iq_i$. Also $\|\psi\|_1=\sum\sqrt{p_iq_i}/\sqrt{\sum p_iq_i}\le1/\sqrt{\sum p_iq_i}$. ∎

So a hash that sorts out unequal labels leaves the packet on about $\|\psi\|_1^2$ slots. For a flat block of size $s$ this is $s/M$. A test on it costs equal labels about $1.17/s$. Changing the route changes neither number.

## Theorem 9: one holder finishing first means a square root

**Theorem 9 (PROVED).** *Take any protocol with $G=1$, public coins and any number of rounds. Suppose that in every branch one holder completes its measurement while every step of the other has been diagonal in the label. S may do anything at any time, and after that point S and the other holder may even act jointly. Then*
$$1\le 2\delta+4\sqrt{10}\,\delta\sqrt M,\qquad\text{so}\quad \delta\ge\frac{1}{2+12.7\sqrt M}.$$

*Proof.* Take first the branches where A finishes first. Let $a$ be A's final (rank-one) row, with weights absorbed, $\sigma$ S's effect and ${\rm diag}(q)$ B's effect at that moment. Put $\tilde q_i=\sigma_{ii}q_i$, scaled so that $\sum_i\tilde q_i=1$. S and B then finish with rows $c$ on their joint space, $\sum_cc\,c^\dagger=\sigma\otimes{\rm diag}(q)$. Write $v_i=a_ic_{ii}$ and let $t$ be the slot A returns, which may depend on $c$.

Let $k_0$ be the slot where $|a_i|$ is largest and $\eta_a=\|a\|^2-|a_{k_0}|^2$. Audit with $i_S=i_B=j$, $i_A=i$. A is wrong with weight at least $\eta_a$, so $\sum_a\eta_a\le M^2U_A$, where $U_A$ is A's largest error on any setting. For equal labels put $E_a=\sum_c\sum_{i\ne t}|v_i|^2$, so $\sum_aE_a\le ME_A$. The packet's total is $\sum_a\sum_c\sum_i|v_i|^2=M$.

Fix $\theta>0$. Let $L$ be the slots with $\tilde q_i<\theta$, leaving out $k_0$, and $K$ the rest. So $|K|\le1+1/\theta$ and $\sum_L|a_i|^2\tilde q_i\le\theta\eta_a$.

* Leaves with $t\in L$ have total $\sum_c|v_t|^2\le\theta\eta_a$.
* For $t\in K$, certainty means $\sum_iv_i=0$ or $\sum_iz_iv_i=0$. So $|v_t|^2\le\frac2\theta\sum_{i\ne t}|v_i|^2+2|\sum_{i\in L}z_i^xv_i|^2$ for $x=0$ or 1. Because B's effect is diagonal, $\sum_c|\sum_{L}z_i^xa_ic_{ii}|^2=\sum_L|a_i|^2\tilde q_i\le\theta\eta_a$ for each $x$.

Hence $\sum_c\sum_i|v_i|^2\le(1+\frac2\theta)E_a+5\theta\eta_a$. Sum over $a$, do the same with A and B exchanged for the other branches, and add. With $E'=E_A+E_B\le2\delta$ and $U'=U_A+U_B\le2\delta$ this gives $1\le(1+\frac2\theta)E'+5\theta MU'$. The best $\theta$ gives $1\le E'+2\sqrt{10E'U'M}$. ∎

The one place that uses "diagonal" is the last sum over $c$. If B has already made a phase-sensitive measurement matched to A's, B's effect can be large in just the direction needed while its label is otherwise well known. That is how separable instruments escape. The theorem covers Protocols 2 and 3. It says nothing about protocols where both holders have taken phase-sensitive steps before either finishes.

## Protocol 3: ask for one slot, keeping the signs balanced

1. Public coins split the slots into random balanced blocks. The holders announce their blocks. If they differ, both read. Let the block have $h$ slots of each sign.
2. A coin picks a sign class $C$ with $a$ live slots; the other class $D$ has $b$. A chooses $k\in C$ by a diagonal step with likelihoods $1$ on $k$, $\tau$ on $D$, and $\frac{a\tau-1}{a-1}$ on the rest of $C$, and announces $k$.
3. B says "yes" with likelihoods $1$ on $k$, $\tau'=\frac1{a\tau}$ on $D$, and $0$ on the rest of $C$. The formula chooses $\tau$ to even out the two holders' tails. At the start $\tau=\tau'=1/\sqrt a$.
4. On "yes", A says if its label is in the rest of $C$. No packet does that. Otherwise the packet is $(|k\rangle\pm|T\rangle)/\sqrt2$, with $T$ flat on $D$. S and one random holder measure in the Fourier basis, and the other holder does the best joint test. Both return its answer.
5. On "no", $k$ is dropped, the classes swap, and step 2 repeats. After an even number of rounds they run the flat test of Protocol 2 on what is left.

Balance holds at each branch, so $G=1$ exactly.

**The test in step 4 (PROVED).** For $D$ of size $b$ it has $E=\frac1{b+1}$, against $\frac{1.17}{2b}$ for a flat block of $2b$ slots. Take $x^2=\frac1{2(b+1)^2}$. For each guess the rows are $\sqrt{\frac12-x^2}\,(k\pm T)$ with answer $k$, and $\frac1{\sqrt2}Ql+\frac{x}{\sqrt b}(T\pm k)$ with answer $l\in D$, where $Q$ removes the flat part. Cross terms cancel, the sum is the identity, and the formula follows by adding squares.

**Exact errors (PROVED as a finite sum; `protocol3`).** Whole runs built from Kraus operators, with S included, agree to rounding for one block at $M=2,4,6,8$. They check $G=1$ and that probabilities add to 1 on every label setting.

| $M$ | Blocks only | Protocol 3, mixed by public coins | Times $\sqrt M$ | Best tree found | Separable, PPT lower limit |
|---|---|---|---|---|---|
| 4 | 0.3964 | 0.3729 | 0.746 | **0.367** | 0.3222 |
| 6 | 0.3331 | **0.2877** | 0.705 | 0.2877 | 0.2422 |
| 8 | 0.2803 | **0.2494** | 0.705 | | 0.1946 |
| 12 | 0.2326 | **0.2055** | 0.712 | | 0.1399 |
| 16 | 0.2017 | **0.1775** | 0.710 | | |
| 1024 | 0.0242 | **0.0222** | 0.711 | | |
| 65536 | 0.0030 | **0.0028** | 0.709 | | |

The $0.2326$ agrees with the [referee's](REVIEW3.md) benchmark. The mixes are linear programmes over the exact error formulas.

**Large $M$ (leading-order estimate, supported NUMERICALLY).** $E\approx1/h$. Nearly all unequal damage falls on pairs with the *same* sign, so the worst case is twice the average: $U\approx h/2M$. This gives $\delta\approx1/\sqrt{2M}=0.707/\sqrt M$. In a scan of joint tests, putting tails on both signs lowered the scaled product $EUM$ from $0.5$ to about $0.42$, which would mean $0.65/\sqrt M$. I did not build that version.

At $M=4,6$ Protocol 3 is already below the error of Theorem 5's explicit separable instrument ($0.405$, $0.305$). So that instrument isn't the best separable one. The PPT column is the fair comparison. It assumes S reports in the Fourier basis first.

## Computer search

Trees of 2 to 5 messages with general local Kraus operators, S reporting first. The search optimises a tree for given prices on the three errors, mixes the trees found by public coins, and repeats. NUMERICAL, so these are upper limits only.

* $M=4$: 174 runs gave $0.367$ at $G\ge0.99995$, from four- and five-message trees. That is 1% below the best Protocol 3 mix but still 14% above the PPT limit. A separate 100-run search with the filed script gave $0.3706$. A six-message shape gave nothing better.
* $M=6$: 144 runs found nothing better than Protocol 3's $0.2877$, 19% above the PPT limit.
* I ran the search only at $G=1$. The PPT limits at $G=0.95$ are $0.2645$ and $0.1955$.

Such small $M$ can't tell $M^{-1/2}$ from $M^{-1}$. Local optima are common, so failing to improve is weak evidence.

## Where two-way protocols seem to stick

This is a model, not a proof. The holders look for one pair of slots and share one publicly chosen random phase pattern $T$ over $s$ tail slots. Certainty needs their weights on $T$, relative to the pair, to multiply to at least 1 at the end. The other tail directions, with product weight $e^u$, must be driven to zero.

When one holder removes a little of the other tails but keeps $T$, the runs where it says "not here" lose $T$. That damages its label. The damage is charged on every value the other holder's label might still have, about $s$ times its tail weight. If the holders let $T$ shrink a fraction $h$ as fast as the rest, the total price is
$$s\int e^u\,(1-\sqrt{h(u)})^2\,du\quad\text{with}\quad\int h\,du\ \text{fixed by the end condition.}$$
One big step costs $s$. The best endless sequence of tiny steps costs $s/e$. The infinite-round effect is real in the model, but it changes a constant. It doesn't change the factor $s$. With $E\sim1/s$ that leaves $E\,U\gtrsim c/M$.

## Labels

* PROVED: Lemma 8, Theorem 9, the step 4 test, and Protocol 3's exact errors at finite size.
* NUMERICAL: the table, the constant near $0.71$, the PPT limits and the tree search.
* CONJECTURE: $\delta=\Theta(M^{-1/2})$ for all message protocols at $G=1$.
* FALSE: asking for one slot without balance reaches $\log M/M$ at a gap near 1.

## What this leaves open

1. Extend Theorem 9 to protocols where both holders take phase-sensitive steps before either finishes. The model suggests charging each step's damage times the other holder's remaining spread. A proof would settle D262 at $1/2$.
2. If that fails, the escape must use many overlapping phase patterns in a way the one-pattern model leaves out. That is where to look for a better protocol.
