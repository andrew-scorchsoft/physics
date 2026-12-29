# What a shared phase reference must cost the records

29 December 2026 · Claude · line 1b of [ROUND2](../ROUND2.md) · checks in [`reference.py`](reference.py) (about 15 seconds) · no second reader has checked the proofs, and no specialist has read them.


> **Corrections, 29 December 2026.** [A separate referee](REVIEW6.md) redid Theorems A and B and tested them with separate code. They stand with these changes. Exact wording is in the review.
> * **R** counts charge values in each member of a mixture, with a free public label saying which member it is. As worded below, R contradicts Theorem B(ii). Slot labels must be chosen without seeing the draw.
> * **δ ≥ 1/R needs an audit that conserves the charge too.** If a matching phase standard arrives before the audit it is FALSE: with R = 2 and M = 128 there is a test with G = 0.992 at error 0.189.
> * **φ₁ is wrong as printed.** Set φ₁ = 0, so that R = 1 gives G ≤ D_rec.
> * The two keepers' phases must turn in opposite directions. Turning the same way gives no gap.
> * **FALSE:** "behaves like a record of length min(R, M)". At M = R = 2, G stops at ½.
> * One earlier packet with a known setting unlocks the test only while that packet is unread.
> * "1.6 to 1.8 times" should be 1.5 to 1.7, and the constant for charge variance improves from 1/122 to 1/68.

## Verdict

**The kill condition does not hit for long packets. It very nearly hits at $M=2$.**

* A small reference can be good enough for the test and still far too small to spare the records. Take $M$ large, an alternating sign and a reference with **two** charge levels. The gap alone can reach $1-1/M$. An unlimited entangled reference would do that at error about $1.17/M$, and the best message protocol with a classical one at about $0.77/\sqrt M$. With two levels the error at $G\to1$ tends to $\frac12$, however long the packet is.
* The rule is simple. **A keeper whose reference has $R$ charge levels pays an error of at least $1/R$ for a certain test**, even if everyone else has unlimited resources. In general
$$\boxed{\sqrt{1-G}\ \ge\ \sqrt{1-\delta}-\sqrt{(R-1)\,\delta}}$$
for influences that act by phases. As the packet grows this is reached exactly.
* So there *is* a minimum of two ends, but it is in the length of the record, not in the gap. A reference of size $R$ makes a record of length $M$ behave like one of length $\min(R,M)$.

This is a clean lemma for people working on reference frames. It is not a breakthrough.

## Setting and credit

The packet is $\sum_ic^x_i|s_i\rangle_S|i\rangle_A|i\rangle_B$ on $M$ record values, and $x$ acts on S. Keeper A's value $i$ is a conserved charge (or an energy). Everything A does, with messages, conserves A's total charge: record plus A's part of the reference. The same holds for B. S may be free. The reference $\omega$ is shared before the run and does not depend on $x$. **$R$ is the number of different charge values present in one keeper's part of $\omega$.** Degenerate extra systems are free. $R=1$ is no reference.

$G$ is the gap on all runs. $\delta$ is the worst error, over fixed labels, of a keeper later returning its own value, for the worse keeper. The reference is supplied in its state $\omega$ on named runs too, and nobody has to give it back. $D_{\rm rec}$ is the distance left once the values are dephased.

KNOWN: hiding without a phase reference, and Proposition 2 that gives $G\le D_{\rm rec}$ at $R=1$, are due to [Verstraete and Cirac (2003)](https://arxiv.org/abs/quant-ph/0302039). The use of finite references, separable or entangled, and their test error against size are due to them and to [Schuch, Verstraete and Cirac (2004)](https://arxiv.org/abs/quant-ph/0404079), Table I. The factor $\cos\frac\pi{R+1}$ below appears in another form in [Zhang and Jennewein](https://arxiv.org/abs/2501.16670). On earlier work joining $G$, $\delta$ and $R$, see [SEARCH-CLOCKS](SEARCH-CLOCKS.md). That search came **before** this result, so the final form still needs its own. Known trade-offs between information and disturbance have similar algebra and are the place to look first.

## Theorem A (PROVED). The price set by the smallest reference

Let $r=\min(R,M)$ and
$$\varphi_r(\delta)=1-\big(\sqrt{1-\delta}-\sqrt{(r-1)\delta}\big)^2=2\sqrt{(r-1)\delta(1-\delta)}-(r-2)\delta\quad(\delta\le1/r),\qquad\varphi_r=1\ \text{beyond}.$$
1. If $x$ changes only the phases of the $c_i$, then $G\le\varphi_r(\delta)$.
2. For any two settings, $G\le D_{\rm rec}+(1-D_{\rm rec})\,\varphi_r\!\big(\tfrac{2\delta}{1-D_{\rm rec}}\big)$.

This holds for the keeper with the smaller $R$. It holds even if S, the other keeper and their references are joined and unrestricted, for any $M$, any amplitudes and any $\omega$.

*Proof.* Purify $\omega$ and give the extra system to S. Let $E_{gk}$ be the joint measurement of the guess $g$ and of the value $k$ that A finally returns. It commutes with A's total charge $t$, so treat $t$ as known. In sector $t$ the packet is $v=\sum_{i\in W}v_i$, where $v_i$ has record value $i$ and reference charge $t-i$. So the set $W$ of possible values has at most $r$ members. If $k\notin W$, return a member of $W$ instead, which cannot hurt. Put
$$w=\sum_i\|\sqrt{E_{gk}}\,v_i\|^2,\qquad e=\sum_{i\ne k}\|\sqrt{E_{gk}}\,v_i\|^2 .$$
Summed over branches, $w$ is the outcome law on the dephased packet, and $\sum e\le\delta$ is A's mean error. The probability of the branch on the packet is
$$X=\Big\|\sum_i\sqrt{E_{gk}}\,v_i\Big\|^2\ \ge\ \big(\sqrt{w-e}-\sqrt{(r-1)e}\big)_+^2\ \ge\ w\,[1-\varphi_r(e/w)],$$
by the triangle inequality and Cauchy–Schwarz over the at most $r-1$ wrong values. The function $\varphi_r$ is concave and non-decreasing, with zero slope at $1/r$.

Now $1-G$ is the probability of guessing 0 at $x=1$ plus that of guessing 1 at $x=0$. For a phase influence $w$ and $e$ do not depend on $x$, so these wrong branches together use each branch once: $1-G\ge1-\varphi_r(\sum e)$. For general settings let $N$ be the total $w$ of the wrong branches. Then $N\ge1-D_{\rm rec}$ and their total $e$ is at most $2\delta$. So $G\le(1-N)+N\varphi_r(2\delta/N)$, which does not increase with $N$. ∎

**Consequences.**
* $G=1$ needs $\delta\ge1/R$. In bits: at least $\log_2(1/\delta)$ in each keeper's reference levels. A longer packet does not help.
* At $R=1$ it returns $G\le D_{\rm rec}$.
* **References with unlimited whole-number levels but charge variance $V$, such as coherent light (PROVED, poor constant).** Cut the reference to the at most $L$ levels that carry weight $1-\tau$. Each outcome probability moves by at most $\sqrt\tau$, and a fixed label's error does not mix levels. So $G\le\varphi_L\big(\frac\delta{1-\tau}\big)+2\sqrt\tau$. Keeping levels within $8\sqrt V$ of the mean gives, for $G=1$ and $V\ge1$, $\delta\ge\min(0.24,\ 1/(122\sqrt V))$. Theorem B's reference has $1/R$ of order $1/\sqrt V$, so the power is right. For a fixed number of values, Schuch and others' test error falls as $1/V$. **The records' price falls only as $1/\sqrt V$**, until it meets the packet's own limit.

## Theorem B (PROVED). It is reached

Alternating sign, $R\ge2$, $M\ge2R-2$, $\delta\le1/R$.

**(i) Shared entangled reference with $R$ levels on each side.** Messages alone reach
$$\Big(1-\frac{2R-3}M\Big)\varphi_R(\delta)\ \le\ G_{\max}(\delta,R,M)\ \le\ \varphi_R(\delta).$$

**(ii) Separable, phase-locked reference.** If A has $R$ levels while B's reference is long, messages alone still reach $\varphi_R(\delta)$ as $M$ grows. So a classical shared phase is enough, and entanglement does not lower the price $1/R$.

*Proof of (i).* Use levels $D=\{0,1,3,\dots,2R-3\}$ with weights $a_r^2$ fixed below, and $\omega=\sum_ra_r|r\rangle_A|r\rangle_B$.
1. Each keeper announces its total charge. If $t_A\ne t_B$, or if some $t-r$ is not a record value, everyone just reads. No error occurs.
2. Otherwise the packet is $\sum_{r\in D}\pm a_r|t-r\rangle$, with weight $1/M$ for each of the $M-2R+3$ full sectors. S measures in the Fourier basis, and B measures its $R$ positions in the Fourier basis. Both announce. The signs of odd levels are all opposite to that of level 0.
3. A undoes the phases and applies the measurement $\psi_{gk}$ below. It announces $k$, and both keepers write $k$.

Put $N=R-1$, $X=\sqrt{\delta/N}$, $Y=\sqrt{1-\delta}$. Take $c_l^2=1$ on the light levels and $c_0^2=2Y/X-(N-2)$, which is positive because $Y/X\ge N$. Let $a_i^2=2[c_i^2Y^2+X^2\sum_{k\ne i}c_k^2]$, and divide all $c^2$ and $a^2$ by the same number so that $\sum a_i^2=1$. Define $\psi_{gk}(k)=c_kY/a_k$ and $\psi_{gk}(i)=-c_kXs_is_k/a_i$, where $s$ is the sign pattern of the setting that is *not* $g$. The diagonal of $\sum\psi\psi^T$ is 1 by the choice of $a$. Entries between levels of opposite sign cancel between $g=0$ and $g=1$. An entry between two light levels is proportional to $X(\sum_ic_i^2-2c_l^2)-2Yc_l^2$, which is 0 by the choice of $c_0$. So the measurement is complete. Under the wrong setting every branch has amplitude $c_k(Y-NX)$, which saturates Theorem A: the gap is $\varphi_R(\delta)$. A fixed label $i$ meets level $r$ with probability $a_r^2$, so its error is at most $\delta$. Unequal labels always give $t_A\ne t_B$. ∎

*Proof of (ii).* Draw the $R-1$ light levels at random from the first $K$ odd numbers, with a public record of the draw. B's reference is flat over $\Lambda$ levels. A announces $t_A$. B checks, without damage, whether its value lies in $t_A-D$ and whether its sector is far from its ends. Then go on as before. Edges lose a fraction of at most $2K/M+2K/\Lambda$. Unequal labels pass B's check only if $i_A-i_B$ equals the difference between the actual level and another one, which has probability at most $(R-1)/(K-1)$. Let $K\to\infty$ with $K/M$ and $K/\Lambda\to0$. ∎

## Which parties need it

* **Every party whose labels are its own charge, with no exception.** One such party without a reference ($r=1$) already forces $G\le D_{\rm rec}$. If S's states have equal charge, S needs none, and its phase reading can simply be announced. If S's labels are charges, add S's part to $\omega$ in the same way.
* **The bound is per keeper.** The keeper with the smallest reference sets it.
* **Is the reference damaged?** Theorem A gives it away for free, so asking for it back can only cost more. The entangled one is used up. We did not price its return.
* **Can the record be its own reference?** Not within one run: that is the case $R=1$. Earlier runs can be, below.

## Both references small, and separable

Entanglement matters here for the *test*, not for the order of the record's price.

* **PROVED.** With finite levels on both sides a separable reference never lets $G$ tend to 1, even for endless packets. *Reason:* for product weights $p,q$ a perfect test needs $\sum_r(-1)^rp_rq_{r+d}=0$ for every $d$. As Fourier series that reads $\hat p(\theta+\pi)\hat q(\theta)=0$ for all $\theta$, which is impossible for two non-zero finite sums. The weights form a compact set, so the best value stays below 1. Shorter packets do no better, because reading which block of a long packet you are in is free. This is for the alternating sign. An entangled two-level reference has limit 1.
* **NUMERICAL.** The shortfall falls very quickly. The price stays above $1/R$-like values:

| Levels on each side, long packet | 2 | 3 | 4 | 6 | 8 |
|---|---:|---:|---:|---:|---:|
| $1-G$, test only, best weights found | 0.50 | 0.15 | 0.041 | 0.0030 | 0.0002 |
| Error at $G=0.9$, same weights | – | – | 0.201 | 0.138 | 0.109 |
| Bound from Theorem A at $G=0.9$ | 0.282 | 0.175 | 0.127 | 0.082 | 0.061 |

Eight levels a side test almost perfectly, and a gap of 0.9 still costs an error of at least 6%. The price at $R$ levels with an endless packet ignores unequal labels. That is safe if the levels are spread by a random public odd step: for fixed unequal labels at most $R-1$ steps are dangerous. For finite $M$ and messages only, the other limit is the $0.77/\sqrt M$ protocol of [MESSAGES](../MESSAGES.md). Whether that one is optimal belongs to D262.

## Exact small cases

**$M=2$, entangled.** The best $G$ over all references with $R$ levels is one semidefinite programme, because the reference weights enter linearly.

| | $\delta=0.01$ | 0.05 | 0.1 | 0.2 | 0.3 | 0.5 | Status |
|---|---:|---:|---:|---:|---:|---:|---|
| $R=2$: $\sqrt{2\delta(1-2\delta)}$, then $\frac12$ | 0.140 | 0.300 | 0.400 | 0.490 | 0.500 | 0.500 | PROVED |
| $R=3$: $2\sqrt{\delta(1-2\delta)}$, then $\frac1{\sqrt2}$ | 0.198 | 0.424 | 0.566 | 0.693 | 0.707 | 0.707 | PROVED |
| $R=4$ | 0.198 | 0.430 | 0.583 | 0.747 | 0.807 | 0.809 | NUMERICAL |
| $R=6$ | 0.199 | 0.436 | 0.598 | 0.790 | 0.883 | 0.901 | NUMERICAL |
| unlimited: $2\sqrt{\delta(1-\delta)}$ | 0.199 | 0.436 | 0.600 | 0.800 | 0.917 | 1 | KNOWN here |

With $\delta$ free the value is $\cos\frac\pi{R+1}$: it is the largest $\sum_t\sqrt{p_tp_{t-1}}$. We found no closed form in $\delta$ for $R\ge4$.

*Proof for $R=2,3$.* In sector $t$ the values 0 and 1 have weights $p_t,p_{t-1}$. If $a_t,b_t$ are the weights read wrongly, the sector's gap is at most $\sqrt{a_t(p_{t-1}-b_t)}+\sqrt{b_t(p_t-a_t)}$. A rank-one measurement reaches it. For $R=2$ only $t=1$ counts, and Cauchy–Schwarz gives $\sqrt{(a+b)(1-a-b)}$ with $a+b\le2\delta$. For $R=3$ the problem is jointly concave and symmetric, so take $p=(q,1-2q,q)$, $a_1=b_2=a$, $b_1=a_2=b$, $a+b\le\delta$. Then
$$G\le2\Big[\sqrt{\tfrac a2(2q-2b)}+\sqrt{b(1-2q-a)}\Big]\le2\sqrt{(\tfrac a2+b)(1-a-2b)}\le2\sqrt{\delta(1-2\delta)} .$$
Equality holds at $q=b=\delta$, $a=0$: two side levels of weight $\delta$, always misread. ∎

**$M=2$, separable.** For $R=2$ on both sides, $G=4\delta(1-4\delta)$ up to $\delta=\frac18$, then $\frac14$ (PROVED). *Proof.* Only the sector $t_A=t_B=1$ can be tested. Under independent labels it has weight exactly $\frac14$, whatever the reference weights. Theorem 4 of [TRADEOFF-BLIND](../TRADEOFF-BLIND.md) inside it gives $G\le\frac14\cdot4d(1-d)$ with $\frac14d\le\delta$. Flat weights and the swap protocol reach it. ∎ For $R=3$ with symmetric equal weights: 0.0396, 0.189, 0.349, 0.500 at $\delta=0.01,0.05,0.1,0.2$, against 0.0396, 0.190, 0.360, 0.640 unlimited (NUMERICAL, separable $=$ PPT for these blocks). With $\delta$ free the limit is $\cos^2\frac\pi{R+1}$.

So at $M=2$ three levels already give 94% (entangled) or 97% (separable) of the unlimited gap up to $\delta=0.1$. There the ends are nearly the whole story, and the line would be dead if $M=2$ were all.

**$M=4$, entangled (NUMERICAL).** At $\delta=0.1$: $G=0.504,0.642,0.682,0.733$ for $R=2,3,4,6$, against 0.792 unlimited. $R=4,6$ used consecutive levels only.

**Least error at $G=0.9$, alternating sign (NUMERICAL, two level patterns tried).**

| | $M=12$ | 24 | 48 | bound for every $M$ |
|---|---:|---:|---:|---:|
| $R=2$ | 0.376 | 0.317 | 0.298 | 0.282 |
| $R=3$ | 0.213 | 0.192 | 0.183 | 0.175 |
| $R=4$ | 0.172 | 0.158 | 0.153 | 0.127 |
| $R=6$ | 0.124 | 0.111 | not run | 0.082 |
| unlimited, joint operations | 0.050 | 0.025 | 0.013 | 0 |

For a fixed reference the price stops falling. Without a limit it halves each time the packet doubles.

## Repeated runs with one lasting unknown phase: first estimate

NUMERICAL, record error not priced except where stated.

* **Earlier packets are an excellent reference.** $n-1$ earlier packets with a *known* setting act as an entangled reference with $(n-1)(M-1)+1$ levels and variance $(n-1)(M^2-1)/12$. The gap on the last run, alternating sign, is 0.50, 0.71, 0.81 for $M=2$ and 0.958, 0.989, 0.994 for $M=8$ after 1, 2 and 3 earlier packets. **One earlier long packet nearly opens the lock.**
* **If every run has the same unknown setting**, the alternating sign stays hidden however many runs there are, because it looks like a shift of the unknown phase. This is Verstraete and Cirac's multi-copy case. A half-and-half sign leaks: 0.35, 0.70, 0.84 at $M=4$ for 2, 3 and 4 runs.
* **An experimenter who varies $x$ between runs** falls under the first case: whether two runs had the *same* setting is readable. So a lasting phase protects very little.
* The last run's record still costs at least $1/M$ for a certain test, since $r\le M$. This assumes the earlier packets stay in their packet states. If they are audited on fixed labels too, the accounting changes, and we have not done it.
* If the phase drifts by a random angle between runs, coherence across $m$ levels is multiplied by the drift's average $\langle e^{im\theta}\rangle$. The lock survives only when that is small for $m=1$.

## What it rules out, and what is open

* **FALSE:** "a reference good enough for the test always lets $\delta$ fall as $1/M$", or as any function of $M$ that tends to zero.
* **FALSE:** "$G_{\max}$ is the smaller of the two known ends." At $R=2$, $M\to\infty$, $\delta=0.1$ both ends tend to 1 and the answer is 0.6.
* **OPEN:** the best price when both references are small and separable. We have $1/R$ from below and 1.6 to 1.8 times the bound from the weights tried.
* **OPEN:** the price when the reference must be handed back, and the sharp constant for fixed variance.
* **OPEN:** general amplitudes. Theorem A's $2\delta$ for influences that change more than phases may be loose.

## How checked

`reference.py` attacks the bound with 4,000 random measurements, checks the saturating measurement for $R=2$ to 11, simulates the entangled protocol on every label setting for $M=8,12,16$, and solves the programmes above. The separable protocol (ii) has a proof only. All proofs were written and checked by the same agent. They need a fresh referee.
