# How much shared clock breaks the lock?

29 December 2026 · Claude, kill test and conjecture for [D261](../ROUND2.md) · checks in [partial_shifts.py](partial_shifts.py), about five minutes in all (`big` is slow) · nobody has refereed the arguments, no specialist has checked anything, and nothing here is claimed as new. [SEARCH-CLOCKS](SEARCH-CLOCKS.md) found no earlier curve of gap against record error and shared reference, but credits all the ingredients.

**Answer.** What counts is how much of the *whole packet* the relative shift is uncertain by, not how it compares with one slot. If the relative shift is uniform over a window of $w$ of the $M$ slots, a perfect test by messages costs each record an error of order $w/M$. That holds from both sides, with constants between about 0.1 and 1.2 (the lower side is a conjecture with a written argument below). So $\log_2(1.17/\delta)$ bits of shared reference are enough at error $\delta$: 3.6 bits for 10%, 6.9 for 1%, 10.2 for 0.1%. **The number of slots doesn't enter.**

**Kill condition: met for records that are evidence of the event.** Any reference good enough to say *when* the event happened, to within a fraction $f$ of the packet, opens a perfect test at a cost of about $2.3f$. A range with stable records and a locked test does exist, but only where the records tell their keepers almost nothing about the event. [MEDIUM](MEDIUM.md) reached the same verdict from the hardware side, and found the residue protocol below independently.


> **Corrections, 29 December 2026.** From [a separate referee](REVIEW5.md), who redid the arguments with separate code. Exact wording is in the review.
> * The boxed bound is **PROVED** for a pure sign under any shift law, and for any influence if the common shift is uniform and independent of the signal. "Uniform marginals are enough" is **FALSE**.
> * The 1.17 w/M protocol needs a sign that flips under a step of c ≥ w slots. A sign that sums to zero on every class modulo c costs about 2c/M. For other signs, with only the relative shift known, the price is OPEN.
> * The floor of about 0.12 w/M is **PROVED**. Its constant falls to 0.10 at w = M/2.
> * "If both keepers can date the event to f, the price is about 2.3f" was unproved as worded. [A different protocol](DATED.md) gives it for every balanced sign.
> * G → (1−p) + 4δ(1−δ/p) is reached only as M grows, and only for signs that flip under half a turn.

## Definitions

Address $i$, Alice's label $l=i+g$, Bob's $l'=i+h$, with $(g,h)$ drawn from $\mu$ afresh on every run, and $\rho=h-g$ with law $\nu$. $G$ is averaged over $\mu$. **$\delta$ is the chance that a row returns the wrong label on named runs, averaged over addresses and over the shifts that $\mu$ really produces.** Two other rules give different answers (part 8, PPT, $M=8$, $\delta=0.05$):

| Window $w$ | 1 | 2 | 3 | 4 | 6 | 8 |
|---|---|---|---|---|---|---|
| average over $\mu$ | 0.788 | 0.717 | 0.647 | 0.543 | 0.353 | 0.190 |
| worst shift that $\mu$ allows | 0.788 | 0.717 | 0.643 | 0.539 | 0.339 | 0.190 |
| worst over all pairs of labels, even ones that never occur | 0.472 | 0.398 | 0.311 | 0.268 | 0.217 | 0.190 |

The first two nearly agree. The third is a stricter audit. It doesn't restore the lock for $w=1$, since [random blocks](../MESSAGES.md) reach $G=1$ at order $1/\sqrt M$. How it scales with $w$ was not studied.

## 1. Small cases (NUMERICAL)

PPT is a relaxation, so these are upper limits on $G$ for messages, up to solver accuracy. Flat packet, alternating sign, uniform marginals, $M=8$. $M=4,6$ are in the script. The reduction was checked against a programme without it at $M=4$, to four decimals.

| Law of $\rho$ | $G$ at $\delta=0.02$ | $G$ at $\delta=0.1$ |
|---|---|---|
| known | 0.539 (one keeper's price, reached) | 0.965 |
| (i) known with probability $1-p$, $p=0.1$ / $0.5$ / $0.9$ | 0.465 / 0.236 / 0.094 | 0.899 / 0.608 / 0.383 |
| (ii) window 2 / 4 / 6 | 0.479 / 0.365 / 0.214 | 0.912 / 0.714 / 0.520 |
| (iv) von Mises, $\kappa=10$ / $3$ / $1$ / $0.3$ | 0.465 / 0.335 / 0.152 / 0.092 | 0.924 / 0.725 / 0.485 / 0.386 |
| uniform | 0.078 $=4\delta(1-\delta)$ | 0.360 |

**(iii) Independent windows of width $w$ each**, $M=4$, $\delta=0.1$, alternating sign: 0.792, 0.622, 0.421, 0.360 for $w=1,2,3,4$. Two such windows give a triangular $\rho$. The same law of $\rho$ with uniform marginals gives only 0.792, 0.499, 0.371, 0.360. So the law of $\rho$ is not the whole story: knowing something about the absolute shifts helps the coalition too. Never the reverse, because the coalition can randomise a common shift itself.

## 2. What controls it

**None of the candidates I was given is the answer.** At $M=8$, least error for a near-perfect test:

| Values $\rho$ can take, equally likely | least $\delta$ | Rényi entropies | total variation from uniform | largest Fourier coefficient |
|---|---|---|---|---|
| 0,1 | 0.179 | 1 bit | 0.75 | 0.92 |
| 0,4 | 0.251 | 1 bit | 0.75 | 1 |
| 0,1,2,3 | 0.338 | 2 bits | 0.50 | 0.65 |
| 0,2,4,6 | 0.392 | 2 bits | 0.50 | 1 |

Collision probability, min-entropy and total variation agree within each pair of rows, and the prices differ. The Fourier coefficient is 1 in both the second row and the fourth. Entropy still sets the scale: $\log_2M-H(\rho)$ is the shared information between the two labels, and the price is of order $2^{H(\rho)}/M$ for flat laws. When $\rho$ is a *mixture* of well known and unknown, one entropy fails, as family (i) shows.

**Mechanism.** The packet hides $x$ in coherence between slots a distance $t$ apart. To expose it, both rows must be displaced by the same $t$. If the shifts are independent, displacing one row alone happens just as often and gets caught. That gives $\sqrt{\delta_A\delta_B}$. If $\rho$ is known to within $w$, a displacement $t$ of one row alone with $|t|\gtrsim w$ takes the pair to labels that never occur together. It is never audited, so it is free. Only displacements that differ by less than $w$ still get caught. So the $M$ displacements fall into about $M/w$ bins that the audit can tell apart, and the two keepers act as one keeper with $M/w$ slots.

**Conjectured general bound.** Let one shift slide while the other is held fixed. Take a set of slides $I$ whose translates cover the $M$ slots $N$ times over ($N$ translates in all), and a constant $C$. Let $\eta$ be the probability of shifts $(g,h)$ where $\mu(g,h)>C\,\mu(g,h+s)$ for some $s\in I-I$. Then

$$\boxed{\;G\le D_{\rm rec}+1-\Big(\sqrt{1-\eta-2\delta}-\sqrt{N C\delta}\Big)_+^2\;}$$

Best choice of $I$, $C$. It has the form asked for: $D_{\rm rec}$, plus a cost from $\delta$, plus terms in $\mu$ and $M$. For a window $w$, stretches of $L$ slots give $\eta=2(L-1)/w$, $N=\lceil M/L\rceil$, $C=1$, so **$G=1$ needs $\delta\ge\max_L\frac{1-2(L-1)/w}{\lceil M/L\rceil+2}\approx0.12\,w/M$ for a narrow window**. For $\rho$ uniform on a subgroup of size $L$ it needs $\delta\ge\frac1{M/L+2}$. For the uniform law it gives $\frac13$ where the theorem gives $\frac12$, so use the theorem there.

*Status: CONJECTURE. The argument is written below and covers it, but nobody has refereed it.*

*Argument.* Keep the notation of [THEOREM](../THEOREM.md) and fix a branch. Let $p_i=|c_i|^2\|C_i\|^2$, $a_{l,t}=\|P_lA_{l+t}\|$, $b_{l,t}=\|P_lB_{l+t}\|$. The diagonal weight is $w=\sum_ip_i\sum\mu(g,h)\|A_{i+g}\|^2\|B_{i+h}\|^2$. Let $T$ be the correctly labelled part of $\Phi$, kept only for good shifts (those not counted in $\eta$). Let $c^2w=\mathbb E\|T\|^2$, so $c^2\ge1-\eta_m-d_A-d_B$.

1. *Cross terms.* They are at most $\sum_{i,g,h\,\rm good}\mu(g,h)\,\sqrt{p_i}\,a_{l,0}b_{l',0}\sum_{t\ne0}\sqrt{p_{i+t}}\,a_{l,t}b_{l',t}$.
2. *Tile.* Split the $t$ sum over the $N$ translates of $I$. Cauchy–Schwarz over translates, then $(\sum_{t}x_ty_t)^2\le\sum_{t,t'}x_t^2y_{t'}^2$ inside each one, gives $\sum_t\le\sqrt N\,\big(\sum_{\rm tiles}\sum_{t,t'}p_{i+t}\,a_{l,t}^2\,b_{l',t'}^2\big)^{1/2}$ with $t,t'\ne0$.
3. *Recognise the audit.* The term $p_{i+t}a_{l,t}^2b_{l',t'}^2$ is a named run at address $i+t$ where both rows are read wrongly. Its shifts are $(g,h+t'-t)$, and good shifts have $\mu(g,h)\le C\mu(g,h+t'-t)$. So the total is at most $C$ times the chance that *both* audits fail, which is at most $w\min(d_A,d_B)$.
4. So the cross terms are at most $w\,c\,s$ with $s^2=NC\min(d_A,d_B)$, and the theorem's step gives a branch probability of at least $w(c-s)_+^2$. The function $(\sqrt a-\sqrt b)_+^2$ is jointly convex, rising in $a$ and falling in $b$. Averaging over branches therefore gives the box, with $\sum_mw_m\eta_m=\eta$.

*Scope.* With uniform marginals the row state doesn't depend on the address, so $w$ depends on $x$ only through the dephased S state and any influence on S is covered. For other marginals I have only checked the reasoning for a sign on a flat packet, where $D_{\rm rec}=0$. There, a uniform $g$ alone is enough to lock, even with $h$ known. That agrees with MEDIUM's "one secret offset is enough".

**Attempts to break it (NUMERICAL).** PPT stayed below the bound for 20 laws at $M=6,8$ and three errors (smallest margin 0.043). It also did for seven joint laws at $M=4$, four of them random with non-uniform marginals, two signs and two errors. In all 14 laws of part 4 the PPT price is above the written floor. The bound is loose at these sizes, so this tests for mistakes, not for tightness.

**Family (i) has a sharp law at large $M$.** Splitting $\nu$ into its two parts gives $G\le(1-p)+p\,\phi(\delta/p)$ with $\phi(\delta)=4\delta(1-\delta)$, up to $\delta=p/2$ (immediate from the theorem). A message protocol approaches it: compare random public blocks made of pairs $\{l,l+M/2\}$, test inside the block if they agree, and use the theorem's Swap protocol if not. At $p=0.5$, $\delta=0.020$, $M=10^7$ it reaches at least 0.5758 against 0.5775. It needs $z_{i+M/2}=-z_i$. Simulated at $M=8,12$. The large-$M$ values come from a formula. So a clock known *some* of the time unlocks exactly that share of the runs.

**Residue protocol for a window.** Alice reads her label modulo $c\ge w$ and keeps that. S and Alice then read in Fourier bases, and Bob tests his row and reads $k$. Alice's residue picks out the one label compatible with $k$. Both rows then have the error of *one* keeper with $n=M/c$ slots, $\delta=1-\big(\frac{n-2+\sqrt{1+G}+\sqrt{1-G}}n\big)^2$, which is about $1.17c/M$ at $G=1$. This is for the alternating sign with $c$ odd and $n$ even. For the two-halves sign with unknown origin it is $2(n-1)/n^2$. The packet's own origin may be unknown. Simulated at $M=6$ to 16.

**Does the price settle at fixed $w/M$?** Yes, as far as I could go (NUMERICAL, $G=0.9999$):

| $w/M$ | least $\delta$ by PPT at growing $M$ | residue protocol |
|---|---|---|
| 1/2 | 0.355, 0.343, 0.338, 0.332, 0.332 ($M=4$ to 12) | 0.5 |
| 1/3 | 0.245, 0.231 ($M=6,12$) | 0.5 (it needs $M/c$ even) |
| 1/4 | 0.267, 0.179, 0.160, 0.155 ($M=4,8,12,16$) | 0.27, where the residue classes suit the sign |

At small $G$ the PPT value is well above the residue protocol and still growing with $M$. A sharp-edged window may be cheaper to exploit there. The bound allows up to $(\delta M/w)^{1/3}$.

## 3. How much clock is enough

Window of a fraction $v=w/M$ of the packet, $M\to\infty$. Left number: messages reach it (alternating sign, suitable $M/w$). Right number: the most the conjectured bound allows.

| Reference known to | $\delta=10^{-4}$ | $10^{-3}$ | $10^{-2}$ |
|---|---|---|---|
| nothing, $v=1$ | 0.0004 (exact, theorem) | 0.004 | 0.04 |
| 1 bit, $v=1/2$ | 0.02 to 0.21 | 0.06 to 0.43 | 0.20 to 0.79 |
| 2 bits, $v=1/4$ | 0.03 to 0.26 | 0.09 to 0.52 | 0.28 to 0.91 |
| 4 bits, $v=1/16$ | 0.06 to 0.40 | 0.18 to 0.74 | 0.54 to 1 |
| 6 bits, $v=1/64$ | 0.11 to 0.59 | 0.35 to 0.96 | 0.91 to 1 |
| 8 bits, $v=1/256$ | 0.22 to 0.82 | 0.66 to 1 | 1 |

**One bit already changes the power law**, from $G\approx4\delta$ to at least $2\sqrt\delta$.

**In clock terms.** Take a packet of $10^6$ slots of 1 ns, so 1 ms long, and records good to 1%. Clocks agreeing to about 8.5 µs unlock a perfect test. That is 8,500 slots. For a bell-shaped offset with $M=1024$ the written floor for $G=1$ is $\delta\ge0.002, 0.006, 0.018, 0.072, 0.25$ at $\sigma/M=0.01, 0.03, 0.1, 0.2, 0.3$. If it survives a referee it fills the row of zeros in MEDIUM's table, and MEDIUM's first open question.

## 4. What the audit means when keepers can't read absolute labels

There are three different audits, and only one of them stays compatible with the lock.

| Audit | What it needs | Does the lock survive? |
|---|---|---|
| **Is the row still what it was?** Compare with an earlier reading in the keeper's own frame | No shared reference | Yes. This is the $\delta$ in the theorem. It shows the record is *stable*, not that it is *about the event* |
| **Do the two records agree on the event?** | $\rho$ known to the tolerance wanted | No. Agreement to within $w$ slots opens the test at about $1.17w/M$ |
| **Does my record say when it happened?** | My own shift, to the tolerance wanted | No, if both keepers can. Two records good to a fraction $f$ fix $\rho$ to about $2f$, so the price is about $2.3f$. If only one can, the other secret offset still locks |

With uniform secret shifts, Alice's row, and even both rows together, carry **zero** information about the address. Reading both gives only $\rho$, which is noise from the clocks. It is fair to call the rows well kept. It is not fair to call them well audited records *of the event* until someone brings a key, and once both keepers hold a key good to 1% of the packet the test is open at an error of about 2%. An outside auditor who holds the keys and shares nothing until afterwards is consistent with the lock, but then the rule is imposed and does not come from physics.

A shift that stays the same between runs is worse still, because calibration reveals it (MEDIUM).

## Verdict

* **Locked and individually stable: yes**, at any $M$, if $\delta\ll w/M$. Example: relative offset uncertain by half the packet, $\delta=10^{-4}$, $G\le0.21$.
* **Locked and informative about the event: no.** That kills the reading in which ordinary observers with imperfect clocks are kept from finding an influence.
* This doesn't meet the programme's bar. The two-sided law is a lemma for people who work on partly correlated reference frames. Bartlett, Rudolph and Spekkens name that case as neglected (quoted in SEARCH-CLOCKS).

## What fails

| Idea | Outcome |
|---|---|
| One slot of uncertainty locks the test | FALSE. The price is only of order $1/M$ |
| Total variation, a Fourier coefficient or one entropy of $\rho$ fixes the price | FALSE. See the table in section 2 |
| Only the law of $\rho$ matters | FALSE for non-uniform marginals (family iii) |
| An additive correction to $4\delta(1-\delta)$ that is linear in $\delta$ | FALSE. For any window of at most half the packet, $G\ge2\sqrt{\delta(1-\delta)}$ for suitable signs |

## What to prove next

1. **Referee the boxed bound**, step 3 above all. Then close the constant: 0.12 against 1.17 in $\delta M/w$ at $G=1$. PPT suggests about 0.6 at $w/M=1/4$.
2. Is there a message protocol better than residues at small $G$, as the PPT values hint? Or is PPT too generous there?
3. The bound uses one displacement pairing and the theorem uses the other. A proof using both should run smoothly from $4\delta(1-\delta)$ to $\sqrt{\delta M/w}$.
4. The version worth a physicist's time is the other lock in SEARCH-CLOCKS, where records are readable and the unknown is a *phase*. Ask the same question there first: does a reference good enough for the test always let $\delta$ fall?
