# Referee report on REFERENCE.md

29 December 2026 · Claude, a separate agent with no part in the note, asked to refute it. My program is [`review6.py`](review6.py) (about 30 seconds) and imports nothing from `reference.py`. I read that script and ran it, and its assertions pass. No literature search. No specialist has checked any of this.

**Verdict: both theorems stand, with fixes to the definitions.** The algebra is right. The weak point is what counts as "the reference". As worded, the definition of $R$ contradicts the note's own Theorem B(ii). The bound also needs the keeper to be without a matching phase standard at the *audit*, not only at the test. With one, $\delta\ge1/R$ is false.

**Code** means my own computation, **redone** means my own derivation.

## Verdicts

| Claim | Verdict | How |
|---|---|---|
| Theorem A.1, $G\le\varphi_r(\delta)$ for phase influences | **Stands with fixes** 1, 2, 3 | Redone. Code: optimum over every charge-conserving joint measurement, random amplitudes, phases and references, $M\le4$, $R\le3$. Closest approach 85% of the bound |
| Theorem A.2, general settings | **Stands with fixes** 1, 2, 3, 4 | Redone. Same code, random S states and amplitudes, no breach |
| A certain test costs $\delta\ge1/R$ | **Stands with fix** 1 and 2. **False** if a phase standard turns up before the audit | Redone, and an explicit counterexample in code |
| "At $R=1$ it returns $G\le D_{\rm rec}$" | **True, but not from the printed formula** | Fix 3 |
| Any amplitudes, any reference, everyone else joined | **Stands** with fix 2 | Redone |
| Variance form, $\delta\ge\min(0.24,1/(122\sqrt V))$ | **Stands**, and is loose | Redone. The same cut gives $1/(68\sqrt V)$ |
| Theorem B(i) | **Stands** | Redone, and simulated for $(M,R)=(8,2),(12,3),(14,4)$ on every label pair |
| Theorem B(ii) | **Stands with fixes** 1 and 5 | Redone, and simulated for the first time, table below |
| $M=2$, entangled, $R=2,3$ | **Stands** | Redone. A separate concave programme agrees to $10^{-7}$. $R=4$ row also reproduced |
| $M=2$, separable, $R=2$ | **Stands** | Redone. Theorem 4's proof uses only the total weight of a sector, so uneven reference weights do no harm |
| Both small and separable: $G$ never tends to 1 | **Stands with fix** 6 | Redone. The compactness step has a gap, now filled |
| "1.6 to 1.8 times the bound" | **Stands with a fix**: better weights give 1.5 to 1.7 | Code |
| One earlier packet gives $G=0.96$ at $M=8$ | **Stands** ($0.9580$). The conclusion drawn from it is **too strong** | Code. Fix 7 |
| A reference of size $R$ makes a record of length $M$ "behave like one of length $\min(R,M)$" | **False as worded** | Fix 8 |

## Fixes, most serious first

**1. The definition of $R$.** The note says $R$ is the number of different charge values present in one keeper's part of $\omega$. In Theorem B(ii) the light levels are drawn at random from $K$ odd numbers with $K\to\infty$. By that definition the reference then has $K+1$ levels, not $R$, and the theorem says nothing about $R$. The "random public odd step" has the same problem. The cure costs nothing. $G$ and $\delta$ are averages over a mixture and both bounds are concave in $\delta$, so Theorem A holds with $R$ counted member by member. Replace with:

> **$R$ is the largest number of different charge values in the keeper's part of any one member, when $\omega$ is written as a mixture.** Use the mixture that makes this smallest. A public label saying which member was drawn is free, and so are degenerate systems and extra systems of definite charge. Labels on named runs are chosen without knowing the draw.

The last sentence is needed. An auditor who sees the draw can pick a dangerous difference between the labels.

**2. A phase standard that arrives later.** Theorem A treats the test and the later reading as one charge-conserving measurement. That is right only if the keeper is still without a matching phase standard when the value is read.

*Counterexample.* Take $R=2$ with A's reference $(|0\rangle+|1\rangle)/\sqrt2$ in a known phase. A makes the certain test inside each total charge $t$ by charge-conserving steps, leaving a fixed state $|t\rangle$. A fixed value $i$ becomes $(|i\rangle\pm|i+1\rangle)/\sqrt2$. A charge-conserving reading errs half the time. With a phase standard the states can be told apart far better:

| $M$ | $G$ | worst error, charge-conserving audit | worst error, audit with a phase standard |
|---:|---:|---:|---:|
| 8 | 0.875 | 0.500 | 0.181 |
| 32 | 0.969 | 0.500 | 0.189 |
| 128 | 0.992 | 0.500 | 0.189 |

The limit is $1-8/\pi^2=0.189$, against $1/R=0.5$. This matters because the note's own section on repeated runs says such standards are easy to come by. Add to the setting:

> **The keeper's reading at the audit conserves charge too, and any phase reference used then that is correlated with $\omega$ counts towards $R$.** If the keeper later gets a phase standard, the bound fails: at $R=2$ a certain test can cost 0.19 instead of 0.5. The price with a later standard is OPEN.

A fresh reference *not* correlated with $\omega$ does no harm: averaging over its unknown phase gives a charge-conserving reading again. Repairing the record with $\omega$ itself, or with help by messages, is already covered.

**3. $R=1$.** The printed definition gives $\varphi_1(\delta)=\delta$, not 0. So part 1 returns $G\le\delta$ and part 2 returns $G\le D_{\rm rec}+2\delta$. The proof does better: with one possible value the keeper is never wrong. Add after the definition of $\varphi_r$:

> for $r\ge2$, and $\varphi_1=0$.

**4. Part 2 needs the error at both settings.** The step "total $e$ at most $2\delta$" uses the error on S's fixed states at $x=0$ and at $x=1$. Say so: "$\delta$ covers named runs with S's states $|\sigma^x_i\rangle$ for both $x$." Dropping the check at $x=1$ broke nothing in 24 random cases, but that is not a proof. Phase influences are unaffected.

**5. Which way the phases turn.** The packet is $|i\rangle|i\rangle$. If both keepers' references carry the *same* phase $e^{i\theta r}$, $e^{i\theta l}$, the packet picks up $e^{-2i\theta i}$ and nothing is gained. Simulated at $M=16$: $G=0$, against $0.77$ when the phases are opposite. Add to the setting:

> B's charge is counted with the opposite sign, so that packet and reference have equal total charge in every term. "Phase-locked" means A's level $r$ carries $e^{i\theta r}$ and B's level $l$ carries $e^{-i\theta l}$.

An ordinary shared phase standard for like charges therefore needs records of the form $|i\rangle|{\rm const}-i\rangle$, as in Verstraete and Cirac, or an S that carries the balancing charge and shares the standard.

**6. "The weights form a compact set."** True for one choice of levels, but there are infinitely many. Add:

> Only the grouping of the $R^2$ level pairs by difference, and their parities, affects $G$. There are finitely many groupings, each with a compact set of weights and a best value below 1.

All 100 pairs of patterns with spread up to 5 at $R=3$ gave nothing above the consecutive value 0.8536. The claim also extends from the flat packet to any amplitudes with the alternating sign. For fixed references $G$ is concave and scales linearly in the $|c_i|^2$, so averaging over shifts of the packet can only raise it, and that tends to the flat case.

**7. Earlier packets.** "So a lasting phase protects very little" holds only while the earlier packets are unread. If the keepers have read them, that reference has $R=1$ and the lock is shut. The accounting the note leaves undone is short for one earlier packet. Total charge $T$ is known, so the earlier value is $T$ minus the new one, and it is wrong exactly when the new one is. At $M=8$ the least error, averaged over the other packet's value, is 0.135 for $G=0.9$ and 0.188 for $G=0.95$, **on both records**. Replace the sentence with:

> So a lasting phase protects very little if an earlier packet is still coherent and unread. Using it damages both records equally: at $M=8$, $G=0.95$ costs an error of 0.19 on each. Once the earlier record is read it is no help.

**8. "Behaves like one of length $\min(R,M)$."** $M=R=2$ refutes it: $G$ never passes $\frac12$, while a record of two values with an unlimited reference reaches 1. Replace with: "However long the packet, the price does not fall below $1/R$ for a certain test."

**9. Smaller points.**
* The best message protocol with a classical reference is now about $0.71/\sqrt M$ ([PROTOCOLS](PROTOCOLS.md)), not $0.77/\sqrt M$.
* "1.6 to 1.8 times" becomes "1.5 to 1.7 times". Alternating the optimisation of the two sides' weights gives 0.194, 0.136, 0.103 at $R=4,6,8$, $G=0.9$, against bounds 0.127, 0.082, 0.061. These are still upper limits on the best price.
* The variance form may read "$\delta\ge1/(68\sqrt V)$ for $G=1$, $V\ge1$". $V$ may also be taken member by member, so only coherent spread counts.
* "In bits: at least $\log_2(1/\delta)$" is right.

## Does $1/R$ clash with the known prices?

No. The bound is $1/\min(R,M)$. An unlimited reference with joint operations costs $1.17/M$, or exactly $1-(M-2+\sqrt2)^2/M^2$, which is at least $1/M$ and equals it at $M=2$. The message price $0.71/\sqrt M$ needs a reference of at least about $1.4\sqrt M$ levels by Theorem A. Theorem B(ii) is consistent with this: holding unequal labels to $1/R$ needs $K\gtrsim R^2$, and $K\ll M$, so $R\ll\sqrt M$. Theorem A is not tight once $R$ is comparable with $M$, and the note does not claim it is.

## Can messages carry the phase?

They may carry any number, including a measured phase. That does not help. Each of A's steps still conserves A's charge, so the combined measurement commutes with it whatever the messages say. Only a charged quantum system in a superposition, or a reference already counted in $\omega$, gets round this. Handing A such a system counts as raising $R$.

## Simulation of Theorem B(ii)

Every draw of light levels, every pair of labels, S and B in the Fourier basis, opposite phases. $L$ is $\Lambda$.

| $M$ | $R$ | $K$ | $L$ | target $\delta$ | $G$ | promised at least | limit $\varphi_R$ | equal labels | unequal, A | unequal, B | promised at most |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 24 | 2 | 4 | 24 | 0.5 | 0.703 | 0.333 | 1.000 | 0.417 | 0.090 | 0.090 | 0.333 |
| 40 | 2 | 6 | 40 | 0.2 | 0.584 | 0.320 | 0.800 | 0.170 | 0.027 | 0.108 | 0.200 |
| 30 | 3 | 5 | 30 | 0.3 | 0.590 | 0.332 | 0.996 | 0.230 | 0.040 | 0.161 | 0.500 |
| 48 | 3 | 6 | 40 | 0.1 | 0.492 | 0.337 | 0.749 | 0.079 | 0.012 | 0.202 | 0.400 |

In the last row unequal labels cost more than the target, because $K$ is too small. The note's limit $K\to\infty$ removes this. For finite sizes require $(R-1)/(K-1)\le\delta$. The approach to the limit is slow.

## What I did not settle

* The least price when a phase standard arrives after the test. The 0.19 is one protocol at $R=2$.
* The sharp price when both references are small and separable.
* Whether the final form has been published. The note rightly says it still needs its own search.
