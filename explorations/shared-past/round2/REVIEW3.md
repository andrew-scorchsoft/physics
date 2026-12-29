# Referee report on MESSAGES.md and STABILITY.md

29 December 2026 · Claude, a separate agent with no part in either note, asked to refute them. My own program is [`review3.py`](review3.py) (about a minute). It builds each measurement from the words of the notes and imports none of their scripts. I did open part of `messages.py`, but only its grid search, after planning mine. No literature search. No specialist has checked any of this.

**Verdict: every theorem I was asked to check holds. Nothing central is false. Round two can build on them once the fixes below are made.** The most useful ones: Bob's star measurement is not complete as worded, $4\delta$ in section 4 of STABILITY should be $4(\delta_0+\delta_1)$, "protection needs $M=2$ or…" is too strong, and the power-of-4 caveat is unnecessary. The decision note overstates one price: 33% should be 27%, or 23% with one more public coin.

How checked: **code** means exact simulation, **redone** means my own derivation, **read** means I followed the written proof.

## MESSAGES.md

| Claim | Verdict | How |
|---|---|---|
| Theorem 6: $G$, equal and unequal errors | **Stands** | Redone, and code at $M=4,6,8,12$ over every pairing and all $M^3$ label settings |
| $G=M\delta$ for $\delta\le4/(M(M+2))$ | **Stands** | Redone. The two errors cross at $y=2/M$ |
| Small-$\delta$ statement, $M\delta\le G_{\rm LOCC}\le2M\delta(1-\delta)$ | **Stands with a fix** | Redone, including Theorem 4 and the sum over pairs. Say the range shrinks |
| Theorem 7, any $n\ge2$ | **Stands with a fix** | Redone, and code at $M=4,6,8,12$ for $n=2$ and $M=4,6$ for $n=3$. State which $s$ |
| $n=2$ refinement, with the copier's error | **Stands** | The copier's error is slightly under 1, so the true cost is a little lower |
| $\delta=O(M^{-1/2})$ | **Stands** | Redone. For $n\ge3$ the constant is about 1.08 |
| $0.77/\sqrt M$ | **Stands with a fix** | True for large even $M$, whatever its divisors. Not reached at small $M$ |
| Uneven blocks $s,s+2$ always fit | **Stands** | Redone, and checked for every even $M<5000$ |
| Frozen conjecture at $M=4$ is FALSE | **Stands** | Code: $G=0.2000$ at worst error 0.0500 |
| 0.274 for trees on random pairs | **Stands**, now with explicit protocols | Different method: 0.274 with four messages, 0.259 with only two |
| "Here no label is copied" | **Stands with a fix** | Only for small $y$ |
| "Protection independent of $M$ needs $M=2$ or…" | **False as worded** | THEOREM.md is a counterexample |
| Auditor who sees the coins first defeats both | **Stands** | Code: Protocol 1 then costs $G/2$ at any $M$, Protocol 2 at least about a half |

### Simulated numbers

| $M$ | Protocol 1: $y$ | $G$ | equal | unequal |
|---:|---:|---:|---:|---:|
| 4 | 1/9 | 0.20000 | 0.01111 | 0.05000 |
| 6 | 1/3 | 0.50000 | 0.08333 | 0.08333 |
| 8 | 1/4 | 0.40000 | 0.05000 | 0.05000 |
| 12 | 1/6 | 0.28571 | 0.02381 | 0.02381 |

| $M$ | Protocol 2 at $G=1$: blocks | equal | unequal | note's limit on unequal |
|---:|---|---:|---:|---:|
| 4 | 2,2 | 0.50000 | 0.25000 | 0.37500 |
| 6 | 2,4 | 0.34763 | 0.31032 | 0.36588 |
| 8 | 4,4 | 0.27145 | 0.28661 | 0.31786 |
| 12 | 4,4,4 | 0.27145 | 0.19107 | 0.21191 |
| 12 | 6,6 | 0.18573 | 0.28254 | 0.29643 |

Every instrument is complete to $10^{-13}$, tested on a full random vector of S, Alice and Bob. For Protocol 1 this covers every pairing at $M\le8$ and one at $M=12$. For Protocol 2 it covers one block plan per size at $M\le8$. For $M=12$ and for $n=3$ I checked only that probabilities sum to 1 on every label setting. Averages over coins relabel one simulated table. I confirmed the relabelling by direct simulation for Protocol 2 at $M\le8$, and used all pairings directly for Protocol 1 at $M\le8$.

### The constant, and small $M$

Split the $M/2$ pairs of signs into nearly equal blocks. Sizes then differ by at most 2, and any even $M$ allows it. No divisor is needed, so powers of 4 are not special:

| $M$ | 4 | 6 | 8 | 12 | 16 | 64 | 256 | 1024 | $2^{20}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| best $\delta\sqrt M$, uneven blocks allowed | 1.00 | 0.90 | 0.90 | 0.94 | 0.83 | 0.85 | 0.80 | 0.78 | 0.766 |
| same, equal blocks only | 1.00 | 1.22 | 0.90 | 0.94 | 1.09 | 1.07 | 1.04 | 1.02 | 1.001 |

These use the note's proved limits. For even $M$ from 1000 to 3000 the product stays below 0.79. At $M=4$ the protocol does no better than the swap protocol's $\delta=\frac12$.

**Knock-on for the decision note.** `README.md` prices the certain test at $M=12$ by messages at $\delta=0.333$ and calls that "the best protocol we have". That is the cruder $s/M$ limit. The two-holder refinement already gives **0.2714** with blocks of 4. A public coin between blocks 4,4,4 and 6,6 gives **0.2326**. The 0.333 is a true upper limit but not our best.

### Wording fixes

1. **Definitions.** Add: "$\delta$ is the larger of the two holders' errors, maximised over fixed labels, with S's label free and the coins averaged. GAME.md's score is a mean over named slots, and its latch flips act on single latches. Our labels are exchanges of one occupied slot for another." The packet needs perfect rows with exactly one occupied slot. An erased or doubly occupied row is not covered.
2. **Step 4 of Protocol 1.** Say that B undoes S's phases *before* measuring. Say "read" on a stop includes both holders, and any guess will do.
3. **Small $\delta$.** After "no LOCC-separable gap that grows with $M$ in this regime" add: "The range shrinks as $4/M^2$, and there the protocol's gap is at most $4/(M+2)$. This says nothing about fixed $G$."
4. **Theorem 7.** "For every number of holders $n\ge2$, every $G$ **and every even $s$ dividing $M$**". For uneven blocks $s_b$ and two holders the exact limits are $\sum_b\frac{s_b}M\delta_{\rm co}(G;s_b)$ on equal labels and $\sum_b\frac{s_b^2}{2M^2}(1+\delta_{\rm co}(G;s_b))$ on unequal ones. At small $G$ the second does not go to zero, so use Protocol 1 or a coin that skips the test.
5. **Constant.** Replace "(about $1/\sqrt M$ if $M$ is a power of 4…)" by "for every large even $M$, using blocks whose sizes differ by at most 2. For $n\ge3$ the limit is about $1.08/\sqrt M$."
6. **Copying.** Replace the paragraph by: "For small $y$, A's value is her own noisy reading and B's 'yes' is a real check on his own. This fades as $y$ grows. At $y=1$ A announces a random member of the pair and B always agrees, so neither has kept anything. Both rows are rewritten after a Fourier reading, so they count as handled, not untouched."
7. **What survives.** Replace "Protection independent of $M$ needs…" by "The protection independent of $M$ that we can prove comes from $M=2$, from transcripts that hide the address **even when all shared randomness is known**, or from [independent secret shifts](../THEOREM.md)."

## STABILITY.md

| Claim | Verdict | How |
|---|---|---|
| Theorem A, constant $2(1+\kappa)$ | **Stands with a fix** | Redone. 1,800 optimised branches and 500 complete random protocols with references never broke it |
| $C=4$ for a flat packet | **Stands with a fix** | Theorem A gives $4\delta$ only without a reference. With one it gives $4(\delta_0+\delta_1)$, but $4\delta$ can be recovered, below |
| Worst-slot form, $(1+D_{\rm rec})$ | **Stands** | Redone |
| Constant attained at $\kappa=1$ and as $\kappa\to\infty$; $2(\kappa+1/\kappa)$ for two slots | **Stands** | Redone, and code for the first and last |
| Theorem B | **Stands** | Read line by line, no error. When dropping light addresses, $\delta_x$ rises to $\delta_x/(1-\delta_x)$, which the $O(\cdot)$ absorbs |
| Star counterexample, $0.4\sqrt N$ | **Stands with a fix** | Code: complete at $N=4,5,6$ with every outcome. Ratio 4.02 at $N=100$ and 8.01 at $N=400$, from one representative outcome. As worded, Bob's measurement is not complete |
| Logarithm for separable tests | **Stands** | Redone: the cancellation $y_k=4t+\frac12\sum y_j^2$, completeness, and the table, which my own costs reproduce to every printed digit. I did not simulate it as an instrument |
| Theorem C | **Stands with a fix** | Redone from Theorem A and ORDER 1c. Say what the key contains |
| Flat bank: "$4\delta<b-\ldots$" | **Not proved as worded** | It should be $4(\delta_0+\delta_1)$ |
| Section 2: joint-test costs and the necessary condition | **Stands** | Redone, except the paragraph on mixtures of blocks, which I only read |

### Theorem A

The proof is right. The unwanted overlap needs both rows to misread the same slot, and that is what makes the loss linear. Searches over single branches reach 3.998 of 4 for flat packets. For uneven ones they stay clearly below, for example 6.04 against 7.29 for weights 0.7, 0.2, 0.1. So the constant is probably not the best at middling $\kappa$, as the note says.

*Fixes.* (a) Take $\kappa$ only over slots with $p^x_i>0$, and over both settings and all branches. Otherwise an empty slot makes it infinite. (b) With a reference, $q_m(i)$ depends on $x$, so write $q^x_m(i)$. (c) Repeat beside the box that $\delta_x$ is the **mean** of the two holders' errors, while MESSAGES uses the worse one.

*Getting $4\delta$ back (my argument, not refereed).* Take flat packets, a reference held by S, and a transcript with $q^x_m(i)=w^x_m$ for every $i$. The mean error $\bar e_m$ of the branch depends only on the two holders' operations, so it is the same for both settings. Then $X^x_m\ge w^x_m(1-4\bar e_m)$, and $X\ge0$, so
$$G\le1-\sum_m\min_xX^x_m\le1-\sum_m\min_xw^x_m\,(1-4\bar e_m)\le D_{\rm rec}+4\min(\delta_0,\delta_1).$$
This fails if Alice or Bob holds something else that depends on $x$, because $\bar e_m$ then depends on $x$ too.

### Star packet

Read literally, Bob applies phases in his two $\pm$ outcomes and the plain $\sqrt{1+t}\,(1-J/N)$ in the third. His outcomes then fail to add up to the identity by 0.93 at $N=4$. If he first undoes the phases on his own row, everything works and the formulas are exact.

*Replace* "Bob, who now knows every phase, does the same coherently with strength…" *by* "Bob first undoes S's phases and Alice's signs on his own row. He then drifts coherently with strength $e'=1/(N-1)$ and outcome $\pm$, each with probability ¼. His other outcome, with probability ½, is $|0\rangle\langle0|+\sqrt{1+e'}\,(1-J/N)$ on the light slots, and it costs each light slot $1/N$."

Delete "plus a small multiple of $J/N$": at this $e'$ the multiple is exactly zero.

Add: "$\delta_{\rm wc}$ is the mean of the two holders' errors. A public coin that swaps Alice's and Bob's roles gives each holder that error." Without the swap, the worse holder has error $4/N$ and the ratio is $0.25\sqrt N$. The order $\sqrt N$ does not depend on this.

### Theorem C

*Fixes.* (a) "The shares are separable" allows a hidden common random number. If it is not part of the key, a transcript can look address-blind while S's announcement repairs the rows, which is the note's own hidden-key attack. Write: "The key includes every classical variable that correlates the shares. Given its value the shares are a product state, independent of the packet's quantum state, and block-blindness holds for each value." With that, the proof is complete. $D_j$, $\tau$ and $c_x$ are taken **without** conditioning on the key, unless the coalition knows it. I found no violation of the looser wording, but it has no proof. (b) Use $q^x_m$ in $\kappa$, since shares may depend on $x$. (c) In "When even the agreement is fragile" replace $4\delta$ by $4(\delta_0+\delta_1)$, that is $8\delta$ if both settings have error $\delta$. The version with $4\delta$ needs the condition above: nothing about $x$ in Alice's or Bob's own shares.

## For line 2 of round two

* Safe to use: both protocols, their exact errors, and $\delta\lesssim0.77/\sqrt M$ for every large even $M$.
* Compare any new protocol with $\delta=0.2326$ at $M=12$, not 0.333.
* Two messages on random pairs already reach 0.259 of the 0.274 found at $M=4$, $\delta=0.05$. Extra rounds help little there. This is a search result at one point, not a proof.
* Fix who picks labels, and when. With labels chosen after the coins, both protocols fail, and the $M^{-1/2}$ question is a different one.
* "$\delta$" is the worse holder in one note and the mean of two in the other. Public role swaps make them agree for a protocol. A lower bound must say which it uses.

## Not checked

Theorem 7 with $n\ge4$. The grid search's upper side: 0.274 is confirmed as reachable, not as the best. Imperfect rows, beyond reading that Theorem A's proof does not use orthogonality. Whether any of this is already published.
