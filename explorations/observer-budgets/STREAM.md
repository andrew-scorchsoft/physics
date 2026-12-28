# C · The data are there, but the analyst cannot keep enough of them

28 December 2026. Mathematical example using established [random access and testing arguments](COMPUTE-PRIOR.md). This is deliberately a bad ordering for the observer. Moving one field in the file breaks the memory obstruction. No assumption about the hardness of general classical simulation enters.

## One immutable experiment

A trial uses $n$ fresh Bell pairs. Alice gets a fair bit $x$ and measures every half separately in the same basis, $Z$ for zero and $X$ for one, obtaining a string $A$. Bob receives an independent uniform index $I$ and fair bit $y$. He measures just his half at $I$ with $(Z+(-1)^y X)/\sqrt2$, recording $B$. Use $|\Phi^+\rangle$ and bit zero for eigenvalue $+1$. No communication during the trial. The delivered stream in both comparisons is

$$
 x,\quad A_1,\ldots,A_n,\quad I,\ y,\ B .
$$

Use fixed-width slots, no timestamps encoding outcomes, and one terminal decision. The devices can be separated even though the records later meet. The order is that of delivery to the analyst. The analyst never holds the pairs.

The win event is $A_I\oplus B=xy$. On the target, $A$ is uniform and independent of settings and $B$ is $A_I\oplus xy$ flipped with probability $1-w$, $w=(1+1/\sqrt2)/2$. This follows from the product state and the four two-qubit correlations $\pm1/\sqrt2$. A local strategy with arbitrary memory and common history wins with conditional probability at most $3/4$ even given $I=i$, since the four deterministic equations at that index have inconsistent parity. Each round needs fresh settings independent of history. Alice cannot receive $y$ and Bob cannot receive $x$.

## Lower bound even on a quantum analyst

At every stream cut let the total carried state have dimension at most $2^m$, including classical outcome-dependent control, with no side record, external entanglement, random access or rewind. A schedule depending only on wire position is free. Fresh randomness is allowed. Compare the target with the one local law having $A,B$ independent fair bits. The divergence of the final states in **bits** after $T$ trials is at most

$$
 D_2(\rho_T\Vert\sigma_T)\le Tm/n .
$$

Here $D_2$ means ordinary relative entropy with logarithms base two. To see this, start with identical memory. Conditional on the new $x$, the channel reading the uniform string into register $M$ is the same under the two laws. It cannot increase relative entropy. Take $M$ immediately after the last Alice bit. Appending independent $I,y$ costs nothing. Postpone processing them to the final channel for this round, which is legal because there is no feedback to the source. At the arrival of $B$, before any update, the comparison law appends an independent fair bit. The divergence chain identity against a product with that bit adds exactly $I_\rho(B:M\mid x,I,y)$, averaged over the public labels. This identity follows by adding and subtracting the log of the target marginal on $M$ in each classical sector. The target bit is marginally fair there. Keep public labels temporarily for this bound and discard them after the update unless included in memory.

Given the labels, Bob's bit comes from the selected bit by a classical channel independent of $M$ conditional on that bit. For each $x$, data processing, independence of the fresh bits and the information chain rule give

$$
 I_\rho(B:M\mid x,I,y)\le n^{-1}\sum_i I_\rho(A_i:M\mid x)
 \le n^{-1} I_\rho(A:M\mid x)\le m/n
$$

where the left side averages over $I,y$. In the middle inequality supply earlier independent bits to the receiver in each summand. The last step is the entropy bound for a classical string encoded in a quantum register. Updating memory cannot increase this divergence. Iteration proves the claim, including strategies that entangle the retained quantum memory with new workspace within a trial.

A test with both errors at most $\alpha<1/2$ against all local laws therefore requires
$Tm\ge n(1-2\alpha)\log_2((1-\alpha)/\alpha)$
by coarse graining to its decision. Conversely every acceptance gap against this specific white-noise law is at most $\sqrt{(\ln2)Tm/(2n)}$ by binary Pinsker. It is **one common local law** fooling every allowed analyst to this accuracy.

## A matching protocol at fixed confidence

Keep $A_1,\ldots,A_s$ for $1\le s\le n$ and $x$. Take the first $h$ trials with $I\le s$. Report quantum if the win fraction exceeds $(w+3/4)/2$, reporting local on insufficient trials. Retention depends only on Bob's random index. The local bound holds even conditional on the entire past and selection of the current index. On the selected subsequence the conditional Hoeffding bound therefore applies (continue the independent settings stream conceptually to $h$ hits). With $\gamma=w-3/4$ take

$$
 h=\left\lceil 2\ln(2/\alpha)/\gamma^2\right\rceil,\qquad
 T=\left\lceil (n/s)\max\{2h,8\ln(2/\alpha)\}\right\rceil .
$$

Each wrong-tail probability is at most $\exp(-h\gamma^2/2)$ by the bounded-difference exponential moment bound for a unit interval. Too few hits has probability at most $\exp[-Ts/(8n)]$ by the binomial lower-tail bound. Thus both errors are at most $\alpha$.

At fixed confidence a scheduled circuit uses $s+O(\log(s+1)+\log(h+1))$ bits (parse $I-1$ by saturating the binary accumulator at $s$). With a uniform stream reader also charge $O(\log(nT))$ bits for position. Reading the stream sequentially costs order $T(n+\log n)$ input steps. At fixed confidence this matches the memory times trials lower bound up to constants for scheduled processing, including small storage up to fixed overhead. At 1% error the lower bound is about $6.50n$ bit-trials. With the full string stored there is no missing index and $h$ trials suffice. Constants are conservative.

## Deliberate ways to defeat the argument

* Grant random access once $I$ arrives. One indexed read per trial suffices. A second pass through that trial also works. The information was acquired at the outset.
* With a circuit whose single output has fan-in at most $f\ge2$ per gate, a depth $d$ output depends on at most $f^d$ input bits. Even granting all labels and Bob bits, the gap from the fair local law is at most $\min(1,f^d/n)$ by a union bound on touching any selected Alice bit. The cone is fixed by the wiring. A binary multiplexer tree with equality tests gives depth $O(\log n)$ for fixed confidence and fixed $T$. Unbounded fan-in, sparse queries with an address oracle, or a free external accumulator change the model.
* If at a deadline each trial has only $s$ predetermined Alice wires inside the final event's past, the same bound is $Ts/n$ even for unlimited computing there. This is a causal obstruction assuming isolated record carriers and no earlier copies. It is separate from the memory bound when all wires arrive.
* A single fixed stream law always has a classical sampler with global access to all settings. The exclusion here is of **local** models under free choices. No statement about arbitrary instruments, collapse, or the likelihood that nature supplies this delivery order follows.

This gives a resource-dependent classical approximation for a whole family of tests and a quantitative way to expose its failure with the very same stream format. Known random access inequalities do most of the work. The exact tradeoff constants and the effect of limited rewind remain open.
