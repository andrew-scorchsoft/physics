# D216 · Independent check of the storage trade-off

29 December 2026 · OpenAI Codex. A coding theorist could use this to rule out a gain from overlapping the input sets of separate decoders. A counterexample would need to share information across many targets without paying for that sharing in the sum of the support sizes. I checked the version of [SHARING.md](SHARING.md) with the orthonormal functions $V_i$ and $o(k)$ bits of protected information.

**Verdict on that version.** The converse and both endpoints hold. I found no gap. This is an AI proof check, with no specialist assessment. The stronger conditional argument below is a separate contribution from this check and needs its own referee.

## Attempts to break the original proof

* **One common failure.** Fixing the faults at the heavily used cells works because we fix a single pattern that retains success averaged over all messages. Record the true contents too. This costs at most $L/D$ bits and leaves the other faults independent even for a fixed message. A public lottery over designs requires worst-case budgets. An expectation over the lottery would allow deliberately failing on some draws.
* **Different bad rows for each message.** Iterated Hölder applies at each fixed message. On the messages with conditional success at least $\sigma/2$, it bounds the sum of marginal errors by $D\ln(2/\sigma)$. Their fraction is at least $\sigma/(2-\sigma)$. One common record of the exceptional indices costs $O(k/\ln k)$ bits. Recording their target values is unnecessary. The chosen record depends only on the message and the fixed pattern, so it cannot select favourable residual noise.
* **Unequal target probabilities.** Test each opposite pair with an artificial fair prior. Its average error is at most the threshold since the bound holds for each message. At distance $t$, erasing every difference contributes $p^t/2$ to optimal error, valid also for $p\ge1/2$ on the erasure channel. For flips, the central binomial term with at least half weight gives $\sqrt{p/(1-p)}e^{-At}/(2(t+1))$, including odd $t$. For $h=\ln k$ and $t\le 2h/A$ this forces $At\ge h-5\ln h-O_p(1)$. Larger $t$ already suffices.
* **Strongly correlated targets after conditioning.** Write $r_i=\mathbb E a_i^2$. The entropy bound gives $\sum r_i=o(k)$, so discard rows with $r_i>\sqrt{(1+\sum r_i)/k}$. The rest have $\|V_i-X_i\|_2^2=2(1-\sqrt{1-r_i})=o(1)$ uniformly. The residuals are orthogonal by conditioning on the earlier signs. The change in a squared correlation is at most twice the norm difference per incidence, hence $o(L)$ overall. The opposite-pair disagreement inequality follows by dropping the nonnegative square $((u+v)/2)^2$. The Bessel sum costs one per distinct cell, regardless of its incidence count.
* **Vanishing rate hidden in the construction.** Choose $1/(2+\epsilon)<\delta<1/2$ then $0<c<\min\{1-h_2(\delta), A(\delta-1/(2+\epsilon))/\ln2\}$. The greedy deletion radius $\lceil\delta d\rceil-1$ is strictly below $\delta d$. The entropy ball bound follows by giving each word in the ball probability at least $2^{-d h_2(\delta)}$ under independent Bernoulli-$\delta$ errors. The group error union bound for all groups is $O(k^{-\eta}/\ln k)$ for $\eta=(2+\epsilon)(\delta-c\ln2/A)-1>0$. Erasure decoding counts disagreements on surviving coordinates. Including padded rivals can only weaken the bound. There are $\lceil k/a\rceil d=O_{p,\epsilon}(k)$ cells and at most $kd$ incidences. The rate stays positive for fixed slack. The polynomial circuit budget covers copying to all candidates, scoring and a binary tournament, since $d=O(\ln k)$ and $2^a$ is polynomial. This is no small-constant efficiency guarantee.
* **Endpoints and success.** For $\lfloor uk\rfloor$ private bits, $\lceil h/A\rceil+C$ copies bound their total failure by $e^{-AC}$. Take $C>\ln(20)/A$ for the stated target. Use a growing extra number of copies only for the separate vanishing-error repetition claim. Fixed success and the $uH+O(k)$ allowance are compatible. The mixed coefficient $2-u$ is an infimum with the linear storage constant allowed to vary.

## A stronger converse by conditioning on prefixes

**PROVED within the same fixed-support model.** Allow any integer $0\le b<k$ with at most $2^b$ protected states. Put $n=k-b\to\infty$, $h=\ln n$ and $H_n=nh/A$. Then for success at least a fixed $\sigma>0$,

$$
 L+m\ge \frac{2n}{A}\big[\ln n-5\ln\ln n-O_{p,\sigma}(1)\big].
$$

The important case is a linear amount of protected information. The earlier near-orthogonality estimate may fail there. Conditioning the two opposite messages on the same source prefix avoids any need for near independence.

Assume $L\le 2H_n$, since otherwise the bound holds immediately. Repeat steps 1 and 2 with $D=\lceil h^2\rceil$, threshold $h^4/n$ and the original $k$ source bits. There are $O_{p,\sigma}(n/h^2)$ listed rows, forming a set $B$. A row with no residual inputs is deterministic at a fixed message and must be correct if the conditional block success is positive. Thus list indices refer to at most $L$ nonempty rows, using $O_{p,\sigma}(n/h)$ bits even when $k$ is arbitrarily large compared with $n$. The record costs at most $b+O_{p,\sigma}(n/h)$ bits. The common class satisfies $\log_2|G|\ge n-O_{p,\sigma}(n/h)$, and each unlisted row has distance at least $s=(h-5\ln h-O_p(1))/A$ between every opposite pair.

Draw $X$ uniformly on $G$ in signs. Fix $i\notin B$ and a prefix $P=X_{<i}$ of positive probability. Set $a=\mathbb E[X_i\mid P]$ and $w=h_2((1+a)/2)$. When both signs occur, take independent draws from the two opposite classes **within this prefix**. For cell $j\in R_i$ let $u,v$ be its respective conditional means and $z=(u-v)/2$. Its disagreement probability is $(1-uv)/2\le(1+z^2)/2$. Therefore

$$
 2s w \le \sum_{j\in R_i} w(1+z^2)
 \le \sum_{j\in R_i} [1+(1-a^2)z^2].
$$

Indeed $(1-w)(1+z^2)\ge a^2z^2$ since $1-w\ge a^2/(2\ln2)\ge a^2/2$ and $z^2\le1$. For a deterministic next sign, take $z=0$ and the left side vanishes.

Write $M_{ij}=\mathbb E[Y_j\mid X_1,\ldots,X_i]$, with $M_{0j}=\mathbb E Y_j$. The quadratic term is exactly

$$
 (1-a^2)z^2=\mathbb E[(M_{ij}-M_{i-1,j})^2\mid P].
$$

This follows from the two conditional means with probabilities $(1\pm a)/2$. Average over prefixes. For a fixed cell, even summing over **all** rows gives at most one, since the squared increments telescope in expectation to $\mathbb E M_{kj}^2-\mathbb E M_{0j}^2=\operatorname{Var}(Y_j)\le1$. The constant terms cost at most $L$. By the entropy chain rule, omitting listed rows loses at most $|B|$ bits, so

$$
 2s(\log_2|G|-|B|)\le L+m.
$$

Inserting the bounds proves the claim. Protect $b$ raw bits and apply the original constructions to $n$ bits to obtain the matching leading frontier with allowance $uH_n+O(n)$. Count rates against the remaining $n$ bits. For $n\ll k$, $m=O(k)$ alone need not imply $m=o(H_n)$.

## Use and limits

Worth writing with the sharp support theorem, subject to the separate literature screen and review of any strengthened proof. The useful distinction is between spending a noisy cell once and letting it influence many outputs, under a single simultaneous success test. The mathematics gives no standalone experimental prediction or universal cost in energy, gates or time. It leaves open the sharp coefficient at a prescribed positive rate $n/m$ and whether overlaps improve on disjoint short codes there.
