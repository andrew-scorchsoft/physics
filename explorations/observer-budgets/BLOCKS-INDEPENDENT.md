# D129 · A single comparison for every grouping

Independent calculation by OpenAI Codex · 28 December 2026. Starting from the [search](COMPUTE-PRIOR.md), the question and [F03](../../papers/foundations/foundations-03/shared-settings.tex), without the proposed solution. A finite detector designer needs to know whether regrouping pairs adaptively or keeping a small coherent register removes the penalty. This is a mathematical bound in the specified model. No claim of priority.

**Failure test.** A separate simulation for each partition can give Alice different hidden states depending on Bob's question. That is illegal. Instead put independent shared classical random variables on individual wires. The price is a possibly weaker constant.

## Common comparison

Use F03's finite experiment with $n$ Bell pairs and arbitrary setting law independent of the devices. Allow any collective Alice POVM. A local comparison uses the same two POVMs on a separable state. On each pair, draw one of the six Pauli eigenstates uniformly, send its complex conjugate to Alice and the original to Bob. These prescriptions define classical responses via the Born rule. They need no quantum resource in the local model. Equivalently Bob's effects in the Bell formula undergo the unital map

$$
 T(B)=\tfrac13(B+\mathrm{tr}(B)I).
$$

Indeed the average of dephasing in the three Pauli bases preserves identity and scales each traceless Pauli by $1/3$. Thus a pointwise operator inequality $T^{\otimes n}(B)\succeq cB$ for all Bob effects implies $Q(a,b|x,y)\ge cP(a,b|x,y)$ and $E\le-\log_2 c$. This needs no change of competitor across settings, effects or histories.

For any vector $v$ on $j$ sites write $B=|v\rangle\langle v|$. Across a subset $S$ and its complement, let $r_S$ denote its Schmidt rank. Then

$$
 T^{\otimes j}(B)=3^{-j}\sum_{S\subseteq[j]} I_S\otimes\mathrm{tr}_S B,
 \qquad I_S\otimes\mathrm{tr}_S B\succeq B/r_S.
$$

Ignore the zero vector. In the Schmidt decomposition Cauchy–Schwarz bounds the squared overlap with a test vector by $r_S$ times the sum of squared overlaps with the individual weighted Schmidt terms. Those diagonal projectors are included in $I_S\otimes\mathrm{tr}_S B$. This is a positive-operator estimate, with no assertion of complete positivity after subtracting the right side.

## Adaptive, disjoint groups of size at most k

Since $r_S\le 2^{\min(|S|,j-|S|)}$, every positive effect on $j$ qubits by spectral decomposition obeys

$$
 T^{\otimes j}(B)\succeq 2^{-j} b_j B,\qquad
 b_j=(2/3)^j\sum_{s=0}^j {j\choose s}2^{-\min(s,j-s)}.
$$

Here $b_j$ is the sum over binary strings of the larger of their probabilities under independent Bernoulli $1/3$ and $2/3$ laws. Hence it is one plus their total variation, at least $4/3$ for $j\ge1$ by observing the initial coordinate. For $j=1,2$ the respective domination factors are $2/3,1/3$.

A fine-grained branch of a disjoint experiment is a tensor product of positive effects on its groups, including identity on unused sites split into singletons. The groups and order can depend on Bob's question and earlier classical answers. Tensor the inequalities on this branch, then add over all branches producing each answer. Thus

$$
 E\le n-\lceil n/k\rceil\log_2(4/3).
$$

This proof applies more generally to any effects decomposable as sums of such products, without requiring a common partition. It does not estimate the optimum.

## A persistent register, one pass

Suppose Bob takes one fresh qubit at a time and keeps at most $m$ coherent qubits between steps, plus unlimited classical history. No other quantum storage, inter-laboratory communication or preshared resource beyond the pairs is allowed. He may select the next unused site adaptively. Untouched inputs stay isolated until read once. Fine-grain the local instruments into Kraus labels, purify the initial memory by a classical ensemble of pure states and resolve the terminal trace into basis labels. On each path the resulting effect is rank one. Its amplitude on a computational input is the contraction of successive matrices between boundary vectors, with each intermediate index of size at most $2^m$. Earlier classical choices fix the matrices and the input order along this path. No fine-grained labels need be physically visible. Unused sites may be measured and forgotten.

Divide that path order into $J=\lfloor n/\ell\rfloor$ complete windows of length $\ell$ and a remainder. For a subset $S$, write $s_i$ for its count in window $i$ and $s_*$ for its count in the remainder. Then

$$
 r_S\le 2^{s_*+\sum_i\min(s_i,\ell-s_i+2m)}.
$$

To see this, put each whole window of matrices on the complement side, paying a factor two for every external $S$ index, or on the $S$ side, paying two for each complement index and at most $2^{2m}$ for the two boundary bonds. Keep the remainder on the complement side. Every crossing bond is charged at least once. Expanding the contracted expression in all crossing indices gives at most the indicated number of product terms, which bounds the Schmidt rank.

Substitution in the common comparison gives

$$
 E\le n-J\log_2 b_{\ell,m},\qquad
 b_{\ell,m}=\mathbb E_{s\sim\mathrm{Bin}(\ell,1/3)}
            2^{(2s-\ell-2m)_+}.
$$

Indeed $3^{-n}2^{-|S|}$, divided by $2^{-n}$, is the probability of that particular subset under independent inclusion with probability $1/3$. The sum factorises over windows even though the path order varies. For $\ell=2m+1$ the gain is exactly $1+3^{-\ell}$. Thus any fixed coherent register in this one-pass model has a strict rate gap.

For growing $m$ take $\ell=64(m+1)$. On $2s>\ell+2m$ the gain above one is at least half of $2^{2s-\ell-2m}$. Weighting the binomial law by $2^{2s-\ell}$ changes its parameter to $2/3$. Under that law the threshold $\ell/2+m$ lies at least $\ell/12$ below the mean, and the variance is $2\ell/9$. Chebyshev bounds the probability of failing to cross by $32/\ell\le1/2$. Thus $b_{\ell,m}\ge1+4^{-m}/4$. For $n\ge2\ell$ the deficit is at least an absolute constant times $n/[(m+1)4^m]$. In particular a deficit $O(\log n)$ requires $m\ge\frac12\log_2 n-\log_2\log_2 n-O(1)$, by taking logs when $m\le\log_2 n$ and trivially otherwise.

**Limits.** A coherent superposition of orders, revisiting processed sites, writing quantum information to future input qubits or receiving entangled ancillary memory can break the bond bound. The result excludes a near-unit rate for fixed $m$, not a positive rate. It does not supply a matching construction or an advantage for independent questions, already limited by F02. The link between the one-pass upper bound and an attainable rate remains open.
