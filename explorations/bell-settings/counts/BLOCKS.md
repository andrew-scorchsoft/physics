# What if Bob can only join small groups?

Use [the same one-sided experiment](SPIN.md). For each question Bob may choose a different partition of his qubits into disjoint blocks of at most $k$ qubits. He makes an arbitrary joint measurement on each block independently and keeps **every** outcome. Classical postprocessing and shared mixtures of such strategies are allowed. No adaptation between blocks or shared entangled ancillas. This note assumes the Wasserstein bound of [Fang, Su, Wang and Wang, Theorem 2.1](https://arxiv.org/pdf/2610.35354#page=4), a recent preprint.

**Claim.** With $M_k=\min\{k^2/4,2k(1+\ln(6n))\}$,
$$
 K\le\frac{(14\sqrt{M_k}+\sqrt{3k/4})^2}{2s^2\ln 2}.
$$
Thus if $s$ diverges every fixed block size loses all evidence, however slowly the noise grows. At $s=0.05n^{1/4}$, the CHSH gap in SPIN requires at least order $\sqrt n/\log n$ qubits per largest block within this architecture. This is not a lower bound on circuit depth.

## Coupling to a common classical field

We use the following consequence of the cited theorem. Independent centred vectors of support diameter at most $D$ in dimension $d$ have a sum that can be coupled to a Gaussian of the same covariance with mean squared distance at most $4dD^2$. In the covariance eigenbasis, undo the theorem's square-root normalisation and bound the squared length of each independent-copy difference by $D^2$. The expected squared differences in coordinate $i$ sum to twice its variance, cancelling the denominator. Delete deterministic coordinates.

Fix a Bob setting and its partition. Let the block sizes be $n_i$. For the analysis record Alice's total spin $j_i$ on each corresponding block. These projections commute with her count for every axis, even though she does not know Bob's partition. They refine the *law*, without requiring Alice to perform any extra operation. The sectors are independent. Write
$$
 R=\max_i j_i,\qquad v=\sum_i j_i(j_i+1)/3 .
$$
Conditional on the sector list the blocks remain independent. Let $B$ be the complete vector of Bob's answers. Let $m_i$ be the three-vector of mean spin on Alice's block conditioned on its sector and Bob's block answer. Then $|m_i|\le j_i$. Conditional only on the sectors the vectors are independent and centred, since Alice's sector marginal is maximally mixed. Couple their sum $m$ to a Gaussian $G$ of matching covariance $C$ at mean squared cost at most $48R^2$, using diameter $2R$. Retain $B$ by sampling from its conditional law given $m$ and sectors. This joint law does not depend on Alice's axis.

For each axis $a$, Alice's sharp count given $B$ and sectors is a sum of independent spin measurements with mean $a\cdot m$ and variance $V_a=\sum_i V_{ia}$. By total variance its average conditional variance given the sectors is $\bar V_a=v-a^TCa$, since a maximally mixed spin has isotropic component variance $j_i(j_i+1)/3$. In particular $vI-C$ is positive semidefinite. Draw $H$ independently of $(B,m,G)$ given the sectors with Gaussian law of covariance $vI-C$ and zero mean. Then $G+H$ has Gaussian covariance $vI$.

For this fixed axis couple the sharp count to $a\cdot m+\sqrt{V_a} Z$ at root mean squared cost at most $4R$ by the scalar estimate. Here $Z=a\cdot H/\sqrt{\bar V_a}$ when $\bar V_a>0$ and any independent standard normal otherwise. Use the coupling conditional on $B$, sectors and $G$, which leaves this normal's law unchanged. Replacing $\sqrt{V_a}$ by $\sqrt{\bar V_a}$ costs at most $R$, since $0\le V_{ia}\le j_i^2$ and conditional independence before revealing $B$ gives
$$
 \mathbb E[(\sqrt{V_a}-\sqrt{\bar V_a})^2\mid (j_i)]
 \le {\operatorname{Var}(V_a\mid(j_i))\over\bar V_a}\le R^2
$$
when the denominator is positive, with zero cost otherwise. Replacing $m$ by $G$ costs at most $\sqrt{48}R$. Thus the total conditional root mean square cost is below $14R$ for $R>0$ and zero at zero.

Rescale $G+H$ to a vector $T$ of covariance $(n/4)I$, drawing a fresh such Gaussian at $v=0$. Its marginal law is exactly the same for all sectors and Bob settings. For each direction the rescaling costs mean square
$$
 \mathbb E(\sqrt v-\sqrt{n/4})^2\le 4\operatorname{Var}(v)/n\le 3k/4.
$$
Indeed $v$ is the expected sum of squared block counts along any fixed axis given the sectors. Before revealing them each centred block count has fourth moment $(3n_i^2-2n_i)/16$ by expanding a Rademacher sum. Independence and variance contraction under conditioning give the estimate and $\mathbb E v=n/4$.

We have $R\le k/2$. Conditional on $j_i$, a sharp block count is uniform on the spin levels, so with probability at least $1/3$ its magnitude is at least $j_i/2$ (count the levels). Hoeffding for the unconditional count and a union bound give $\Pr(R^2>r)\le6n\exp(-r/(2k))$. Integrating the minimum of one and this expression yields $\mathbb E R^2\le M_k$.

The local model shares $T$. Alice returns $a\cdot T$ plus fresh detector noise, while Bob samples $B$ from the constructed conditional law given $T$ for his setting. Only the **comparison** of Alice's true count with the simulated one used $a$. The law of $(T,B)$ never used it. The root mean square error before noise is at most $14\sqrt{M_k}+\sqrt{3k/4}$ by the triangle inequality. Comparing equal-width Gaussian shifts with identical $B$ as in SPIN proves the claim. Randomised block choices may be conditioned on and then mixed by convexity.

## What remains open

Can the necessary block size be raised to linear in $n$, or can a sublinear block achieve a persistent violation? The proof uses independence of disjoint blocks. An overlapping circuit would require a different argument.
