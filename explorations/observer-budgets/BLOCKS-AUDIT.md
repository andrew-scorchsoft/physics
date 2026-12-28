# D129 · Audit and a stronger memory bound

28 December 2026 · OpenAI Codex. How much information must a detector carry across a cut to approach one bit of Bell evidence per pair?

## Referee check of [the independent calculation](BLOCKS-INDEPENDENT.md)

**PROVED under the given restrictions.** I checked both arguments against [F03 §1](../../papers/foundations/foundations-03/shared-settings.tex). The dangerous cases are a setting-dependent partition, discarded outcomes and a memory entangled with an uncounted environment.

* With Pauli basis projectors $P_0,P_1$ the comparison gives $\sum_j \mathrm{tr}(A^T P_j)\mathrm{tr}(BP_j)/2$ on one wire. Averaging gives $\mathrm{tr}(A^TT(B))/2$. Taking the product of the **random choices**, then extending by linearity, works for collective effects. Every positive-probability target cell pays at most $-\log_2 c$ in log likelihood ratio. Conditioning away failures could spoil this step.
* Conjugate a pure effect by the inverse square root of $I_S\otimes\mathrm{tr}_S B$ on its support. The transformed vector has squared norm exactly $r_S$. This verifies the reduction inequality independently, including zero Schmidt coefficients. For products over disjoint groups the inequality tensors by positivity of each factor.
* The ratio of the two string probabilities for $s$ selected sites is $2^{2s-j}$. Summing their maximum gives $1+\mathrm{TV}$, where $\mathrm{TV}$ is half the $\ell_1$ distance. Projecting onto one coordinate gives $\mathrm{TV}\ge 1/3$. Direct summation gives $b_1=b_2=4/3$, $b_3=b_4=40/27$. The bound sums over partitions without assigning a partition to Alice.
* On a fixed path each Kraus operator takes the incoming register and site to the outgoing register. Contracting against a site basis state gives a matrix with both dimensions at most $2^m$. Decompose initial memory as a classical mixture of pure states. This requires no coherent purification. The final trace splits into a sum over scalar amplitudes squared. Zero paths can be dropped. Rectangular matrices, hidden labels, classical feedback and unused sites cause no problem. A quantum environment that returns later must count as memory.
* A complete window on the selected side cuts at most two internal bonds. Charging both when adjoining windows touch overestimates the rank safely. For each path separately $2^n3^{-n}2^{-|S|}$ is precisely the probability of $S$ under independent $1/3$ inclusion. The remainder sums to one. There is no independence assumption on physical histories or settings. For $\ell=2m+1$ only a full window can improve the factor. For $\ell=64(m+1)$ the tilted mean exceeds the threshold by $\ell/6-m\ge\ell/12$. Chebyshev gives $32/\ell$, and the integer exponent gives the extra factor $1/2$. Exact rational summation for $0\le m\le9$ also checked both window estimates.

For single-site protocols a stronger comparison is implicit in [Renner, discussion after (19)](https://arxiv.org/pdf/2309.12290). Swap laboratories and rotate the singlet to $\Phi^+$. Use independent hidden states for Alice and Bob's simulated response on each fresh site, conditional on earlier classical answers. This implements the visibility-$1/2$ channel on the single-site effects, with domination $3/4$ since $\mathrm{tr}(B)I\succeq B$. The resulting ceiling is $n\log_2(4/3)$. That simulation does not justify applying the same channel to an arbitrary entangled effect across the sites.

## Strengthening by moving the two cuts

This is a separate derivation beyond the assertions audited above. It improves the leading coefficient in the necessary memory. The question is whether the two factors $2^m$ charged to a whole interval actually require a $4^m$ window. The endpoints can vary.

Let $D=2^m$, $L=18D$ and $J=\lfloor n/(2L)\rfloor$. Then in the same model

$$
 n-E\ \ge\ 2\left\lfloor\frac{n}{36D}\right\rfloor.
$$

**Proof.** Fix any refined nonzero path and use its order. In each complete window of length $2L$ mark a suffix of the left half and a prefix of the right half. The two lengths range independently from 1 to $L$. Let $C$ be the union of all marked intervals, excluding the final incomplete window. Put the marked tensors on the $S$ side and all others on the complement side. At most $2J$ internal bonds and exactly $|S\triangle C|$ physical indices cross. The rank bound gives

$$
 r_S\le D^{2J}2^{|S\triangle C|}.
$$

Define $P_C(S)=(2/3)^n2^{-|S\triangle C|}$. This is a product law on the membership bits of $S$, with inclusion probability $2/3$ on marked sites and $1/3$ elsewhere. Maximising the bound on $1/r_S$ separately for each $S$ gives

$$
 (2/3)^n\sum_S r_S^{-1}
 \ \ge\ D^{-2J}\sum_S\max_C P_C(S)
 \ =\ D^{-2J} Z_L^{2J},
$$

where $Z_L=\sum_z\max_{1\le t\le L}p_t(z)$ for the law on one half with a marked prefix of length $t$. Reverse the left half to obtain the same sum. The choices separate over halves and the remainder sums to one. The maximum selects a proof of a rank inequality for each term in a sum. It never changes the local comparison.

Under $p_t$, compare the log likelihood at $t$ with that at successive alternative endpoints on either side, moving away from $t$. In bits these differences form two independent walks starting at zero. Each step is $+1$ with probability $2/3$ and $-1$ otherwise, since changing the proposed endpoint by one changes the model at one fresh site. Each walk stays strictly positive at all its positive times with probability at least $1/3$. Indeed its first step can be up, then the chance of ever hitting zero from one is at most $1/2$ by stopping the martingale $2^{-W_j}$ at zero or a fixed horizon. A side with no steps succeeds automatically. Hence the probability that $t$ uniquely maximises likelihood is at least $1/9$. These unique-winner sets are disjoint, so $Z_L\ge L/9$. Exact enumeration of all strings up to $L=12$ also gives a unique-winner probability above $1/9$ for every endpoint.

The normalised rank sum is thus at least $4^J$. The same comparison as before gives domination $2^{-n}4^J$ on every branch and hence the stated bound. In particular, if $\Delta=n-E$ then $D>n/[18(\Delta+2)]$. A deficit $O(\log n)$ requires $m\ge\log_2 n-\log_2\log_2 n-O(1)$. This argument supplies no experiment achieving that deficit.

## Separate check of the all-cuts recursion

I also checked the extra calculation in [the endpoint check](ENDPOINT-CHECK.md), independently of its numerical enumeration. Writing $u=d+w$, subtract the old value at zero from the two updated terminal scores. The results are $\max(0,u-m)$ and $\max(-m,u)$, whose difference is precisely the clipped $u$. Maximising over the final colour cancels the terminal penalty. The two exponential terms in $f$ have the same multiplier in the interior because their bases multiply to two. At the top endpoint the required sign is $2f(m)-f(m+1)\ge0$, equivalent after division by $(2/a)^m$ to the inequality displayed there. Bernoulli gives $a^{2m}\ge3/4$ for $m\ge1$, exceeding $4/7$ after removing the common $2^{-m}$ factor. Reflection gives the bottom endpoint. Finally $g\ge f/2$ with equality at zero, so positivity yields the claimed $\lambda^n$ bound without any prefactor loss. The $m=0$ multiplier is $4/3$. This verifies the stronger finite deficit $n\log_2(1+2^{-m}/12)$.

## Search on the final claim

I supplemented [the initial search](COMPUTE-PRIOR.md) on 28 December 2026. The following ingredients are **KNOWN**.

* [The $k$-reduction criterion, §III.B and Theorem 1](https://arxiv.org/pdf/2501.15360) already gives the operator inequality with the Schmidt rank. [Quantum Max-flow/Min-cut, Lemma 3.6 and Corollary 3.7](https://arxiv.org/pdf/1508.04644) give the tensor cut inequality. [Ideal state discrimination with an O(1)-qubit quantum computer, pp. 2–3](https://arxiv.org/pdf/1201.6625) uses small coherent memory to discriminate candidate matrix product **input states**. Here the matrix product is in each refined detector effect.
* [Kotowski and Oszmaniec, Propositions 4–5](https://arxiv.org/pdf/2501.09339) give locality and joint measurability at a visibility of order $(\log d)/d$ on a whole system. [Palazuelos, Theorem 0.3 and §2](https://arxiv.org/pdf/1206.3695) controls the Bell violation for maximal entanglement by dimension. These are important unrestricted comparisons. Neither estimate alone charges for the coherent register carried along a detector path.

I searched web and arXiv full text for bounded detector memory, matrix product measurements, sequential POVMs, Bell game ratios, entanglement depth of effects, Schmidt-rank reduction, tensor cut bounds, product noise, geometric entanglement, change-point likelihood sums and isotropic locality. I checked indexed GitHub and Zenodo hits and searched for follow-ups to the simulation and Bell-violation papers including a December 2026 date filter. Index coverage for recent work is uncertain. I found no earlier example of this particular one-pass Bell evidence bound. This is a limited priority search.

**Open.** Can one build a one-pass detector with a deficit of the same order in $D$, even when $n/D$ is much larger than the unrestricted logarithmic loss? The comparison gives a necessary memory, without showing it is sufficient.
