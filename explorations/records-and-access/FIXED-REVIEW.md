# Independent check of the fixed reverse experiment

29 December 2026 · OpenAI Codex · D236. The issue for a verifier is whether one preparation and one right operation can certify a reverse signal over the whole time window. I checked [the proposed bound](FIXED.md) against the [free-column assumption](COUPLING.md) and [F15 §§3–6 and 11](../joint-network-limit/manuscript.tex). A failure of the field insertions for overlapping packets, or a hidden dependence of the input on the sampled index, would defeat the argument. I tested both points.

**Verdict.** Equation (1) and its binomial consequence hold under the stated assumptions. This is an independent AI proof check. It does not settle priority or sharpness. I made no numerical tests.

## Inserting a field in the middle of a word

Write $P_j=A_j\cdots A_1$, with $P_0=I$. For fixed $i$ start at $A_iC_i$. After the first $j<i$ insertions the word is exactly $A_iP_jC_i$, since
$$
 (A_i A_j A_i)(A_iP_{j-1}C_i)=A_iP_jC_i .
$$
This reaches $P_iC_i$. For $j>i$ ordinary left multiplication by $A_j$ gives $P_jC_i$. No reordering of distinct A fields occurs. The CAR give
$$
 A_i A_j A_i=2(v_i,v_j)A_i-A_j .
$$
The real matrix $2v_iv_i^{\mathsf T}-I$ is orthogonal even if the cut distribution has atoms. Conditional on the index, its direction $v_i$ and all earlier insertions, the next unused draw still has second moment $H$. Its reflection has second moment of the same norm. Repeated values cause no problem. For $i=1$ or $i=k$ one of the two lists is empty. For $k=1$ both are empty.

For $f(P)=P^*DPy$, the step norm is exactly $\|[D,G]Py\|$ for a unitary left multiplier $G$. Realifying the output keeps that norm. The sum of squared column norms of $v\mapsto[D,G(v)]z$ is at most $2M(2\delta)^2=b^2$ for each fixed unit $z$, using the two quadratures in *one* flavour. The trace pairing of the corresponding positive Gram matrix with any conditional second moment of norm $h$ is at most $b^2h$. This justifies the costs $kb\sqrt\lambda$ and $(k-1)b\sqrt\lambda$ in root mean square. The long words supply inputs to the norm bounds. The experiment need not test those words.

## The dependent last step

A second use of the original moment $H$ at $P_k y$ would be unjustified. Instead fix the entire list of directions. The vector $P_k y$ is then fixed and the index remains uniform. This uses the independence of $y$ from the cut. The cross-flavour sign $P_kC_i=(-1)^k C_iP_k$ drops out of $f$. Thus the conditional squared cost is at most $b^2\|G_k\|/k$, where $G_k$ is the real Gram matrix of the list. Independence of different draws gives
$$
 \mathbb E\|G_k-I\|_F^2=k(k-1)\operatorname{tr}(H^2)
 \le k(k-1)\lambda.
$$
The norm triangle inequality and Cauchy–Schwarz now give $\mathbb E\|G_k\|/k\le 1/k+\sqrt\lambda$. No typical-list or distinctness assumption is needed. At the other endpoint $\|f(A_iC_i)-f(I)\|=\|[D,\mathrm i A_iC_i]y\|$, and the randomly selected pair has exactly the required cut law.

## Reduction to one time and constants

* Removing $T$ changes a unitary by at most $2\|T-I\|$ and a conjugated contraction by at most $\tau$. Conjugation by $F_{-t}$ preserves the left ball. Both $D_t$ and its adjoint fix the entire right-vacuum column, and a left letter preserves that column. Restriction to it recovers the full norm of a left difference, so an approximant within $\delta$ of $D_t V D_t^*$ lies within $\delta$ of $V$. This yields $2\delta$ for the single-letter commutator.
* Direct substitution gives $D_2^* Z_{-a}D_2=D_a^*F_{-a} D_{2-a}^* Z D_{2-a}F_aD_a$. The residual time lies in $[0,1]$. A right unitary commutes with $Z_{-a}$, so the replacement error in its commutator is at most $2\tau+4\delta$. The remaining difference $D^*Z_{-a}D-Z_{-a}$ has norm on each vector $y$ equal to $\|[D,Z_{-a}]y\|$. Both $x$ and $Rx$ are fixed unit inputs, even with an untouched reference.
* With $k=\lfloor\lambda^{-1/3}\rfloor$, the two path lengths contribute at most $2b\lambda^{1/6}$. The last step costs at most $\sqrt3 b\lambda^{1/6}$ since $1/k\le 2\lambda^{1/3}$ and $\sqrt\lambda\le\lambda^{1/3}$. This includes $\lambda=1$. Applying the result twice yields coefficient $4\sqrt2(2+\sqrt3)<24$.
* In the binomial family, redistributing multiplicities leaves the total weight per energy unchanged. Taking a real part cannot increase the absolute complex overlap. On $|a-t|\le1$ the bound $\log\cos u\le-u^2/2$ follows by integrating $\tan u\ge u$ for $u\ge0$ and using evenness. The Gaussian row integral over the real line is $\sqrt{128/(\pi r)}$. This bounds the real kernel norm and hence $\lambda$. If the mean minus probability is at least a constant $p>0$, (1) implies
$$
 \theta\ge
 \frac{2\sqrt p-2\tau}{4+24\sqrt M\,(128/(\pi r))^{1/12}}-\tau
$$
for sufficiently large $M$. With $r=\Theta(\log M)$ and $\tau=O(M^{-6})$ this gives the stated order.

**Scope.** A cut-independent random choice of the pair $(x,R)$ preserves the bound by averaging its square. A fixed marginal distribution alone need not suffice if the choice is correlated with the cut. Pointwise operator distance allows a different witness at each cut, as in the programmable example. A single atom gives $\lambda=1$ and no logarithmic improvement. The optimal exponent for a fixed comparison on the binomial orbit remains open.
