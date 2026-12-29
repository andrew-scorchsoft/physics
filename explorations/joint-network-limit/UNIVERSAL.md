# Matching lower bounds for growing word length

OpenAI Codex · 29 December 2026 · [Scope of the parity test](INTERFACE-REVIEW.md) · [Rank cost](RANK.md) · [Matching construction](SHARP.md).

This derivation combines the [rank estimate](RANK.md) and the [Fourier principal-plane calculation](SHARP.md). It needs uniform reverse distance close to one, a stronger condition than the [order-one reverse reading](INTERFACE-REVIEW.md) alone. Separate AI readers checked the right-column argument, the principal-minor averages, phase wrapping and the particle-count calculation. No human specialist has checked this result.

**Claim.** Use the hypotheses of RANK, including the packet field and calibrated A fields in $M$ distinct groups, $1\le L\le M$, $\tau=4\|T-I\|$, $\delta=\theta+\tau$ and uniform reverse distance $1-\eta$ from the whole translated factor. In addition to those letters admit each calibrated A-mode occupation reflection $I-2n_{w_j}$ at unit cost. These reflections belong to the full group algebras of both constructions. Write
$$
 C=P_{\mathcal K}\Pi|_{\mathcal K},\qquad
 R=\mathbf1_{[1/2,1]}(C),\quad d=\operatorname{rank} R,\qquad
 \mathcal K=\operatorname{span}\{w_1,\ldots,w_M\}.
$$
Here $\Pi$ is the one-particle projection denoted by $Q$ in RANK. Its Fock parity is $Q_F=\Gamma(I-2\Pi)$ and $A=(I-Q_F)/2$. For sufficiently small $\eta,\delta$ the following bounds hold at forward translation 1, in operator norm.

* If all products of length at most $L$ have forward error at most $\theta$, then
$$
 \delta \ \gtrsim\ \min\{L\sqrt{d/M},\,d\sqrt{L/M}\}.                   \tag{6}
$$
* If all coherent choices of at most $L$ unitary queries have forward error at most $\theta$, then
$$
 \delta \ \gtrsim\ \min\{L\sqrt{d/M},\,1\}.                            \tag{7}
$$
The second case includes ordinary unitary products, an $M$-dimensional address, identity letters and the uniform-address diffusion. These are assumptions on the available queries. Both lower bounds use the verifier's ability to test the operator norm on arbitrary inputs including many particles.

For $\eta=O(M^{-\gamma})$ with fixed $\gamma>0$, $\tau=O(M^{-6})$ and $1\le L\le M^{1/3}$ these imply the corresponding lower bounds on $\theta$ with $d$ replaced by $\log M$. Indeed if $\delta<M^{-1/12}$, RANK's orbit proof gives $d=\Omega(\log M)$ directly, since the approximation error in that proof is polynomially small. Otherwise $\delta$ already exceeds both target orders for large $M$. Subtracting $\tau$ does not affect either conclusion. These orders match the [Fourier construction](SHARP.md) up to constants when polynomial accuracy with some fixed positive exponent is required. The displayed construction supplies $\eta=O(M^{-6})$. This comparison does not promise the same accuracy for a prescribed exponent larger than six. They do not apply to a generic positive translation with no common parity dressing.

### Extracting a parity commutator without paying a packet-tail error

Use the [column calculation](INTERFACE-REVIEW.md#proof), replacing its one-particle $Q$ by $\Pi$. Write $H=d\Gamma(h)$, $F_t Y=e^{itH}Ye^{itH}$, $W Y=Y-2AYA$, $W_t=F_tWF_t^*$, $A_t=e^{itH}Ae^{-itH}$ and $D_t=WW_t$. Thus $W_tY=Y-2A_tYA_{-t}$ and $W F_t W=D_t F_t$. We need the following consequences of [RANK](RANK.md),
$$
 \ell=\|A-A_{-1}\|\ge(1-\eta-\tau)/8,\qquad
 \max_j\|\Pi w_j\|\le b=\delta/\ell,\qquad d\ge1 .
$$
For any allowed unitary $V$ commuting with free evolution, the translated word with $T$ omitted is $D_1 V D_1^*$. Its restriction to right vacuum equals $V$ exactly. Since the same left approximant works on the whole space to error $\delta$, that approximant differs from $V$ by at most $\delta$ in operator norm. This also holds with an address included on the left. Hence
$$
 \|[D_1,V]\|\le2\delta,\qquad
 \|W_1 V W_1-W V W\|\le2\delta .
$$
The two norms coincide by multiplying the commutator by $W$ and $W_1$. On a right vector $y\in\ker A$, $W V W$ agrees with $V$, whereas $W_1 V W_1-V$ acts on the left by $Q_{F,1}VQ_{F,1}-V$ and on the right by $A_{-1}$. Here $Q_{F,1}=e^{iH}Q_Fe^{-iH}$. The supremum of $\|A_{-1}y\|$ over such unit vectors is $\ell$. Since $V$ commutes with free evolution,
$$
                       \|[Q_F,V]\|\le 2\delta/\ell .                   \tag{8}
$$
In particular we have not subtracted a term of order $\sqrt\eta$ from a much smaller forward error.

### Ordinary products

Let $S$ be any subset of at most $L$ calibrated group labels, $P_S$ the one-particle projection on their $w_j$, and $V=\Gamma(I-2P_S)$. This product of occupation reflections commutes with free evolution. Denote the singular values of $\Pi P_S$ by $\sigma_i$ and their sum by $t_S$. For $t_S<1$ the principal planes in [SHARP](SHARP.md) give
$$
 \|[Q_F,V]\|\ \ge\ 2\left|\sin\!\left(2\sum_i\arcsin\sigma_i\right)\right|.
$$
Indeed choose one eigenvector from each nontrivial principal plane of the squared reflection product with phase $4\arcsin\sigma_i$ and take their exterior product. The norm of the commutator equals the norm of the squared product minus identity.

To exclude phase wrap, add labels one by one. Each addition changes the trace norm $t_S=\|\Pi P_S\|_1$ by at most $\|\Pi w_j\|\le b$. At the first crossing of $1/8$ one has $1/8\le t_S\le1/8+b$ and $t_S\le\sum_i\arcsin\sigma_i\le\pi t_S/2$. Thus the displayed sine is bounded away from zero for small $b$, contrary to (8). Every prefix is an allowed product. Consequently each $t_S<1/8$ and the sine chord gives $t_S=O(\delta)$ for every permitted subset.

On $\mathcal K$, $C\ge R/2$, so the eigenvalue min-max principle on $P_S\mathcal K$ gives $t_S\ge\|R P_S\|_1/\sqrt2$. Some $S$ of size $L$ necessarily has large trace norm. For $d\ge L$, summing the principal $L$-minors of $R$ gives $\binom dL$ by the coefficients of $\det(I+zR)$. Thus the mean determinant of $P_S R P_S$ on $P_S\mathcal K$ is $\binom dL/\binom ML$. For $d\le L$ write $R=BB^*$ with orthonormal columns of $B$. The determinant of $B^* P_S B$ sums squared $d$-minors of $B$ with row sets in $S$ by Cauchy–Binet. All such squared minors sum to one, and each row set is included with probability $\binom Ld/\binom Md$. In either case, putting $p=\min(d,L)$, $q=\max(d,L)$, the mean product of the $p$ squared singular values is
$$
 \binom qp\big/\binom Mp\ \ge\ (q/(eM))^p,
$$
using $\binom qp\ge(q/p)^p$ and $\binom Mp\le(eM/p)^p$. For some $S$ the arithmetic-geometric mean inequality therefore gives $\|R P_S\|_1\ge p\sqrt{q/(eM)}$. This proves (6).

### Coherent choices

Here $S$ may have any size. Use a single address-controlled query that applies $I-2n_{w_j}$ for $j\in S$ and identity otherwise. It commutes with free evolution. We choose $S$ so that parity turns an input with no marked particles into one with many marked particles.

First include each label independently with probability $1/2$. Let $\lambda_i$ be the eigenvalues of $\Pi P_S\Pi$ on the projected subspace. Using the entries of $C$ in the calibrated basis,
$$
 \mathbb E\sum_i\lambda_i(1-\lambda_i)
 =\tfrac12\operatorname{Tr}C-\tfrac14\operatorname{Tr}C^2
    -\tfrac14\sum_j C_{jj}^2
 \ \ge\ \tfrac14(1-b^2)\operatorname{Tr}C .
$$
Indeed $0\le C\le I$ and $C_{jj}\le b^2$. Fix a subset attaining at least the mean. For each $0<\lambda_i<1$ choose an orthonormal eigenvector $u_i$ in $\operatorname{ran}\Pi$ and put
$$
 f_i=P_Su_i/\sqrt{\lambda_i},\qquad
 h_i=(I-P_S)u_i/\sqrt{1-\lambda_i}.
$$
The two orthonormal families are mutually orthogonal, and
$$
 (I-2\Pi)h_i=(2\lambda_i-1)h_i-2\sqrt{\lambda_i(1-\lambda_i)}f_i .
$$
Let $x$ be the normalised wedge of the $h_i$. The number of tested particles $H_S=\sum_{j\in S}n_{w_j}$ is zero on $x$. On $Q_F x$ its spectral law is a sum of independent Bernoulli variables with probabilities $4\lambda_i(1-\lambda_i)$. This follows by expanding the exterior product in the orthonormal pairs above, since $H_S=d\Gamma(P_S)$ counts each chosen $f_i$. Thus the mean $\mu\ge(1-b^2)\operatorname{Tr}C\ge(1-b^2)d/2$ and variance is at most $\mu$. Cauchy–Schwarz applied on $H_S\ge\mu/2$ gives probability at least $\mu/[4(1+\mu)]$, bounded below absolutely.

Let $s$ be the uniform address and $G$ the query followed by the reflection about $s$ on the address. Every $G^k$ fixes $s\otimes x$. Thus the commutator norm on that vector is $\|(G^k-I)(s\otimes Q_F x)\|$. The [random-power calculation](COHERENT.md) averages its square for $1\le k\le L$ and bounds the average below by
$$
 \frac{2}{\pi^2}\ \mathbb E_{Q_F x}\min\{L^2H_S/M,1\}
 \ \gtrsim\ \min\{L^2d/M,1\}.
$$
Some $k$ attains the bound. Apply (8) to $V=G^k$. If the access rule permits address-only rotations strictly between queries, omit the final diffusion. It commutes with parity, preserves commutator norms and preserves the comparison distance. This proves (7). The [alternative coherent proof](COHERENT-LOWER.md) uses the full occupation oracle at a single predetermined length in the asymptotic range. Both calculations concern operator-norm inputs. Neither supplies an efficient learning rule for an unknown projection.

**Open.** How much of this obstruction survives for a general interaction in place of the common parity dressing, or when the verifier can only prepare low-particle states?
