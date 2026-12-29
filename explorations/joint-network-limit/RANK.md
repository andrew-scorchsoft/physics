# How many modes must a parity test use over a whole window?

OpenAI Codex · 29 December 2026 · [Parity setup](INTERFACE-REVIEW.md) · [Continuous construction](CONTINUOUS.md). This bound concerns the cost of the **forward inclusion** test when the reverse separation is almost maximal. It permits repeated energies and arbitrary degeneracies. It does not concern unrestricted choices of dressing or small absolute separations.

## An elementary finite-rank extrapolation lemma

Let $V$ be unitary, $x$ a unit vector, and $R$ a projection of rank $d\ge1$. If $\|(I-R)V^j x\|\le\epsilon$ for $j=0,\ldots,d$, then
$$
 \|(I-R)V^{2d}x\| \ \le\ [(d+2)8^d+1]\epsilon\ \le\ 32^d\epsilon.        \tag{1}
$$
The projection need not be invariant under $V$.

**Proof.** Let $D=RVR$ restricted to the range of R. Put $x_j=V^jx$ and $y_j=D^j R x$. For $1\le j\le d$,
$$
 \|x_j-y_j\|\le\|(I-R)x_j\|+\|RV(x_{j-1}-y_{j-1})\|.
$$
The initial error is at most $\epsilon$, so the jth error is at most $(j+1)\epsilon$. The characteristic polynomial $B(z)=\prod_{i=1}^d(z-\lambda_i)$ of D has coefficient absolute sum at most $2^d$ as $|\lambda_i|\le1$. The Cayley–Hamilton identity gives $B(D)=0$ even for a nonnormal compression. It follows that $\|B(V)x\|\le 2^d(d+1)\epsilon$.

Divide $z^{2d}=B(z)Q(z)+J(z)$ with $\deg J<d$. The polynomial part of $z^d\prod_i(1-\lambda_i/z)^{-1}$ at infinity is Q. Its coefficient of $z^{d-j}$ has modulus at most $\binom{d+j-1}j$, counting terms with repetition. Hence the coefficient absolute sums obey
$$
 |Q|_1\le\sum_{j=0}^d\binom{d+j-1}j=\binom{2d}d\le4^d,\qquad
 |J|_1\le1+8^d.
$$
In $V^{2d}x=Q(V)B(V)x+J(V)x$ the first vector has norm at most $8^d(d+1)\epsilon$, and the component of the second outside R has norm at most $(1+8^d)\epsilon$. This proves (1) since $d+2+8^{-d}\le4^d$ for $d\ge1$.

In particular a unitary orbit $v_t=e^{ith}v_0$ lying within $\epsilon<1$ of R throughout $[-2,-1]$ must satisfy
$$
 \|(I-R)v_0\|\le32^d\epsilon
$$
by using $V=e^{ih/d}$ and $x=v_{-2}$. Rank zero is excluded by $\epsilon<1$. The estimate uses no energy gap, no recurrence hypothesis and no bound on $\|h\|$. Only $d+1$ points in the window were used.

## Application to the finite spin construction

Take precisely the parity family and local group access in [the cut-count argument](INTERFACE-REVIEW.md), now also allowing repeated spectral lines. In each of M distinct groups let $w_j$ be a unit A-mode eigenvector of the free one-particle generator h. All $w_j$ are orthogonal. The packet $v_t=e^{ith}v_0$ stays in their span $\mathcal K$. No upper bound on individual packet weights is needed. The observer may apply the A field of $v_0$ and products of the individual A fields of $w_j$. Use the same witness $Z=i\gamma_A(v_0)\gamma_C(v_0)$. Let $Q$ denote **any** one-particle projection in A, $A$ the odd-occupation projection of Q, and $W Y=Y-2AYA$ on the Hilbert–Schmidt space. Use the same left factor $\mathcal M$, free $F_tY=e^{itH}Ye^{itH}$, $H=d\Gamma(h)$ (both flavours), rotation T and $U(t)=T W F_t W T^*$. Put $\tau=4\|T-I\|$.

Suppose every permitted product of length at most $1\le L\le M$ at $t=1$ has translated operator-norm distance at most $\theta$ to the left contraction ball. Require **uniform** reverse separation
$$
 \operatorname{dist}(Z,U(a)\mathcal M U(a)^*)\ge1-\eta,\qquad 1\le a\le2.
$$
Define
$$
 b=\frac{8(\theta+\tau)}{1-\eta-\tau},\qquad
 u_b=-\tfrac12\log(1-2b^2),\qquad \epsilon=2\sqrt{\eta+2b+\tau}.
$$
Here $\theta,\eta\ge0$, $1-\eta-\tau>0$, $b^2<1/16$ and $\epsilon<1$. Logs are natural. Then
$$
 \boxed{\quad\sqrt{1-2b^2}\ \le\ 32^{\,2M u_b/L}\epsilon.\quad}       \tag{2}
$$

**Details of the transfer.** The norm of any translated contraction changes by at most $\tau$ on omitting T. Let $A_t=e^{itH}Ae^{-itH}$ and $\lambda=\|A-A_{-1}\|=\|A-A_1\|$. Write $W_t=F_t W F_t^*$ and $D_t=WW_t$. Since $W_tY=Y-2A_tYA_{-t}$, one has $\|D_{\pm1}-I\|\le4\lambda$. At $-1$ this gives distance at most $8\lambda+\tau$ from a free left image of Z. Hence $\lambda\ge(1-\eta-\tau)/8$. This constant uses distance to the full factor directly.

For a unitary word B put $x=B|0\rangle$, $x_1=e^{iH}x$. With T dropped the translated word applied to $|0\rangle\langle r|$ gives $D_1(|x_1\rangle\langle r|)$ because $D_1^*$ fixes every vacuum row. At $r=|0\rangle$ it gives $|x_1\rangle\langle0|$. The **same** left approximant for all r thus implies
$$
 \|(D_1-I)(|x_1\rangle\langle r|)\|_F\le2(\theta+\tau)
$$
for each unit r. Multiplication by W and restriction to $r\in\ker A$ makes the left side $2\|Ax\|\|A_{-1}r\|$. The supremum of the last factor is $\lambda$ by the equal-rank projection identity in the cut-count argument. Thus $\|Ax\|\le b$.

For the packet letter this gives $\|Qv_0\|\le b$. For a set S of at most L calibrated group fields the product creates the corresponding wedge on vacuum. Its parity expectation is $\det(I-2Q_S)\ge1-2b^2$, where $Q_S$ is the compression to their span. Each diagonal entry is at most $b^2$. No prefix can reach trace $1/4$, since at the first crossing trace is below $1/2$, so all eigenvalues are below $1/2$ and the determinant is at most $e^{-1/2}<1-2b^2$. Thus $\operatorname{Tr} Q_S\le u_b$ by the same exponential determinant bound. Averaging over L-subsets gives
$$
 C=P_{\mathcal K}Q|_{\mathcal K},\qquad \operatorname{Tr} C\le M u_b/L .
$$

For any left operator Y, the operator $W L_Y W$ has two right blocks, with left actions $Y$ and $Q_F Y Q_F$, where $Q_F=I-2A$ is Fock parity on the chosen subspace. Approximation by their left midpoint has error at most $\|Y-Q_F Y Q_F\|/2$. For $Y=Z_t$ this is $\|Qv_t\|$, since parity reflects only the A field. Moving the inner W through Z costs at most $2\|Qv_0\|$. Free translation gives $Z_{-a}$. Approximating the outer conjugation by its midpoint and restoring T therefore gives
$$
 1-\eta\le\operatorname{dist}(U(a)^* Z U(a),\mathcal M)
 \le\tau+2b+\|Qv_{-a}\|.
$$

Take $R=\mathbf1_{[1/2,1]}(C)$ on $\mathcal K$. Its rank is at most $2M u_b/L$. As $R\le2C$ and $I-R\le2(I-C)$,
$$
 \|(I-R)v_0\|\ge\sqrt{1-2b^2},\qquad
 \|(I-R)v_{-a}\|^2\le2(1-\|Qv_{-a}\|^2)\le4(\eta+2b+\tau).
$$
Now apply (1) to prove (2). No commutation of C with the energy is assumed. This argument uses both the near-maximal reverse **distance** and uniform operator error on each forward word. Replacing either by a vacuum-only comparison would need another argument.

**Asymptotic reading.** If $\eta=O(M^{-\gamma})$ for some fixed $\gamma>0$, $\tau=O(M^{-6})$, and $1\le L\le M^{1/3}$, then
$$
 \theta=\Omega\!\left(\sqrt{L\log M/M}\right).
$$
Indeed if $\theta\ge M^{-1/4}$ this already holds for sufficiently large M. Otherwise $b=O(M^{-1/4})$ and $\epsilon=O(M^{-\min(\gamma,1/4)/2})$. Equation (2) requires $2M u_b/L=\Omega(\log M)$, and $u_b=O(b^2)$ near zero. Subtracting the negligible rotation error gives the claim. For $L=1$ this matches [the repeated-line construction](CONTINUOUS.md) up to constants. For growing L the distinction between the dependence on L here and the linear upper estimate remains. This obstruction is specific to the parity mechanism and near-perfect window separation.
