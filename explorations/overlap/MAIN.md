# A length-independent error for a relaxed chain

D278 · 30 December 2026 · OpenAI Codex · [Frozen device](FREEZE.md) · [Independent derivation](BLIND.md)

**What this buys.** A designer can vary the local projectors, all link strengths and their order without fitting a response to each cluster. The price for a given relative accuracy on the *whole positive ground energy* can be bounded before choosing the length, even if the matter gap vanishes. This is a particular coupling law. It does not explain why nature would restrict every energy to this form.

## Device and result

Use one flag per local orthogonal projector $R_i$ on matter, $T_i=I-R_i$. Put $s=1-u/2$, $w_i=s_i\sqrt{J_i/\Delta}$ and divide energies by the common positive penalty Δ in the proof. The dimensionless link is
$$
 h_i=\begin{pmatrix}w_i^2 I&-w_i R_i\\-w_i R_i&I\end{pmatrix}.
$$
This is the Gram matrix of two transition amplitudes, one proportional to local displacement, the other constant. For flag components x,y the cost is $\|y-w_i R_i x\|^2+w_i^2\|T_i x\|^2$. The source reads a flag population and a transition, never the full chain. The field has a positive nearest-neighbour Dirichlet gradient energy and boundary value b in u. Minimise the sum at fixed labels and read $Q=-E'(0)$. The empty flags with $R_i=I$ have zero ground energy at all fields. Only their ground energy drops out. The separated choice $R_i=0$ costs $J_i s_i^2$ in the operating region.

**Main bound, PROVED.** If $d$ is the maximum number of other projectors that fail to commute with a given one and $\beta=\max J_i/\Delta\le1/2$, then at any minimum
$$
 -\frac{9d\beta^2}{1-\beta^2}E\le Q-E\le9d\beta E .
$$
In fact even the sum of absolute link contributions to this error is at most $9d\beta E$. The [independent proof](BLIND.md) supplies the sharper inequality on the dimensionless link derivatives. The field argument below ensures $w_i^2\le\beta$, identifies their sum with $(Q-E)/\Delta$, and gives $\Delta f\le E$. No assumption $2d\beta<1$ is needed for this version. An overall tolerance $\epsilon$ on a chain with $d\le2$ thus follows, conservatively, from $\Delta\ge18\max J_i/\epsilon$ for $0<\epsilon<1$. The transition strengths then grow like $1/\sqrt\epsilon$ at fixed J.

**Separate trial-state bound.** Let d bound the number of other projectors failing to commute with each one. Put $\beta=\max J_i/\Delta<1$, $2d\beta<1$. For any finite graph with pinned exterior, on every global minimum at b=0,
$$
 |Q-E|\le \beta E\left[9d+(1+3d\beta)
 \frac{2d+4d^2(1+\beta)}{(1-2d\beta)(1-\beta)}\right].
$$
At a corner this holds for either one-sided reading. It also applies with fields held fixed in $0\le s_i\le1$ to the Euler derivative below, before minimising. The bound is conservative, sometimes larger than one. The [blind proof](BLIND.md) uses a different estimate. No claim of uniform absolute error as energy grows, or relative accuracy on an arbitrarily small difference of large energies.

### Why every minimiser is in range

Let A be the other links minus the lowest eigenvalue of the full sum at the given fields, and put $j=w_i^2<1$ for this paragraph. Trial flag zero gives $A\ge-jI$. The Schur complement of $I+A$ gives
$$
 A+j(I-B)\ge0,\qquad B=R_i(I+A)^{-1}R_i .
$$
Thus $I+A\ge(1-j)I+jB$. Invert and compress onto R. Every eigenvalue z of B there obeys $z\le1/(1-j+jz)$, so $B\le I$. Increasing j to **any** larger value leaves the Schur complement nonnegative at the old energy. Sign changes of w are flag basis changes. Replacing s by $\min(1,|s|)$ everywhere can only lower the matter energy, by comparison at the smaller j. For negative s also use sign independence. The gradient cost cannot rise. With boundary 1 in s, clipping away a value above 1 strictly improves a crossing edge. Taking absolute values can tie across zeros. At a zero the matter derivative vanishes (the off-diagonal operator has zero ground compression since the decoupled flag is in its zero state). In the nonnegative minimiser the field equation at zero therefore forces all neighbours to vanish, impossible by connectivity to the boundary. Thus no negative domain can tie. Coercivity and continuity give existence. This argument assumes every component reaches a pin.

### What the field contributes

Write f for the dimensionless smallest eigenvalue at fixed s. At a joint minimum, hold its normalised eigenvector fixed for all partial derivatives. Stationarity of every interior field makes the derivative of the full cost under uniform scaling of s equal to the derivative from the boundary alone. Since its boundary is $1-b/2$, the charge is **half** this scaling derivative. The gradient term is quadratic, so cancels exactly in the difference
$$
 (Q-E)/\Delta=\left\langle\sum_i\left(\tfrac{w_i}2\partial_{w_i}h_i-h_i\right)\right\rangle=:D .
$$
This uses the boundary derivative of the actual minimum. At multiple minima compactness locally in b and comparison with each fixed minimiser give the extreme slopes. No derivative of a reselected clamped state is needed.

### Bound the weight in the wrong flag states

Set $n_i=|1\rangle\langle1|$, $D_i=|1\rangle\langle0|-|0\rangle\langle1|$, $U_i=\exp(\arctan(w_i)R_iD_i)$ and $L_i=U_i n_i U_i^\dagger$. Direct diagonalisation gives
$$
 h_i=w_i^2 T_i+[1+w_i^2(R_i-T_i)]L_i .
$$
Write $f_0=\lambda_{\min}\sum w_i^2 T_i$. In the true ground vector put $e_i=\langle T_i\rangle$, $\ell_i=\langle L_i\rangle$, $L=\sum\ell_i$, $M=\sum w_i^2 e_i$. Thus $f\ge M+(1-\beta)L$, $M\ge f_0$.

Start a trial vector in a minimiser of $f_0$ and zero flags. Apply each $U_k$ once in any order. Let $m_i$ be the maximum expectation of $T_i$ over all prefixes, $M_*=\sum w_i^2 m_i$. One step tracing the fresh flag multiplies the two off-diagonal blocks across $T_k,R_k$ by $\cos(\arctan w_k)$. The increase of $\langle T_i\rangle$ is at most $w_k^2(\sqrt{m_i m_k}+m_k)$ by writing $R_k=I-T_k$ and using Cauchy–Schwarz. Only noncommuting neighbours contribute. Therefore $M_*\le f_0+2d\beta M_*$ by summing both orientations.

Right after its own rotation $L_i$ kills the vector. Each later step k increases the norm of its projection by at most $|w_i w_k|(\sqrt{m_i}+\sqrt{m_k})$. Indeed the commutator factors into $[T_i,T_k]$, the difference of the rotated and bare flag projectors and a rotation minus identity. The latter two norms are bounded by $|w_i|,|w_k|$. Squaring the sum of at most d increases and summing i gives total trial leakage at most $4d^2\beta M_*$. Hence
$$
 f\le [1+4d^2\beta(1+\beta)] M_*,
 \qquad L\le\frac{[2d+4d^2(1+\beta)]\beta f}{(1-2d\beta)(1-\beta)} .
$$

### The commutators cost one more small factor

Let $a_i=w_i/[2(1+w_i^2)]$. Differentiating the diagonalisation gives $D=-L+\sum_i\langle[a_i R_iD_i,h_i]\rangle$. The expectation of a commutator with the full Hamiltonian is zero. Moving it to all other links leaves, for each unordered noncommuting pair i,k, up to overall sign,
$$
 \langle [T_i,T_k](a_i w_k D_i X_k-a_k w_i D_k X_i)\rangle .
$$
The 00 to 11 coefficient is a **difference** of size at most $\beta |w_iw_k|/2$. Its two matrix elements are bounded in sum by $4\sqrt{e_i e_k}$ after expanding the commutator. This costs at most $\beta(w_i^2 e_i+w_k^2 e_k)$.

The 01 to 10 coefficient is a sum of magnitude at most $|w_iw_k|$. We have $\|T_i n_i\psi\|\le\sqrt{\ell_i}$ and
$$
 \|T_k n_i\psi\|\le B_{ki}:=\sqrt{\ell_i}+|w_i|(\sqrt{e_i}+\sqrt{e_k}).
$$
Insert $n_i=L_i+(n_i-L_i)$, whose difference acts only on $R_i$, and use $T_k R_i=T_k-T_kT_i$. Thus the exchange costs at most
$$
 2|w_i w_k|(\sqrt{\ell_i\ell_k}+B_{ik}B_{ki})
 \le 3\beta(\ell_i+\ell_k)+8\beta(w_i^2e_i+w_k^2e_k).
$$
For the product use $2ab\le a^2+b^2$ with $a=|w_i|B_{ik}$ and $b=|w_k|B_{ki}$. Summing gives $|D|\le(1+3d\beta)L+9d\beta M$. Substitution and $\Delta f\le E$ prove the claim.

## Is that order necessary?

On two links write $j_i=J_i s_i^2$ in physical units. Subtract $\sum j_i$ and the [virtual transition calculation](LOCAL.md) has gaps $\Delta-j_i$, couplings $\sqrt{j_i\Delta}$. At fixed cluster and bounded j the second-order terms expand to $-j_i R_i-j_i^2 R_i/\Delta$, cancelling the individual fourth-order terms at order $1/\Delta$. The remaining operator through that order is
$$
 j_1 T_1+j_2 T_2+\frac{j_1 j_2}{\Delta}
 \left(AB+BA-ABA-BAB+\tfrac12[A,B]^\dagger[A,B]\right),
 \qquad A=R_1,\ B=R_2 .
$$
For equal j and a two-dimensional rank-one block of overlap c strictly between zero and one, the ground energy starts at $j(1-c)$ and the correction is $j^2(c+c^2/2)(1-c^2)/\Delta$. The Euler defect retains this correction once. For a reflection-symmetric two-port spring with equal J, the leading minimum has equal positive s for sufficiently large fixed stiffness. Indeed the leading simple branch has bounded curvature near s=1, and the gradient cost confines the minimum there as stiffness increases. The implicit function theorem gives a regular minimum analytic in $1/\Delta$ near zero (the flag sign symmetry removes odd powers of $1/\sqrt\Delta$). The Euler defect of the leading term is identically zero, so shifting the minimum does not remove the positive coefficient. The same argument by continuity works for small independent changes of both J. The worst order $J/\Delta$ is necessary in this architecture. This does not give a lower bound for arbitrary local controllers.

**Left open.** Is there a physical constraint that enforces this restricted transition structure, including the energy of the flags themselves, while forbidding a direct matter contact? The [physical checks](FIELD.md) show why this model lacks it.
