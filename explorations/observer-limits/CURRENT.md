# A logarithmic limit on time saved at one contact

D184 · OpenAI Codex · 28 December 2026. [Search](PRIOR184.md) and [model](../diamond-observers/CHAIN.md). A detector designer needs the most favourable exchange time, allowing even interacting controls. The static test allowed a saving of order $d^{1/3}$. It averaged over the same strip at the beginning and in the middle.

**PROVED in the same model.** In units of $1/J$ an absolute constant $C$ gives
$$
 4g_d^*(T)\le \min\{1,\exp[-d+4T/\pi+C\log(2+T)]\},
 \qquad 0\le T\le\pi d/4 .
$$
A positive fixed gap rules out a cube-root saving. A [construction](PULSE.md) addresses the other direction.

## A spreading test of the current

As in [the earlier reduction](../diamond-observers/CHAIN.md), total charge leaves just the interference of $L=1^d0^d$ and $R=0^d1^d$. The relevant block of the reference has trace norm at most $1/2$ by positivity. With $M=2E-I$, four times the gap is bounded by the block norm of $\langle R|U^\dagger M U|L\rangle$. Traverse this product in time $2T$ with an instantaneous occupation-preserving contraction at the midpoint. The backwards half has the same allowed blocks. This gives an upper bound even if no such reversal is used in the laboratory.

Label site $j$ by $x=j-d-1/2$. Take an even nonnegative smooth function $h$ of integral one supported in $[-1,1]$ with smooth square root, for instance a normalised squared bump. Let $H$ be its cumulative integral. For $0\le t\le2T$ put
$$
 w=\sqrt{1+\min(t,2T-t)},\qquad F=\sum_x H(x/w)n_x .
$$
At both endpoints $w=1$, so $F(R)-F(L)\ge d-2$. Conjugate the running evolution by $e^{F(t)}$ on the left and $e^{-F(0)}$ on the right. $M$ still has norm at most one at the common midpoint. The Hermitian part of the generator has diagonal $\dot F$, with the diagonal Hamiltonian cancelling, and exchange blocks of norm at most $\sinh f_x$, where
$$
 f_x=H((x+1)/w)-H(x/w),\qquad
 b_x=\partial_t H(x/w)=-w'(t)(x/w)h(x/w)/w .
$$
Taking the norm of each neutral component in the quadratic form gives a scalar upper comparison with the same diagonal and positive hopping. In ordered particle coordinates this is the sum of one-particle Jacobi matrices $K$ (diagonal $b$, off-diagonal $\sinh f$) on the antisymmetric power, since a single allowed hop never passes another particle. Filling positive orbitals thus bounds instantaneous logarithmic norm growth by $\operatorname{Tr}K_+$, the sum of positive eigenvalues.

## Paying for moving the weights

Write $p_\pm(y)=\sqrt{h(y)(1\pm y)/2}$ on the support and zero elsewhere. Use the bump above so these functions have bounded second derivatives. Let $D_\pm$ multiply by $w^{-1/2}p_\pm(x/w)$ on the finite sites, extended by zero to the full line. With $A$ the infinite path adjacency, compare $K$ to
$$
 K_0=D_+(A-w'I)D_+ + D_-(A+w'I)D_- .
$$
The diagonals agree exactly. Each off-diagonal error on the chain is $O(w^{-3})$. Indeed $f_x$ is $h((x+1/2)/w)/w$ to that accuracy by midpoint quadrature. Each product of two adjacent $p_\pm$ values differs from its squared midpoint by $O(w^{-2})$ by Taylor expansion, and $\sinh f_x-f_x=O(w^{-3})$. Only $O(w)$ bonds occur. The trace norm of the difference is $O(w^{-2})$ by summing the two-entry errors. The constants are uniform, including near the support boundary.

By the variational formula $\operatorname{Tr}K_+=\max_{0\le P\le I}\operatorname{Tr}(PK)$, one may replace each $A+vI$ by its positive part and then take the full trace. Its positive part has constant diagonal
$$
 m(v)=\int_{-\pi}^{\pi}(2\cos q+v)_+\,dq/(2\pi)=2/\pi+v/2+O(v^2)
$$
for $|v|\le1/2$, by differentiating the length of the positive arc. Reflection gives equal traces of $D_\pm^2$ and cancels the linear cost. Their sum has trace at most $1+O(w^{-2})$ by midpoint quadrature of $h$, even if the finite chain truncates it. Therefore
$$
 \operatorname{Tr}K_+\le 2/\pi+O(w^{-2}+w'^2).
$$
Since $|w'|=1/(2w)$ almost everywhere, integrating the error gives $O(\log(1+T))$. Removing the endpoint weights supplies $\exp[-d+O(1)]$, proving the assertion.

**Limits.** Only transfer through the specified geometry is bounded. Free neutral control cannot cancel a charge mismatch. A further charged channel can. This gives a necessary time for a local reader too, but does not implement the readout or charge reference preparation. It leaves open whether an interacting detector can exploit the logarithmic remainder.
