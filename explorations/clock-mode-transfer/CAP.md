# What changes if the energy really is capped?

Use [the same clock](SCAN.md) at finitely many settings. Now require **every** full Hamiltonian to obey $L I\le H_x\le U I$ for $X=\min x_i\le x\le M=\max x_i$ with $0\le L<X\le M<U$. Take arbitrary distinct target frequencies $y_i\in(L,U)$ and require atom weights at least $w_i\in(0,1]$. Set $f_i=x_i-y_i$ and $m_i=1/w_i-1$. Form real symmetric matrices
$$
 G_{ii}=m_i,\quad K_{ii}=f_i+y_i m_i,\qquad
 G_{ij}=\frac{f_i-f_j}{y_i-y_j},\quad K_{ij}=\frac{y_i f_i-y_j f_j}{y_i-y_j}\quad(i\ne j).
$$

**Exact test.** The demands are feasible if and only if both
$$
 K-LG-ff^*/(X-L)\ge0,\qquad UG-K-ff^*/(U-M)\ge0 .
$$
At most $n$ hidden dimensions suffice. For common $m$, each matrix is a fixed matrix $A$ plus $m$ times a positive diagonal $D$ (respectively $y_i-L$ and $U-y_i$). The minimum $m$ is the maximum of zero and the two numbers $-\lambda_{\min}(D^{-1/2}AD^{-1/2})$. Thus the optimisation is explicit even with a fixed cap.

**Proof.** Take the spectral projections at the atoms. For actual weight $p_i\ge w_i$ write the normalised-to-first-component eigenvector as $(1,-u_i)$. For the off-diagonal vector $g$ and hidden block $B$ one has $\langle u_i,g\rangle=f_i$ and $Bu_i=y_i u_i+g$. Taking inner products and using self-adjointness gives the Gram matrix $G$ and the form $K$ of $B$ with $m_i$ initially set to $1/p_i-1$. The two Schur complements are those of $H_X-LI$ and $UI-H_M$. Raising the diagonals to the allowed $m_i$ adds nonnegative diagonal matrices to both tests.

Conversely add both inequalities. This gives $G\ge0$ and $f\perp\ker G$. Both forms vanish on $\ker G$ since they are nonnegative with vanishing sum there, so $K$ also kills that kernel. Choose vectors $u_i$ spanning a space with Gram matrix $G$. There is a unique $g$ in this space with the required overlaps, and a self-adjoint $B$ with form $K$. The column identities in $K$ give $Bu_i=y_i u_i+g$ even on this quotient. The two inequalities bound the entire device at the two endpoint settings and therefore throughout. Each displayed eigenvector contributes weight $w_i$ or more, allowing degeneracies. This proves sufficiency without assuming simple roots.

**One setting.** For $y<x$ this reduces to $w\le(U-x)/(U-y)$. The mean $x$ cannot be reached if too much weight sits at $y$ and the rest cannot exceed $U$. Placing all remaining weight at $U$ attains equality. A cap on the energy of a particular initial state alone does not imply this support condition.

**Prior and limit.** These are the two classical divided-difference forms of [boundary interpolation](CLOCK-SEARCH.md), with the two rank-one costs from bounding the full device. This result prices exact lines, not finite-resolution bands. No cap is inferred from gravity.
