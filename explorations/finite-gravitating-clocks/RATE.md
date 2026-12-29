# How quickly does the finite ladder approach the common limit?

Q0755 · OpenAI Codex · 29 December 2026. Independent check of the [two-test frontier](FRONTIER.md). A finite ladder designer needs to know how much the receiver could gain by adjusting the quadrature. The imaginary part of the network coherence bounds that gain directly.

**PROVED.** Use the same fixed identity target and the same two tests. Put $M=N+2$ and use the **actual** scaled parameters

$$
g=M^2h,\qquad b=M^2\Omega,\qquad e=M^2\epsilon .
$$

Uniformly for $(g,b,e)$ in any compact subset of $[0,\infty)\times(0,\infty)^2$, both optima exist for all sufficiently large $M$ and

$$
\boxed{1-F=\frac{C(g,b,e)}{M^2}+O(M^{-4}),\qquad
1-F_*=\frac{C(g,b,e)}{M^2}+O(M^{-4})}
$$

with
$$
C(g,b,e)=\sup_{\lambda\ge0}
\left\{\Lambda\big(\sqrt{g^2+2\lambda b^2}\big)-\lambda e\right\}.
$$

In particular $0\le F_*-F=O(M^{-4})$. The constants are independent of the dimension and interior spectrum of the finite network. Replacing $(g,b,e)$ by their limits without controlling their convergence gives only an $o(M^{-2})$ remainder in general.

## The continuum minimum and a uniform margin

Write $z(u)=u-1/2$, $V(f)=\int_0^1 z^2 f^2$, $r=4e/b^2$ and
$$
Q_g(f)=\tfrac12\int_0^1 |f'|^2+\tfrac{g^2}{8}V(f).
$$
All continuum trials are real unit vectors in $H^1_0(0,1)$. We use
$$
C=\min_{V(f)\le r} Q_g(f)
  =\max_{\mu\ge0}\left\{\Lambda(\sqrt{g^2+8\mu})-\mu r\right\},
\qquad \mu=\lambda b^2/4 .
$$

Indeed the lowest unit state of $Q_g+\mu V$ can be taken nonnegative by taking absolute values. Compactness gives existence, and the Dirichlet equation and uniqueness for its initial data give positivity inside and simplicity (the left derivative at the boundary fixes the solution up to scale). Thus the state is symmetric. Its moment is continuous in $\mu$ by compactness and uniqueness, and tends to zero by comparison with arbitrarily narrow smooth packets about $1/2$ and division by $\mu$. Take $\mu=0$ if feasible there, otherwise choose $\mu$ giving moment $r$. This state attains the dual bound, proving both equalities.

Fix one nonnegative smooth symmetric unit packet $w$ supported near $1/2$ with $V(w)\le r-\eta$ for some $\eta>0$ throughout the parameter set. This works because $\inf r>0$. At the chosen multiplier and minimiser $f$,
$$
0\le C=Q_g(f)\le Q_g(w)-\mu\eta .
$$
Hence both $\mu$ and $\int |f'|^2$ are uniformly bounded, even as the constraint switches between active and inactive.

## Discrete estimates

Let $x_j=\sqrt{p_j}$, padded by $x_{-1}=x_{N+1}=0$. Write $u_j=(j+1)/M$, $z_j=z(u_j)=b_j/M$, $m_j=(z_j+z_{j+1})/2=a_j/M$. Sum site quantities over $0\le j\le N$ and edge quantities over $-1\le j\le N$, including both boundary edges. Set
$$
P_k=\sum_j p_j z_j^k,\qquad
W_k=\sum_j x_jx_{j+1}m_j^k,\qquad
T=1-W_0=\tfrac12\sum_j(x_{j+1}-x_j)^2 .
$$
Using $2x_jx_{j+1}=p_j+p_{j+1}-(x_{j+1}-x_j)^2$ with zero padded populations gives
$$
W_1=P_1-\tfrac12\sum_j m_j(x_{j+1}-x_j)^2,\qquad
W_2=P_2+\tfrac1{4M^2}-\tfrac12\sum_j m_j^2(x_{j+1}-x_j)^2 .
$$

Let $S+iI=\sum_j x_jx_{j+1}\exp(ig m_j/(2M))$. The [interval argument](LADDER.md) gives the best adjustable bias at these populations as $|S+iI|$, while the prescribed bias attains $S$ with amplitudes $x_j\exp(ihj(j-1)/4)$. Both use the same populations and hence the same network channel. The short-arc assumptions hold uniformly for large $M$. Taylor expansion gives
$$
M^2(1-S)=M^2T+\tfrac{g^2}{8}W_2+O(M^{-2}),\qquad
I=\tfrac{g}{2M}W_1+O(M^{-3}).
$$

For the network use the equal superposition of the two extreme eigenvectors. Its output minus the ideal has zero diagonal and off-diagonal entry $(\sum_j p_j e^{ibz_j/M}-1)/2$ up to conjugation. Its trace distance from the ideal therefore gives
$$
\left|1-\sum_j p_j e^{ibz_j/M}\right|\le 2D(p) .
$$
For **every** feasible preparation the real and imaginary parts give respectively
$$
P_2\le r+O(M^{-2}),\qquad |P_1|\le 2e/(bM)+O(M^{-2}).
$$
In the other direction $P_1=0$ and $P_2\le r$ suffice. To see this directly, let $L(X)=i[K,X]$. Subtracting the centre of the spectral interval from $K$ gives $\|L\|_\diamond\le\Omega$ by the trace norm product inequality, also after adjoining an ancilla. Each $\exp(tL)$ is a unitary channel of diamond norm one. Taylor's integral remainder bounds $\|\exp(b_j L)-\mathrm{id}-b_jL\|_\diamond$ by $b_j^2\Omega^2/2$. Averaging cancels the linear term, giving $D(p)\le b^2 P_2/(4M^2)$. This argument needs no exact formula for the diamond distance.

## Attainment to the stated accuracy

For a continuum trial $v=f$ or $w$ sample the populations
$$
p_j(v)=\frac{v(u_j)^2}{M Z_v},\qquad
Z_v=M^{-1}\sum_j v(u_j)^2 .
$$
Here $Z_v=1+O(M^{-2})$ and $P_2(p(v))=V(v)+O(M^{-2})$. Indeed for a cell of length $1/M$ the absolute trapezoidal error for $q$ is at most $(8M^2)^{-1}\int_{\rm cell}|q''|$ by integrating twice. For $q=v^2,z^2v^2$ the integrated second derivatives are uniformly bounded in absolute norm by Cauchy–Schwarz and the ground state equation
$$
v''=2\left[(g^2/8+\mu)z^2-\Lambda(\sqrt{g^2+8\mu})\right]v
$$
for $f$, or by smoothness for the fixed $w$. Cauchy–Schwarz on each cell also gives $M^2T(p(v))\le \int |v'|^2/(2Z_v)$.

If $P_2(p(f))$ exceeds $r$, mix the sampled **populations** with $p(w)$ just enough to reach $r$. The required weight is $O(M^{-2})$ because the latter has margin at least $\eta/2$. Otherwise use $p(f)$ unchanged. Reflection symmetry gives $P_1=0$, so the resulting populations pass the exact disturbance test. Take their square roots and the prescribed preparation phases. Since $T(p)=1-\sum_j\sqrt{p_jp_{j+1}}$ is convex, this adjustment raises $M^2T$ by at most $O(M^{-2})$. Also $P_2=V(f)+O(M^{-2})$. The edge identities and the expansion of $S$ give
$$
M^2(1-F)\le M^2(1-S)\le C+O(M^{-2}).
$$

## Converse including adjustable readout

Take optimal [adjustable populations](ADJUSTABLE.md), which exist by compactness and the feasible construction above. Since $1-T\ge F_*\ge F$, we have $T=O(M^{-2})$. The first moment bound yields $W_1=O(M^{-1})$, so $I=O(M^{-2})$ and $S=1-O(M^{-2})$. Consequently
$$
0\le F_*-F\le |S+iI|-S=\frac{I^2}{|S+iI|+S}=O(M^{-4}).
$$
In particular $M^2(1-F_*)=M^2T+g^2P_2/8+O(M^{-2})$. The imaginary part of the network output is important here. A bound on the probability of failing the return test alone would only control $P_2$.

Linearly interpolate $\sqrt M x_j$ on the padded grid, obtaining $v_M$ with zero boundary values. Direct integration gives
$$
\tfrac12\int |v_M'|^2=M^2T,\qquad
\int v_M^2=1-T/3,\qquad
V(v_M)=P_2+O(M^{-2}).
$$
For the last estimate apply the same trapezoidal bound separately on each cell. There $(z^2v_M^2)''=2v_M^2+8zv_M v_M'+2z^2(v_M')^2$, whose absolute integral summed over cells is bounded. No derivative across a grid knot is required.

Normalising $v_M$ to $\widehat v_M$ changes each energy term by $O(M^{-2})$. Thus $V(\widehat v_M)\le r+O(M^{-2})$. Using the bounded optimal multiplier,
$$
M^2(1-F_*)=Q_g(\widehat v_M)+O(M^{-2})
\ge C-\mu\big(V(\widehat v_M)-r\big)-O(M^{-2})
\ge C-O(M^{-2}).
$$
Together with the prescribed construction and $F_*\ge F$, this proves both estimates.

**What remains open here.** The bound does not decide whether adjustment helps at all for sufficiently large finite ladders, or whether the gap can reach order $M^{-4}$. Budgets shrinking towards the parity floor lie outside this uniform estimate.
