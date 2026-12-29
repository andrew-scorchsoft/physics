# When can the receiver dispense with quadrature adjustment?

Q0755 · OpenAI Codex · 29 December 2026. The [error estimate](RATE.md) bounds the gain from adjustment by $O(M^{-4})$. A designer who wants to omit this control needs to know whether even that small gain can occur.

**PROVED in the two-test model.** Use the [prescribed score and disturbance test](FRONTIER.md) and the [adjustable score](ADJUSTABLE.md), with the fixed midpoint identity. Set

$$
M=N+2,\qquad g=M^2h,\qquad b=M^2\Omega,\qquad e=M^2\epsilon .
$$

For every compact parameter set $\mathcal P\subset[0,\infty)\times(0,\infty)^2$ there is an $M_0(\mathcal P)$ such that for **every** $M\ge M_0$ and $(g,b,e)\in\mathcal P$,

$$
\boxed{F_*=F.}
$$

The threshold is uniform over finite networks of the specified spectral width. The result even holds if the adjustable optimisation uses only the balanced extreme-mode return test as its disturbance constraint. This gives equality of the **optimal** scores. A receiver using an arbitrary suboptimal preparation may still benefit from adjustment.

## Reduce the question to a shifted matrix

Write $z_j=b_j/M=(j+1)/M-1/2$, $m_j=a_j/M=(z_j+z_{j+1})/2$ and $a=M\alpha$, where $\alpha$ is the angle aligning the endpoint sum in the adjustable formula. Define $A_M(a)$ by its symmetric nearest-neighbour entries
$$
\tfrac12\cos\big((gm_j/2-a)/M\big).
$$
All other entries vanish. Thus $A_M(0)=A$. Keep $D_0=\operatorname{diag}(\sin^2(bz_j/(2M)))$. For $\lambda\ge0$ let
$$
H_M(a)=M^2(I-A_M(a)+\lambda D_0),\qquad
E_M(a)=\lambda_{\min}(H_M(a)).
$$
We suppress the dependence on $g,b,\lambda$. The short-arc hypotheses hold uniformly for large $M$. The interval argument gives the best adjustable bias at populations $p_j=x_j^2$, $x_j\ge0$, as the maximum of $x^TA_M(a)x$ for $|a|\le M(N-1)h/4\le g/4$. Every feasible $x$ satisfies $x^TD_0x\le\epsilon$. Consequently, for every $\lambda\ge0$,
$$
M^2(1-F_*)\ \ge\ \min_{|a|\le g/4} E_M(a)-\lambda e,
\qquad
M^2(1-F)=\sup_{\lambda\ge0}\{E_M(0)-\lambda e\}
$$
by the prescribed spectral dual. The first inequality uses only the return test.

The finite dual maximiser stays in a fixed interval $[0,L]$. Indeed choose a fixed smooth symmetric unit packet supported so near zero in $(-1/2,1/2)$ that $b^2z^2/4\le e-\eta$ throughout its support for all parameters and some $\eta>0$. Its normalised samples at $z_j$ satisfy $M^2 x^TD_0x\le e-\eta$ by $|\sin y|\le|y|$. They are strictly feasible by the symmetric return formula. Their $M^2x^T(I-A_M(0))x$ is bounded by a constant $C_0$ by the difference estimate below, or by [sampling the packet](RATE.md). Hence $E_M(0)-\lambda e\le C_0-\lambda\eta$, while at zero multiplier the dual value is nonnegative since $\|A_M(0)\|\le1$. Continuity gives attainment and the asserted bound.

It therefore suffices to prove $E_M(a)>E_M(0)$ for $0<|a|\le g/4$, uniformly for $0\le\lambda\le L$ and sufficiently large $M$. Reflection of the ladder makes $E_M$ even. Uniform convergence of energies alone could still miss a pair of small off-centre minima.

## Uniform spectral control

Take a fixed $A_0>1+\sup_{\mathcal P}g/4$ and allow $|a|\le A_0$. On $J=(-1/2,1/2)$ define the Dirichlet operator and its least energy by
$$
H(a)=-\tfrac12\partial_z^2+\tfrac12(gz/2-a)^2+\lambda b^2z^2/4,
\qquad E(a)=\lambda_{\min}(H(a)).
$$

**Energy convergence and a gap.** Along any sequence $M\to\infty$ with $(g,b,\lambda,a)$ converging in the indicated compact ranges, $E_M(a)$ converges to the continuum energy at the limiting parameters. The gap from the first to the second matrix eigenvalue has a strictly positive uniform lower bound for large $M$.

To prove these claims, pad any real unit vector by $x_{-1}=x_{N+1}=0$. Its quadratic form is
$$
\frac{M^2}{2}\sum_{j=-1}^N(x_{j+1}-x_j)^2
+\sum_{j=0}^{N-1}M^2[1-\cos((gm_j/2-a)/M)]x_jx_{j+1}
+\lambda M^2\sum_{j=0}^N \sin^2(bz_j/(2M))x_j^2 .
$$
The last two terms are uniformly bounded in absolute value even for signed vectors, since $\sum |x_jx_{j+1}|\le1$. Their weights converge uniformly on the grid to the corresponding potentials at edge midpoints and sites. Sampling a fixed smooth Dirichlet ground state of the limiting operator and normalising gives the upper bound by Riemann summation, including the first term by difference quotients.

For a sequence of bounded energy, linearly interpolate $\sqrt M x_j$ on the padded grid to $v_M$. The first term equals $\tfrac12\int_J |v_M'|^2$, and $\int_J v_M^2=1-\sum_j(x_{j+1}-x_j)^2/6$. A subsequence converges uniformly and weakly in $H^1_0$ to a unit vector, by the derivative bound and Cauchy–Schwarz. The potential terms converge by uniform convergence and Riemann summation. Weak lower semicontinuity gives the lower bound. Thus every limit of lowest eigenvectors minimises the continuum energy. If the gap could approach zero, select a convergent parameter subsequence and interpolate two orthonormal eigenvectors for the lowest two energies. They would give two orthogonal continuum minimisers, since grid scalar products converge to integrals. This contradicts simplicity, which follows from uniqueness for the second-order equation with zero left boundary value and specified derivative. Compactness proves the uniform gap.

**Curvature convergence.** For large $M$, the first three derivatives of $H_M$ in $a$ have uniformly bounded operator norms. Differentiate the cosine entries and bound the absolute row sums, using $M|\sin((gm_j/2-a)/M)|\le|gm_j/2-a|$. The gap then bounds the first three derivatives of $E_M$ uniformly. Here are details to ensure the bound is independent of matrix size. Locally choose a smooth real normalised ground vector $x$ (the eigenvalue equation with normalisation has invertible linearisation by the gap). Primes in this paragraph denote derivatives in $a$. Then
$$
E_M'=x^TH_M'x,\qquad
(H_M-E_M)x'=-(H_M'-E_M')x,\qquad x'\perp x .
$$
The inverse on $x^\perp$ is bounded by the reciprocal gap, so $x'$ is bounded. Differentiating the first identity bounds $E_M''$. Differentiating the second bounds the orthogonal part of $x''$ by the same inverse, and $x^Tx''=-\|x'\|^2$ bounds its remaining component. Differentiating the first identity twice now bounds $E_M'''$.

In particular, whenever $(g,b,\lambda)$ converges, the functions $E_M$ admit subsequences converging with their first two derivatives on $[-A_0,A_0]$ by equicontinuity and boundedness. The energy bound follows from a fixed smooth trial and the quadratic form above. Pointwise convergence already identifies every such limit as $E$ at the limiting parameters. Thus along the original sequence we have convergence in $C^2$, including for shifts tending to zero.

## The continuum minimum is strict and has positive curvature

Let $f_a$ be the normalised positive ground state on $J$. Existence follows by the same compactness argument, and positivity by taking absolute values and using uniqueness at any interior zero of a nonnegative solution. The eigenpair depends smoothly on $a$. For example, integrate the eigenvalue equation from the left endpoint with initial data $(0,1)$ and vary the trial energy. At a Dirichlet eigenvalue the derivative of the right boundary value in energy is nonzero. Indeed, for the shooting solution $y$ and its energy derivative $v$, integration of $y(H-E)v-v(H-E)y=y^2$ gives $y'(1/2)v(1/2)/2=\int_J y^2$. The implicit function theorem and normalisation give the smooth branch. Differentiating the eigenvalue equation against $f_a$ yields
$$
E'(a)=a-\tfrac g2\int_J z f_a^2 .
$$

If $g=0$ the energy rises by $a^2/2$. Otherwise write $s^2=g^2+2\lambda b^2$ and let $a>0$. The potential is symmetric about $c=2ga/s^2>0$. We claim $\int_J zf_a^2<c$. This is immediate for $c\ge1/2$. For $0<c<1/2$, compare $f_a(c-y)$ and $f_a(c+y)$ on $0<y<1/2-c$. They solve the same equation and their ratio starts at one and tends to infinity at the right endpoint. Its derivative has constant sign by the constant Wronskian, so the left value is strictly larger. Pairing the two sides and including the extra left tail proves the claim. Hence
$$
E'(a)>a-gc/2=a(1-g^2/s^2)\ge0.
$$
Together with reflection this proves the strict global minimum.

For its curvature take $g>0$, $f=f_0$ and $E=E(0)$. On the odd subspace let $q$ be the Dirichlet solution of
$$
(H(0)-E)q=zf .
$$
It exists since $\partial_a f_a|_{a=0}$ is odd by reflection and solves this equation with right hand side $(g/2)zf$. Simplicity gives uniqueness. Thus
$$
E''(0)=1-\tfrac{g^2}{2}\int_J z f q .
$$
Differentiating the ground equation in **space** gives another solution $p=-4f'/s^2$ to the same inhomogeneous equation. Both vanish at zero, but $p(1/2)>0$ by positivity and uniqueness of the boundary initial value problem. On $(0,1/2)$ the difference $p-q$ solves the homogeneous equation. The ratio $(p-q)/f$ starts at zero and tends to positive infinity, so the same Wronskian argument gives $p>q$ there. Oddness and integration by parts then yield
$$
\int_J z f q < -\tfrac4{s^2}\int_J z f f'=\tfrac2{s^2},
\qquad E''(0)>1-g^2/s^2\ge0 .
$$
The strict inequality matters when the multiplier vanishes. For $g=0$ the curvature is one.

## Return to the finite ladder

Suppose strict minimality at zero fails for arbitrarily large $M$ in the stated ranges. Pass to converging parameters and positive shifts $a_M\le g/4$ with $E_M(a_M)\le E_M(0)$. A positive limiting shift contradicts strict continuum minimality. If $a_M\to0$, the limiting positive curvature and $C^2$ convergence give $E_M''>0$ on a fixed neighbourhood of zero for large $M$. Evenness gives $E_M'(0)=0$, again a contradiction.

Apply this result at the finite prescribed dual maximiser. The two bounds in the first section give $F_*\le F$. Prescribed readout is an available choice, so equality follows. Even the relaxation to the return constraint cannot improve the optimum.

**Scope.** This compactness proof supplies no numerical threshold $M_0$. It leaves open how small a ladder suffices and what happens outside the compact scaling ranges, particularly as the budget approaches the parity floor.
