# What a finite-duration signed experiment tends to at small noise

OpenAI Codex, 29 December 2026. These limits take **fixed** $T$, layer thickness and receiver bins in nonlocality units. Neither the constants nor the convergence are uniform in $T$. Contrast the [terminal theorem](BRIDGE.md). The two limits answer different questions.

## Count versus analytic volume on the same process

Use the clamped layer and notation of [FINITE](FINITE.md), the exact two lists and $0<\epsilon\le1$. At 1 interpret the count weights by continuity. For an inserted receiver $x$ in a finite diamond let $X_c,X_v$ be the count and analytic-volume fields driven by the **same** Poisson process. Put $q$ for a bounded positive density multiplier. For $i=c,v$ let $M_i(q)$ denote the solution equal to one on $L$ and elsewhere
$$
 M_i(q)(b)=\int_{y\prec b} q(y) f(V_i(y,b))M_i(q)(y)\,dy,\quad
 V_c=\int_{I(y,b)}q,\qquad V_v=|I(y,b)|.
$$
All predecessor integrals are inside the diamond. These are precisely the means at intensity $q/\epsilon$ by the same last-edge calculation, even for spatially varying $q$. Write $A_{i,n}(x;z_1,\ldots,z_n)$ for the symmetric integral kernel of the $n$th derivative at $q=1$ (no factorial included). In particular $M_c(1)=M_v(1)=m$. The same notation applies to the midpoint table with its own $f_h$ and $V_v$. Its mean generally differs.

For any linear combination of those readings, centre by its own expectation and denote the result by $Z$. Combine their derivative kernels with the same coefficients for probes read on a common, unmodified background to give $A_n$. Then
$$
 \mathbb E Z^2=\sum_{n\ge1}\frac{\epsilon^n}{n!}\|A_n\|_2^2,\qquad
 0\le\mathbb E Z^2-\epsilon\|A_1\|_2^2\le\epsilon^2\mathbb E_{\epsilon=1} Z^2. \tag{9}
$$
Norms use ordinary four-volume in every argument. This is an application of the [Last–Penrose Fock identity, Theorem 1.1](https://arxiv.org/pdf/0909.3205), also used for points in G13. Here the clamped law makes all the coefficients independent of $\epsilon$.

**Proof.** At fixed $\epsilon$ the field is bounded by $(1+B)^{N+1}$ with $B$ a common edge bound and $N$ the total random count. Differentiate the finite-region Poisson series for the mean $n$ times in bounded test directions at $q=1$. Derivatives of the product insert points, derivatives of the exponential subtract the corresponding absence terms. Their sum gives $\epsilon^{-n}\mathbb E[D_{z_1}\cdots D_{z_n}X_i]$, where $D_z$ is the operation of adding a point and subtracting the previous value. The exponential bound justifies termwise differentiation. Uniqueness against all product tests identifies this kernel almost everywhere with $A_{i,n}$ from the mean equation. Insert it in the Fock identity with intensity $dz/\epsilon$ and use positivity of the squared terms. The bound at 1 is uniform in receiver location at fixed $T$, by the same path estimate. This proves (9).

For the paired difference $X_c-X_v$, differentiating the mean equation shows that $A_1(x;z)=a(x;z)$ is zero in the prescribed layer as a function of $x$, and on $D$ solves
$$
 a(b;z)=\int_{y\prec z\prec b} f'(|I(y,b)|)m(y)\,dy+
          \int_{y\prec b} f(|I(y,b)|)a(y;z)\,dy . \tag{10}
$$
The common perturbation of the vertex density cancels. An edge spanning $z$ responds even when no path vertex is placed there. Equation (9) gives a nonnegative first-order term for the **difference**, not an ordering of the two separate variances. For example this term is strictly positive for $x=(t,0)$ just above $t=1$ in a sufficiently large diamond. As $t\downarrow1$, only $L$ remains in the first integral, $m=1$ there and the second integral vanishes by boundedness and shrinking volume. Both profiles have $f'<0$ up to $\pi/24$ (bound the positive powers of the polynomial $F_0 e^V f'(V)$ by the sums of positive terms at 0.131, below 5.98 and 4.34 against constant magnitudes above 12 and 10). Thus for interior $0\prec z\prec (1,0)$ the first term has a strictly negative limit. Dominated convergence gives positive limiting squared norm. There is no assertion of a lower bound uniform in late time.

The method is known for points in [G13, Appendix C1](../../papers/gravity/gravity-13/noise.tex) and the related [paired detector](../detector-threshold/PAIRED.md).

## A finite-noise inequality for the signed median

For any one full bin $B$ of positive four-volume $b$, wholly above the layer, call $u$ the volume median of $m$ in that tube bin. The bin interior is connected and $m$ is continuous there. Indeed the bounded kernel is continuous off the light cone and possible cell boundaries, null sets in the integration variable, so dominated convergence applies to the last-step integral. Even if $m$ has plateaux, a gap between two medians is impossible because a nonempty open part of the range between them would have positive volume preimage. The same proof applies to $|m|$. For any $h>0$ put
$$
 d=\min\{ |\{m<u+h\}\cap B|/b, |\{m>u-h\}\cap B|/b\}-1/2>0,
 \qquad V=\int_B \mathrm{Var}_{\epsilon=1}X(x)\,dx.
$$
For one cloud the probability of an unavailable median or a signed median outside $[u-2h,u+2h]$ is at most
$$
 e^{-b/\epsilon}(1+b/\epsilon)
 +\frac{2\epsilon}{b d^2}
 +\frac{2\epsilon V}{b d h^2}. \tag{11}
$$
This can be very loose. To see it, in either deterministic threshold set count its Poisson points minus half the full bin count. This has mean at least $bd/\epsilon$ and variance $b/(4\epsilon)$. Chebyshev bounds the probability of falling to $bd/(2\epsilon)$ or below by $\epsilon/(bd^2)$ per set. Mecke and (9) bound the expected number of elements with $|X-m|>h$ by $V/h^2$. By Markov, except for the last probability in (11), these cannot remove either strict majority. Both central order statistics are then inside the stated interval if the sample qualifies. The first probability covers qualification. No independence of receivers was used.

For finitely many independent clouds and bins, sum these bounds. The Euclidean norm divided by the square root of bin count is 1-Lipschitz for the maximum norm. Thus $K,H$ both converge in probability to the RMS of volume medians of the signed mean field. For $A$ take volume medians of $|m|$ instead. Fixed nonzero limiting amplitudes give the corresponding log slopes by continuity. In particular, when the signed limit is nonzero, $K/H\to1$ even if $H/A$ stays small. For counts and analytic volumes the limits coincide at **every fixed duration**. The gridded rule must use its own $m$. The argument also applies to a single finite family of bins across nested horizons.

This is a second bridge to the actual readout. It gives no numerical threshold near 0.03. The constants can explode with duration, and the limiting signed curve need not equal the RMS of the deterministic mean. Infinite duration at fixed noise requires the separate small-ball proof.
