# Independent check of D50

27 December 2026 · AI-assisted mathematical review of [PROOF.md](PROOF.md) and [FLAT.md](FLAT.md) as sent for review. No specialist review. I read the two arguments and rederived the estimates. This was a check of the mathematics, with no assessment of priority.

**Verdict.** I found no failure in (1)–(10) of the main proof or (1)–(2) of the flat proof. The linear entropy budget on even one side is ruled out in the stated finite, direct-measurement model. The qualifications about arbitrary input laws, complex POVMs and retaining every trial matter. The last question in the main proof appears to admit a further answer for bounded Schmidt rank, given separately below for a fresh check.

## Where the main proof could have failed

**Complex phases, duplicated outcomes and return steps.** Write $\pi(u)=\mu_X(x)r_x(a)$ and $\rho(v)=\mu_Y(y)r_y(b)$. The Bell trace identity with Bob's vectors conjugated gives the forward and reverse transition matrices $T,\widehat T$ satisfying
$$
 \pi(u)T_{uv}=\rho(v)\widehat T_{vu}=\mu(x,y)p_{xy}(a,b).
$$
With $a_0=2(t+1)$, put $z_{uv}=\langle f_u,f_v\rangle/s(u,v)$ on positive edges. Then $K_{uv}=T_{uv}z_{uv}F_{uv}^{1/a_0}$ and the weighted adjoint has entries $\widehat T_{vu}\overline{z_{uv}}F_{uv}^{1/a_0}$. Zero edges vanish. This calculation needs no symmetry of the setting law. Splitting a ray between several outcome labels preserves the weighted frame identity.

As a separate way to see (3), combine all $h_j/\sqrt d$ into one unit vector $H$ in a direct sum of $d$ copies of the Alice space. Form $G$ on Bob's side in the same way and let $K'$ be the direct sum of $d$ copies of $K$. Summing over coordinates gives the endpoint factor $\langle f_v,f_u\rangle$, so $\langle H,K'G\rangle=\mathbb E_{\mu p}sF^{1/a_0}$. Cauchy–Schwarz followed by the scalar power inequality on the spectral measure at $H$ gives
$$
 |\langle H,K'G\rangle|^t
 \le \langle H,(K'(K')^*)^{t/2}H\rangle\le L.
$$
The second comparison follows by first contracting the coordinates at the two ends of each path and then taking absolute values. This order retains exactly the endpoint modulus. Reversing either the path or the initial choice of party preserves the argument with the appropriate adjoint. No assumption on the mixing time or connectivity occurs.

**Score and locality.** The optimiser has positive mass at every answer carrying positive target mass on a supported setting pair. Differentiating along the segment to any local competitor gives the stated derivative, including the factor $1/\ln 2$. One may set the score to zero on all unused pairs. If $L>0$, the tilted law charges only paths with every score and the endpoint overlap positive. The agreement submeasure $S$ in §4 has positive mass on the support of the projected tilted law $P_i$. Jensen gives
$$
 \mathbb E_{P_i}\log(F_i S/P_i)\le\log\sum F_i S\le0.
$$
The final comparison uses the complete local strategy including mismatches. For the agreement cost the excess over the two divergences is bounded by $1-D(l\Vert(p+q)/2)$. Null local settings under the tilt can use arbitrary replies. On odd steps one transposes the input law, score and answer order together. This preserves the local score bound.

**Information charged to the tilt.** Replacing the last answer transition of the projected reference by $r_Y$ changes its divergence from $P_i$ by exactly $\mathbb E_{P_i}\log(ds_i^2)\le n$. The preceding question transition ignores all past answers. The chain rule thus gives (6), with the extra nonnegative terms
$$
 D(P_{Z|XY}\Vert R_{Z|X})+
 D(P_{A|XW}\Vert R_{A|XW})+
 D(P_{B|Y}\Vert r_Y).
$$
All conditional divergences are averaged under the tilt. For (7), the endpoint comparison law in $c$ sums to one by the frame identity even for two settings on the same side. Consequently
$$
 n-k\le D(P_{C|ZY}\Vert r_Z)+I(C;U_t|ZYB)+I(C;B|ZY)
 \le D_0+I(W;B|Y).
$$
The last step uses the reference Markov property **only under the reference law**. At the first edge $W=(X,A)$ is a repeated variable. At the last edge $I(C;U_t|ZYB)=0$. These checks include $t=2$. Subtracting leaves $2D_0+k$ for the four terms claimed in §4.

**Constants and entropy.** Write $f_i=I(Z;X_{i+1}|X_i)$ and $g_i=I(Z;X_i|X_{i+1})$. The forward sum is at most $D_0$ by projection onto settings and expansion against the Markov kernels. The difference $g_i-f_i=I(Z;X_i)-I(Z;X_{i+1})$ yields $\sum_i(f_i+g_i)\le2D_0+\log m$. This recovers $b_t=2+2/t$. The remaining endpoint term after cancellation is $-k/t$ on the upper-bound side. Jensen then costs exactly $(t+1)(n-M)$. The geometric comparison uses the original input distribution. Conditioning on a dyadic class changes the mean $M_j$ but preserves $\sum_j p_j M_j=M$. Paying the entropy of the class only once is therefore justified, including when an arbitrarily large alphabet carries arbitrarily small total mass. For $H=0$ the class is deterministic. A fixed even $t>C$ gives the reported rate gap. For the logarithmic deficit the chosen $t$ tends to infinity and $(t+2)(n-E)\le n/4+o(n)$.

For (10) I also got the same exponent by Hölder. For $0\le V\le1$,
$$
 w\le (\mathbb E_{\mu p}s V^{1/a_0})^{2/3}
       (\mathbb E_{\mu p}V/s^2)^{1/3}
 \le 2^{2(1+\log m/t)/(3a_0)}\omega^{2/(3a_0)}(d\omega)^{1/3}.
$$
The first inequality uses $V\le V^{(1+2/a_0)/3}$. The product of the two marginals bounds the second factor, with null overlaps omitted. Taking logs gives precisely $3(t+1)$ multiplying $\log(1/w)$. No lower bound on $\omega$ beyond positivity is necessary.

## Flat case

The reference-basis construction is valid for complex bases by resolving the identity in the transition amplitude before applying Cauchy–Schwarz. At a supported edge $q$ is a mixture of predecessor posteriors including $p$ with positive weight. This proves $p\ll q$. Conditioned on the reverse path, the support bound propagates by multiplying matrices. The adjoint requires the column bound as well as the row bound. The divergence for the endpoint pair is bounded along **each** such path, so averaging over the intermediate settings needs no local access to them. The expected agreement penalty telescopes, and summing the positive decreasing linear terms dominates their integral. This recovers the factor $1/2$ in (2).

The Pauli sign ratio is a character on the intersection because the two multiplication signs cancel. Here “stabiliser basis” should mean a common eigenbasis of a maximal commuting Pauli group, as in the derivation. A basis merely assembled from stabiliser states need not qualify. For instance $|00\rangle,|01\rangle,|1+\rangle,|1-\rangle$ against the computational basis has nonzero squared overlaps of both $1$ and $1/2$.

## Additional scope check for a separate referee

The question about unequal Schmidt coefficients at the end of the main proof appears tractable when the Schmidt rank is at most $d=2^n$. The following derivation is independent of the verdict above and has not itself had a fresh review.

Set $B=1+\log m/t$ and $r=(1+2/a_0)/3=(t+2)/(3(t+1))$. For **any** nonnegative score $F$ of local mean at most one, the Hölder calculation just used gives, on a maximally entangled state of dimension $j$,
$$
 \mathbb E_{\mu p_j} F^r
 \le (\mathbb E_{\mu p_j} sF^{1/a_0})^{2/3}
       (\mathbb E_{\mu p_j} F/s^2)^{1/3}
 \le 2^{2B/(3a_0)}j^{1/3}.
$$
Equation (9) uses only the frame identity and $n=\log d$, so it works at every integer dimension $j$. Compressing the original POVMs to a $j$-dimensional Schmidt subspace gives POVMs there. Refining them while keeping the score constant on the refined labels preserves its local bound.

Fix the original POVMs $M,N$ and let $T=\sum_{xyab}\mu(x,y)F(x,y,a,b)^r M_{a|x}\otimes N_{b|y}\ge0$. Write the nonnegative Schmidt amplitudes of a unit vector in decreasing order as $c_1,\ldots,c_d$, padding with zeros (enlarge local spaces and extend POVMs arbitrarily on unused dimensions if necessary), and put $c_{d+1}=0$. In those Schmidt bases let $\Phi_j$ use the first $j$ terms. Since
$$
 \psi=\sum_{j=1}^d\sqrt j(c_j-c_{j+1})\Phi_j,
$$
the triangle inequality for $T^{1/2}\psi$ gives
$$
 \|T^{1/2}\psi\|
 \le 2^{B/(3a_0)}\sum_{j=1}^d c_j[j^{2/3}-(j-1)^{2/3}]
 \le 2^{B/(3a_0)}\sqrt{(4/3)d^{1/3}}.
$$
Indeed the sum of squared increments is at most $\int_0^d ((2/3)x^{-1/3})^2\,dx$ by Cauchy–Schwarz on each unit interval. Squaring, taking logs and using the optimal score of §2 with Jensen yields
$$
 (t+2)E\le B+(t+1)n+3(t+1)\log(4/3).
$$
This is an additive loss of less than $1.25$ bits of evidence against the direct-measurement support bound. Mixing the classwise local competitors gives
$$
 E\le H(J)+\frac{1+(H+1)/t+(t+1)n+3(t+1)\log(4/3)}{t+2}.
$$
This weaker Shannon estimate still forces superlinear entropy at rate one and $\Omega(n^2/\log n)$ at logarithmic deficit. For the latter, if $H<n^2$, absorb $H(J)=O(\log n)$ into the deficit before choosing $t$ of order $n/\log n$ with a sufficiently small constant. The bound also holds for mixtures of such states by convexity. This argument controls log Schmidt rank. It leaves open the corresponding statement with only the entropy of entanglement bounded and arbitrarily large Schmidt rank.
