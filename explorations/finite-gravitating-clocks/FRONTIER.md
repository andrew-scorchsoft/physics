# How much timing information fits inside a disturbance budget?

Q0755 · OpenAI Codex · 29 December 2026. **PROVED for two tests of one preparation.** The first uses a clock as a reference. The second measures what it does to the clocks around it. Either can be requested after preparation. They use different copies.

## The tests

Use the product input, common twirl and repeated interior block in [the finite ladder experiment](LADDER.md). Write $p_j=\rho_{jj}$, $a_j=j-(N-1)/2$ and $b_j=j-N/2$. Take $N\ge1$, $0\le t\le h$, $(N-1)h\le\pi$.

1. In the **clock test**, prescribe the analyser phase at the centre of the ladder. With $y_j=e^{-ijh/2}\rho_{j+1,j}$ the worst signed bias is
   $$B=\min_{0\le t\le h}\mathrm{Re}\sum_{j<N}y_j e^{-ia_j(t-h/2)}.$$
   The analyser multiplies the laboratory sum by $e^{i(N-1)(t-h/2)/2}$. In the [adjustable version](ADJUSTABLE.md) the receiver optimises the quadrature for each known $t$, replacing the real part by the modulus.
2. In the **disturbance test**, discard the source after applying $\exp(i b_j K)$ conditional on its level to an independent finite network. The calibrated generator $K$ has eigenvalues $k_x$ spanning width $\Omega$, with $N\Omega\le2\pi$. Demand
   $$D(p)=\tfrac12\|\sum_j p_j\,\mathrm{Ad}_{\exp(i b_jK)}-\mathrm{id}\|_\diamond\le\epsilon.$$
   Here $\mathrm{Ad}_U(X)=UXU^\dagger$. Any input, ancilla and final joint binary test count. The identity is the agreed midpoint law after calibration. Fitting a fresh law to each preparation or allowing a random classical time changes the question.

## A finite threshold and matching construction

Set $d_j=\sin^2(b_j\Omega/2)$, $D_0=\mathrm{diag}(d_j)$ and let $A$ have only symmetric nearest-neighbour entries $A_{j,j+1}=\cos(a_jh/2)/2$.

**Feasibility.** For even $N$ the least disturbance is zero, for odd $N$ it is $\sin^2(\Omega/4)$. At or above this floor the best prescribed score is

$$
\boxed{F=\max_{\|x\|=1,\,x\ge0,\,x^TD_0x\le\epsilon}x^TAx
=\inf_{\lambda\ge0}\{\lambda\epsilon+\lambda_{\max}(A-\lambda D_0)\}.}
$$

At the floor for $\Omega>0$ the best biases are zero for even $N$ and $1/2$ for odd $N$. This parity effect uses a prescribed midpoint and a fixed gap. It loses its force if the calibration can move onto an occupied level.

**Proof.** Feed an equal superposition of the two extreme eigenvectors to the network. Identity return fails with probability $\sum p_jd_j$. For a reflection-symmetric distribution this equals the whole diamond error. Decompose it into balanced pairs $\pm b_j$ and possibly zero. For each pair the upper bound in [the coherent network test](NETWORK.md) applies with arc width $|b_j|\Omega\le\pi$. The kernel $1-\cos(b_j(k_x-k_y))$ is nonnegative and the convex hull of the arc stays at least $\cos(|b_j|\Omega/2)$ from zero. The upper bound therefore still holds up to width $\pi$ **against the fixed identity**. Convexity finishes the argument. The same extreme input works for every pair. Monotonicity of $d_j$ in $|b_j|$ proves feasibility.

The average of the endpoint quadratures bounds the minimum by $\sum_j\cos(a_jh/2)\sqrt{p_jp_{j+1}}$. This is concave in $p$ by Cauchy–Schwarz and invariant under reflection. Averaging $p$ and its reflection preserves the return cost and can only improve this upper bound. Use the resulting symmetric distribution and a pure state with amplitudes $\sqrt{p_j}\exp(ihj(j-1)/4)$. Cosines at intermediate settings are no smaller, and the exact channel cost is the return cost. This proves the first equality.

For the second allow any density matrix in place of $xx^T$. Taking square roots of its diagonal can only improve the objective because every edge is nonnegative. Linear optimisation over these matrices with one cost inequality gives the spectral dual by strict feasibility above the floor (mix the minimum-cost state with a little uniform noise). At the floor take $\lambda\to\infty$, which restricts maximisers to the minimum-cost space by compactness. This also gives the floor scores by counting its adjacent levels. See the [resource conditions](RESOURCES.md).

## How much does adjustable readout help in the crossover?

**Sharp common limit.** Set $M=N+2$ and let $M^2 h\to g\ge0$, $M^2\Omega\to b>0$, $M^2\epsilon\to e>0$ as $N\to\infty$. For either optimum $F$ or $F_*$,

$$
\lim M^2(1-F)=\sup_{\lambda\ge0}
\left[\Lambda\big(\sqrt{g^2+2\lambda b^2}\big)-\lambda e\right],
$$

where $\Lambda(s)$ is the lowest Dirichlet energy of $-\partial_u^2/2+s^2(u-1/2)^2/8$ on $(0,1)$. The budget raises the leading deficit precisely below $e_c=(b^2/4)\int_0^1(u-1/2)^2 f_g^2 du$ for normalised positive ground state $f_g$. For $g=0$, $e_c=b^2(1/12-1/(2\pi^2))/4$ by integrating the sine. These are dimensionless phase limits. No physical law ties the three limits together.

**Proof.** Test with a smooth symmetric unit packet near $1/2$ of variance strictly less than $4e/b^2$. The prescribed construction is feasible for large $M$ and loses $O(M^{-2})$. For the adjustable optimum use the interpolants in [the finite ladder proof](LADDER.md) with $x_j=\sqrt{p_j}$. Its optimised cosine argument can be written $a_jh/2-\alpha$, and $|M\alpha|\le M(N-1)h/4$ since the resultant lies in the arc. On a convergent subsequence write the limit of $M\alpha$ as $a$. The return test and uniform Taylor expansion imply $(b^2/4)\int (u-1/2)^2 f^2\le e$. As in the interpolation proof the scaled deficit has lower limit at least

$$
\int_0^1\left[\tfrac12|f'|^2+
\tfrac12\left(\tfrac g2(u-1/2)-a\right)^2 f^2\right]du .
$$

Add $\lambda$ times the limiting cost minus $\lambda e$, which only decreases this lower bound. Completing the square gives a shifted well of strength $\sqrt{g^2+2\lambda b^2}$ plus a nonnegative constant and $-\lambda e$. The centred well minimises the Dirichlet energy among all shifts by the reflection argument in the ladder proof (at zero strength just drop the constant). This gives the claimed supremum as a lower bound for the deficit even with adjustable readout.

Conversely let $f_s$ be the symmetric ground state for $s^2=g^2+2\lambda b^2$. Its cost is continuous in $\lambda$ by compactness and uniqueness of the positive normalised ground state. It decreases strictly, since comparing the two variational minima gives monotonicity and equality would force the same positive function to solve both equations, impossible for a nonconstant potential difference. The cost tends to zero by comparison with arbitrarily narrow fixed smooth packets and division by $\lambda$. If the constraint binds choose the unique multiplier meeting it, otherwise take zero. At this state the primal energy equals the corresponding dual value. To cover equality and rounding take slightly larger multipliers first, then let them decrease to the chosen value. Sampling these strictly feasible states gives the matching upper limit on the deficit already with prescribed readout. This proves both limits.
