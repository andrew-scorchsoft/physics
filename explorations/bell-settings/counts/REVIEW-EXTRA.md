# D119 · Checks of the block restriction and the independent calculation

I checked [BLOCKS.md](BLOCKS.md) and [BLIND.md](BLIND.md) at `1e87eca` with both arguments in view. The bounds hold in their stated experiments. This is an AI mathematical check. No specialist has reviewed it. The block result assumes the cited Wasserstein theorem. I checked its statement and application, without independently verifying its proof.

## Does Bob's choice of partition leak into Alice's local law?

I checked this first because a separate simulation for each setting pair would give no Bell bound. Fix Bob's question and the classical randomness used to choose his apparatus. Alice's block Casimirs commute with every total spin component, so resolving them preserves **joint** probabilities with every Bob outcome. The initial state factors across the chosen blocks. The sector projections and Bob's raw measurements also factor. Thus, given the sector list, the raw outcomes are independent. Given those outcomes as well, the sharp component counts are independent. This argument would fail in general if one first conditioned on the classical postprocessing of the outcomes.

Write $J$ for the sector list. Couple $m$ to $G$ given $J$ and restore the raw answers $B$ given $(J,m)$. This restores the whole distribution because $m$ is a function of $(J,B)$. Alice's marginal given $J$ gives
$$
 v-a^TCa=\mathbb E[V_a\mid J]\ge0
$$
in every direction. Thus $H$ exists even for a singular residual covariance. Given $(J,B,G)$, the normalised projection of $H$ is still standard normal whenever the denominator is positive. One can feed its normal cumulative probability into the conditional sharp-count quantile function. The resulting scalar coupling is optimal for squared cost, since sorting two pairs in the same order minimises their summed squared discrepancies. If $V_a=0$ the count is deterministic there. If $\bar V_a=0$ then $V_a=0$ almost surely given $J$.

Only this last comparison depends on $a$. The vector $G+H$ given $J$ is centred Gaussian with covariance $vI$ because the two terms are independent given $J$. After rescaling, including the fresh draw at $v=0$, $T$ has the same law for all $J$ and all Bob settings. Each Bob setting therefore supplies a kernel for $B$ given a **common** shared $T$. The simulator need never reproduce the sector projections for different partitions simultaneously.

## Transport and constants

I opened [Fang, Su, Wang and Wang, Theorem 2.1, equation (2.1)](https://arxiv.org/html/2610.35354v1#S2). It allows independent, non-identically distributed, centred summands. With $b$ summands, let $v_h$ be the positive covariance eigenvalues of the unnormalised sum and $\Delta_i=X_i'-X_i$. Substituting $\sigma_h^2=v_h/b$ and multiplying the squared bound by $b$ gives
$$
 W_2^2\le 2\sum_h\min\left(v_h,
 \frac{\sum_i\mathbb E[|\Delta_i|^2\Delta_{ih}^2]}{v_h}\right)
 \le 4D^2\operatorname{rank}(C),
$$
since $|\Delta_i|\le D$ and $\sum_i\mathbb E\Delta_{ih}^2=2v_h$. Null directions contribute zero. For increments of norm at most $R$ this agrees with the paper's Corollary 2.1. For the scalar counts after subtracting their means, the diameter still does not exceed $2R$. No simultaneous coordinate estimate from the paper's Conjecture 2.1 is needed.

The vector and scalar root mean square costs are at most $\sqrt{48}R$ and $4R$. Conditional independence of the raw outcomes gives
$\operatorname{Var}(V_a\mid J)\le\sum_i\mathbb E[V_{ia}^2\mid J]\le R^2\bar V_a$.
Hence the third cost is at most $R$, giving $(5+\sqrt{48})R<14R$ for $R>0$.

For a separate check of the rescaling, the variance of the squared centred count on $n_i$ qubits is $n_i(n_i-1)/8$ after subtracting its squared mean square from the fourth moment. Conditional projection and independence yield
$$
 4\operatorname{Var}(v)/n\le\sum_i n_i(n_i-1)/(2n)\le(k-1)/2\le3k/4 .
$$
For the tail, given $j>0$ at least $2(\lfloor j/2\rfloor+1)$ levels satisfy $|m|\ge j/2$, which suffices for the stated fraction. Then $j_i>\sqrt r$ implies conditional probability at least $1/3$ of $|m|>\sqrt r/2$. The centred binomial tail is at most $2e^{-r/(2n_i)}$. Integrating the union bound cut off at one gives $2k(1+\ln(6n))$, and $R^2\le k^2/4$ holds pointwise.

The final Gaussian comparison retains identical $B$ and costs the squared displacement divided by $2s^2\ln 2$ in bits for $s>0$. At $s=c n^{1/4}$, fixed $c>0$, this gives $O_c(k(1+\ln n)/\sqrt n)$. A persistent positive CHSH gap under uniform settings requires $k=\Omega(\sqrt n/\log n)$ within the stated disjoint, non-adaptive architecture. The conclusion does not cover overlapping gates or bound their depth.

## Relative entropy in BLIND

The azimuthal average is valid before pairing with any Bob effect, including effects with coherences between multiplicity spaces. The common conditional Bob state at $(j,m)$ is the transposed normalised sector projection for that level. Bob's response in this comparison is independent of the residual beta draw. This makes it legitimate to compare Alice's Gaussian density with the **mixture** at fixed $(j,m)$, retaining the cancellation of the shift mean.

For the conditional density $p(r)\propto(1+r)^{j+m}(1-r)^{j-m}$,
$$
 ((1-r^2)p)'=2(m-(j+1)r)p .
$$
The boundary term vanishes even at $m=\pm j$. This gives the stated identity for $U$ with $s=(j+1)/(2\sigma^2)$, where $s$ here is dimensionless. For $s\le1/2$ the coefficient of $s^2$ after rationalising the chi-square estimate is
$$
 \frac{e^s}{2\sqrt{1-s^2}(1+\sqrt{1-s^2})}\le0.511 .
$$
For $s\ge1/2$, convexity gives $s/2\le s^2$. The spin average uses $(j+1)^2=j(j+1)+j+1$ and $2\mathbb E j+1\le\sqrt{1+3n}$. The zero-spin sector costs zero. The alternative $jr$ centre gives the smaller of the two stated global bounds when its mean squared cost $\mathbb E j/3$ is preferable.

For the variance adjustment, $dW/dU=-r/\sigma$. Applying the beta identity to $H'$ gives $-\mathbb E[UH']=t\mathbb E[WH'']+t^2\mathbb E[W(dW/dU)H''']/2$, exactly cancelling the heat-equation term of order $t$. At fixed $\rho<1$ the derivative bound is uniform. For the logarithm, the Gaussian prefactor is bounded below by $(2\pi)^{-1/2}$ and Jensen uses $\mathbb E(x-U)^2\le x^2+\rho$. Thus the tail domination is uniform for that $\rho$. Taking $\rho=1$ inside this step would lose the argument.

The limiting spin density has unit integral and second moment $3/4$, consistent with the trace. The lattice spacing in $j$ is one for either parity. With $a=2\rho c^2$ the omitted tail moment is
$$
 8\sqrt{2/\pi}\int_a^\infty x^3 e^{-2x^2}\,dx
 =\sqrt{2/\pi}(1+2a^2)e^{-2a^2}.
$$
The bounded second moments control the unbounded tail weight, and the limiting density has no atom at the cutoff. Dividing by $6c^2$ then sending $\rho$ to one gives the claimed exponential bound in **nats** for fixed $c$. It does not show exact locality at any finite $c$. For continuous Bob outcomes the argument uses the usual measurable measurement kernels and settings independent of the hidden variables.

## CHSH with signs of the ideal sums and differences

The two squared operators $(A\pm B)^2$ commute and multiply to $|[A,B]|^2$. Hence squaring the sum of their positive square roots gives $4I+2|[A,B]|$. This verifies the trace identity, including kernels. The chord and $u\ge u^2$ on $[0,1]$ give the coefficient $(\sqrt2-1)/2$ before the squared commutator. The four fundamental pairs have combined weight $64/\pi^4$. Conjugation of one single-qubit rotation by the other gives the base $1-2\sin^2(kt/2)\sin^2(lt/2)$, hence the exponent $-2k^2l^2$ at $t=2n^{-1/4}$.

With phases fixed, two different Fourier pairs give net single-qubit generator proportional to $(k-k')\sigma_z+(l-l')\sigma_x$. The normalised second-order trace deficit is $t^2((k-k')^2+(l-l')^2)/8$ in every ordering, so each such cross term vanishes after the tensor power. Fejér truncation controls both commutator errors in normalised Hilbert–Schmidt norm before the degree grows. The wrapped spectral measures converge to uniform and the bounded number of arc endpoints gives uniform control over shifts, including ties. No growing-frequency assumption is needed.

Each of four correlators loses at most twice the marginal flip probability, even when Bob's ideal choice depends on the phases. Substitution gives lower bounds on the limiting inferior gap of $0.0330684366\ldots$ at $c=0.08$ and $0.1549762175\ldots$ at $c=0.05$. Under uniform questions the signed product has expectation gap $\delta/4$, so total variation is at least $\delta/8$ and the KL bound is $\delta^2/32$ nats. Divide by $\ln 2$ for the units of [SPIN.md](SPIN.md). The measurement here differs from the cubic observable there. Both witnesses require collective control on Bob's side as constructed. The minimum sufficient block size and the optimal gap at fixed noise multiple remain open.
