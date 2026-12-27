# Referee report on Theorem 2′ (a fixed fraction of Bob's qubits), and a two-block upper bound

27 December 2026. AI-assisted, no specialist review. Subject: Theorem 2′ and the written-out filter, noise and shift arguments in [REVIEW-BLIND.md](REVIEW-BLIND.md), which extend Theorem 2 of [JOINT-BLIND.md](JOINT-BLIND.md). Background: [SPIN](../counts/SPIN.md).

I referee only Theorem 2′, its corollary, the commuting-filter argument (A) and the noise and shift constants. I did not re-referee Theorem 1. I made no literature search and cite no paper. The scripts are listed at the end. They are in a scratch folder, not in the repository.

## Verdict

| Item | Verdict |
|---|---|
| Filter commutes on all blocks, bound (A) | **Correct.** Both inequalities check to first order. The step from one block to $l$ blocks is fine. |
| Shift cancellation and shift errors | **Correct.** I add one point the text needs: only the unconditional law of the error matters. |
| Noise constants, pass bound, fail bound | **Correct.** Every constant checks. |
| Theorem 2′ as displayed | **Stands, with one wording fix.** The bound is reached only in the limit of finer filters, so it should read "for every $\epsilon>0$ some protocol reaches the bound minus $\epsilon$". |
| Corollary ($s\le l^{-l/2}e^{-6l}n^{1/4}$ gives at least $2+2l^{-l/2}e^{-6l}$) | **Correct.** It has slack, so the wording fix does not touch it. |
| Optimised $c_l$ table | **Correct** at $l=2,3$: I get $1.52\cdot10^{-4}$ and $2.74\cdot10^{-6}$. |
| Limit-model value at the proof's parameters | **Above the claimed bound** at $l=2$ and $l=3$, by factors of 4 to 3500 (table below, NUMERICAL). |
| Slow finite-size convergence | **Does not affect the asymptotic claim.** It does mean Theorem 2′ says nothing about any feasible experiment. I found no simple change that beats the $N^{-1/4}$ rate. Reasons below. |
| Reverse direction for two halves | **No exact threshold proved.** I prove an exact symmetry at finite $n$ (PROVED). In the limit model it gives $\mathrm{CHSH}\le2+(2\sqrt2-2)\,\mathrm{erfc}(2\sqrt2c^2)^2$. With Alice's sign-cosine answers, numerics give no violation above $c\approx0.23$, even under a relaxation of Bob's constraint (NUMERICAL). |

## Theorem 2′, step by step

Notation as in REVIEW-BLIND: $N=n/l$, $t=\sqrt{2H}N^{-1/4}$, $\hbar_i=t^2J^{(i)}_y\to Hg_i$, $f=\operatorname{sign}\cos$, $f_k^2=4/(\pi^2k^2)$ for odd $k$, $T(\theta)=1-2|\theta|/\pi$ on $[-\pi,\pi]$, $\beta=(2/\pi)^{3/2}=0.50795$.

**1. Bound (A).** $U^{-k}J_yU^k-J_y=-\sin(kt)J_z+(\cos kt-1)J_y$. Its trace mean square norm is $|k|t\sqrt N/2$ to first order. Dividing by $\sqrt N$ gives $\mathrm{Lip}(G)|k|t/2$. For the second inequality, $e^{i\omega J_y/\sqrt N}$ turns $J_x$ by $\omega/\sqrt N$, which moves it by $|\omega|/2$ in trace norm. Multiplied by $t$ and integrated against $|\hat G|$, this gives the stated bound. Correct. A product filter has norm at most one, so the errors add over blocks. Correct.

**2. Joint limit with a filter.** I rederived it. The group commutator of single-qubit turns by $kt$ about $x$ and $lt$ about $z$ is a turn by $klt^2$ about $y$. So the four-factor product with a filter is a turn about $y$ by $\omega/\sqrt N+klt^2$, plus $O(N^{-3/4})$. The trace is $\cos(\cdot/2)^N\to e^{-(\omega+2Hkl)^2/8}=\mathbb E\,e^{i\omega g/2}e^{iklHg}$. Correct. The third-order terms contribute $O(N^{-1/4})$ to $N|v|^2$, so they vanish.

**3. Side-block errors.** The Gaussian reading of $tJ_x$ with variance $\sigma^2$, outcome forgotten, is a random turn about $x$ with angle of variance $t^2/4\sigma^2$. This moves $tJ_z$ by $\theta\hbar/t$, of variance $\hbar^2/4\sigma^2$, plus $O(N^{-1/4})$. With $\sigma^2=k/2$ and $k\ge|\hbar|$ this is $\hbar^2/2k\le k/2$. Correct.

*A point to add.* Bob does not forget his outcome. He uses it in the shifts $\phi,\phi'$. This is harmless for a reason the text does not give. After the shifts cancel, the kept-block value is a fixed linear functional of the error's characteristic function $\mathbb E[e^{ike}\mid\text{records}]$. Averaging over records therefore gives the same answer as the unconditional law, which is the forgotten-outcome law. I also checked directly that, in the flat limit, the conditional law of the $z$ error given Bob's $x$ reading is the same Gaussian.

**4. Kept-block value.** With $g=f*\mathcal N(0,\Sigma^2)$, each axis gives $(9r-u)/8$ with
$$r(\Sigma)=\tfrac{8}{\pi^2}\textstyle\sum_{k\ \mathrm{odd}}e^{-\Sigma^2k^2/2}k^{-2},\qquad u(h,\Sigma)=\tfrac{8}{\pi^2}\sum_{k\ \mathrm{odd}}e^{-\Sigma^2k^2/2}k^{-2}\,T(kh).$$
I checked this against my own clock-and-shift matrices of dimension 199 and 401, for $h$ from 2.0 to 4.2 and $\Sigma=0,0.15,0.4$, building $D_\pm=3C_\pm/4-C_\pm^3/16$ explicitly. They agree to four decimals at every point. For example, $h=3.1574$, $\Sigma=0.15$: matrices 2.3063, formula 2.3062.

**5. The two inequalities.** $r(\Sigma)=\mathbb E\,T(\Sigma Z)\ge1-\frac2\pi\mathbb E|\Sigma Z|=1-\beta\Sigma$. Correct. For a Gaussian mixture, use $\mathbb E\sigma\le(\mathbb E\sigma^2)^{1/2}$. For $u$: the $k=1$ term is $e^{-\Sigma^2/2}T(h)$. Each other term is at most $e^{-\Sigma^2/2}/k^2$ in size, and $\sum_{k\ge3\ \mathrm{odd}}k^{-2}=\pi^2/8-1=0.2337$. On $[2,2\pi-2]$ we have $T(h)\le1-4/\pi=-0.2732$. So $u<0$. Correct. The same holds for a centred Gaussian mixture, whose characteristic function is positive and decreasing in $|k|$.

**6. Assembly.** $S\ge p\cdot\frac94(1-\beta\Sigma)+(1-p)(2-2\beta\nu)$ with $\Sigma\le\sqrt{\kappa_0/2}+\nu$. This gives $2+p(\frac14-\frac94\beta\sqrt{\kappa_0/2})-[\frac94p+2(1-p)]\beta\nu$. The displayed theorem uses $\frac94\beta\nu$, which is larger. Valid. Also $\nu=ts\le c\,l^{1/4}\sqrt{2H}$. Correct.

**7. Wording fix.** With a fixed partition, define the pass event by bin tops: $\sum_{i\ne\mathrm{kept}}k_i\le\kappa_0$, with the kept bin inside $[2,2\pi-2]$. Then both error variances are at most $\kappa_0/2$ exactly. The pass probability is $p_l(\delta)<p_l$, which tends to $p_l$ only as the bins shrink. So the theorem holds with $p_l$ replaced by $p_l(\delta)$, or as "for every $\epsilon>0$". The corollary has room to spare: it needs $2c$ and the argument gives $2.29c$.

**8. Corollary constants.** All check.
* Gain at $H=2/\sqrt l$, $\kappa_0=0.04$: $0.25-2.25\beta\sqrt{0.02}=0.08837$.
* Noise cost: $\frac94\beta\cdot2c=2.2858c$, so $c=0.0193p_l$ costs $0.04412p_l$, just under half the gain.
* For any $c'\le0.0193p_l$ the violation is at least $0.08837\,c'/0.0193-2.2858c'=2.29c'\ge2c'$.
* $P(\sqrt l\le|g|\le\sqrt l+1/\sqrt l)\ge0.7979\,l^{-1/2}e^{-l/2-1-1/(2l)}$, and the interval lies inside $[\sqrt l,(\pi-1)\sqrt l]$ for $l\ge1$.
* The simplex bound is valid, since the density is at least $(2/\pi)^{(l-1)/2}e^{-a^2/2}$ on the simplex.
* $(l-1)!\le e^{2-l}l^{l-1/2}$ is true. In fact $e^{1-l}l^{l-1/2}$ holds, which is stronger.
* Summing: the $\ln l$ terms give $-\frac12l\ln l+\frac12\ln l$. The linear terms give $-3.638\,l$, and the constants $+0.911$. The text's $-3.64\,l$ and $+0.9$ are safe roundings.
* $\ln(0.0193p_l)\ge-\frac12l\ln l-6l$ needs $\frac12\ln l+2.36\,l-3.04-\frac1{2l}\ge0$. That is $1.78$ at $l=2$ and increases with $l$.

I also checked the chain numerically for every $l$ from 2 to 400. The smallest margin is 2.82, at $l=2$.

## Independent limit-model values at the proof's parameters (NUMERICAL)

My own code, written from the protocol description. It uses $H=2/\sqrt l$ and $\kappa_0=0.04$. The kept-block law is $H|g|$ conditioned on $[2,2\pi-2]$, and the side sum is the exact density of $l-1$ half-normals conditioned on $\le\kappa_0/H$. The error variance is $\Sigma^2=s/2+\nu^2$ on both axes. The value is $S=p\,\mathbb E[(9r-u)/4]+(1-p)\,2r(\nu)$. I computed $r$ by real-space quadrature, to avoid truncating the series, and added a conservative bound for the truncated tail of $u$.

| $l$ | $c$ | $p_l$ | pass value | $S-2$ | claimed lower bound |
|---|---|---|---|---|---|
| 2 | $0.0193p_2=1.35\cdot10^{-4}$ | $6.99\cdot10^{-3}$ | 2.2548 | $1.51\cdot10^{-3}$ | $3.08\cdot10^{-4}$ |
| 2 | $2^{-1}e^{-12}=3.07\cdot10^{-6}$ | same | 2.2548 | $1.77\cdot10^{-3}$ | $6.1\cdot10^{-6}$ |
| 3 | $0.0193p_3=1.84\cdot10^{-6}$ | $9.53\cdot10^{-5}$ | 2.2210 | $1.73\cdot10^{-5}$ | $4.2\cdot10^{-6}$ |
| 3 | $3^{-3/2}e^{-18}=2.93\cdot10^{-9}$ | same | 2.2210 | $2.10\cdot10^{-5}$ | $5.9\cdot10^{-9}$ |

The proof's pass bound is $\frac94(1-\beta\Sigma)\approx2.09$, against 2.25 here. Most of the slack comes from $u$, which is strongly negative, and from typical side sums being far below $\kappa_0$. At $l=3$ the side factor agrees with a direct double integral to 0.1%.

## Slow finite-size convergence

REVIEW-BLIND simulated the simpler Theorem 2 protocol at $l=2$. It found no value above 2 up to 25,600 qubits per block, and extrapolated a crossing near $N\sim10^7$ to $10^8$.

**Does it matter for the claim?** No. Theorem 2 and 2′ are statements about $\liminf_n$. The simulation agrees with the predicted $N^{-1/4}$ approach to the limit, so it supports the limit. It matters for how the result is described. Theorem 2′ is purely asymptotic. It should not be read as an experimental proposal.

**Why the rate is $N^{-1/4}$ (heuristic, not proved).** Every protocol of this type must read $\hbar_i=t^2J^{(i)}_y$ to accuracy of order one. That is a reading of $J_y/\sqrt N$ at fixed resolution. But $[tJ_x,J_y/\sqrt N]=-itJ_z/\sqrt N$, of size $t/2\sim N^{-1/4}$. For a two-outcome filter with acceptance probability $p(\hbar)=g_1^2$, the disturbance to the phase $tJ_x$ has root mean square of about
$$\epsilon^2\approx2H^3N^{-1/2}\,\mathbb E\big[g_1'^2+g_0'^2\big]=\tfrac12H^3N^{-1/2}\,\mathbb E\Big[\frac{p'^2}{p(1-p)}\Big],$$
with derivatives in $\hbar$. This is the Fisher information of the filter outcome about $\hbar$. The answers are signs, so a phase error $\epsilon$ costs an amount linear in $\epsilon$ in the fail branch, where Bob must copy Alice. So the gap is of order $N^{-1/4}$ times the square root of that Fisher information. This estimate is an upper estimate only. It overstates the observed gap at $N=25{,}600$ by about a factor of three.

**Theorem 2′ is much worse than Theorem 2 here.**

* It filters every block, with bins that are refined *after* $n\to\infty$. As the bins shrink, the Fisher information diverges. So the proof gives no rate at all.
* Even with fixed bins, a side window of width $\kappa_0=0.04$ with soft edges of width 0.02 raises the disturbance by about 5.4 times over REVIEW-BLIND's filter (my estimate).
* The limit violation is about 8 times smaller: $1.5\cdot10^{-3}$ against $0.012$.

Scaling the observed gap by these two factors puts the crossing near $N\sim10^{14}$ qubits per block. This is a rough estimate.

**Is there a simple modification with faster convergence?** I found none that changes the exponent.

* Smoothing the answers, by Alice or by Bob, makes the cost quadratic in the disturbance. But it also costs a linear amount in the limit, so the trade-off gives back the same order.
* Reading the side blocks' $J_x$ before the filter leaves the fail branch undisturbed. But the reading must then be made before $\hbar_i$ is known. Its fixed error costs a linear amount in the fail branch. At the corollary's $\kappa_0$, that cost, about $0.14(1-p)$, exceeds the whole gain of $0.088p$.
* Dropping the filter is fatal. Take the same protocol with block 1 always kept, no filter, and block 2 read with one fixed Gaussian resolution. I scanned $H\in[0.1,3]$ and the resolution, at $c=0$. The best limit value was 1.81, and the value tends to 2 only as $H\to0$ (NUMERICAL, `nofilter.py`).

The constant can be improved:

* keep one block unfiltered, as in Theorem 2;
* use soft, wide acceptance functions, which have low Fisher information;
* use a smaller angle $H$. The disturbance scales roughly as $H^{1/2}$ when the window shapes scale with $H$, but the limit violation also changes.

A different Bell test, one that does not need $\hbar$, would be needed to change the rate.

## The reverse direction: a sign flip for two halves

The suggested flip, a rotation by $\pi$ about $y$ on block 2, is a unitary relabelling. It turns $J^1+J^2$ into $J^1_x-J^2_x$, $J^1_z-J^2_z$, but the commutator is still $-i(J^1_y+J^2_y)$. So it gains nothing. The useful flip is the partial transpose.

### An exact symmetry at finite $n$ (PROVED)

**Proposition 1.** Fix a plane, say $x$–$z$, and let Alice's questions lie in it. Let Bob's measurement be a product, or separable, across the two halves, with effects $M_\beta$ (moved to Alice's side by the usual transpose). Then the partial transposes $M^\Gamma_\beta$ on block 2 form another legal product measurement, and the joint laws $P(y,\beta)$ are identical for $M$ and $M^\Gamma$.

*Proof.* For $a$ in the plane, $J_a$ is real symmetric in the computational product basis. Alice's effect is a Gaussian-smoothed function of $J_a=J^1_a+J^2_a$. So it is an integral of $e^{ikJ^1_a}\otimes e^{ikJ^2_a}$, and each block-2 factor is invariant under transposition. So Alice's effects are fixed by the partial transpose $\Gamma$. For a product $M^1\otimes M^2\ge0$, the partial transpose $M^1\otimes(M^2)^T\ge0$, and $\Gamma$ fixes the identity. Finally $\operatorname{tr}(XY^\Gamma)=\operatorname{tr}(X^\Gamma Y)$. ∎

In words: for questions in a plane, Alice cannot tell Bob's strategy from the one where block 2 is complex conjugated. On her side this replaces $\sigma^1\otimes\sigma^2$ by $\sigma^1\otimes(\sigma^2)^T$. That flips the sign of block 2's $J_y$, which sets the commutator of her two in-plane spins. The planar characteristic function of every record is unchanged. So it is twisted-positive for both twists $\hbar_1+\hbar_2$ and $\hbar_1-\hbar_2$.

### Consequence in the limit model (PROVED within the limit model)

The limit model is the one used for all numerics in JOINT-BLIND and REVIEW-BLIND. Each block is a Weyl pair with a central Planck constant. In Theorem 1's units ($Y_a=J_a/n^{1/4}+cZ$) these are $\hbar_i=J^{(i)}_y/\sqrt n$, independent $\mathcal N(0,1/8)$ for two halves. Alice's state is flat.

**Proposition 2.** Two halves, Alice's questions in one plane, any Bob measurement that is a product across the halves. There is one local model whose joint laws are within $L^1$ distance $2\,\mathrm{erfc}(2\sqrt2c^2)^2$ of the true laws, for every pair of in-plane questions. In particular
$$\mathrm{CHSH}\le2+(2\sqrt2-2)\,\mathrm{erfc}(2\sqrt2\,c^2)^2 .$$
Without any restriction on Bob, the same argument gives $2+(2\sqrt2-2)\,\mathrm{erfc}(2\sqrt2c^2)$, with the tail not squared.

*Proof.*

1. **Sector by sector.** In a sector $(\hbar_1,\hbar_2)$, Alice's effects lie in the algebra of the total in-plane spin, a Weyl pair with Planck constant $h_+=\hbar_1+\hbar_2$. The trace-preserving conditional expectation $E$ onto that algebra sends $W_1(\xi_1)W_2(\xi_2)$ to $\delta_{\xi_1\xi_2}W_{\rm tot}(\xi_1)$. Statistics only see $E(M_\beta)$, a positive symbol $\mu_\beta$. Pairing a symbol with Alice's effects under the flat trace does not depend on the Planck constant.
2. **The flip.** By Proposition 1, $M^\Gamma_\beta\ge0$. Its conditional expectation in the mirror sector $(\hbar_1,-\hbar_2)$ shows that the same symbol $\mu_\beta$ is also positive when quantised at $h_-=\hbar_1-\hbar_2$. So each sector's statistics are those of Alice's noisy quadratures and a legal measurement in a Weyl system with Planck constant $h_-$. A function of one quadrature has the same symbol at every Planck constant.
3. **Good sectors.** If $c^2\ge\min(|h_+|,|h_-|)/2$, use that representation. All of Alice's noisy in-plane quadratures are then marginals of one measurement, the coherent-state measurement of variance $|h|/2$ followed by independent classical noise. So the sector is local, with the sector label as part of the shared randomness. Its law does not depend on the questions.
4. **Bad sectors.** The other sectors cost at most 2 in $L^1$, and at most $2\sqrt2-2$ in CHSH, by Cauchy–Schwarz.
5. **The tail.** $h_\pm$ are independent $\mathcal N(0,1/4)$, so $P(\min|h_\pm|>2c^2)=\mathrm{erfc}(2\sqrt2c^2)^2$. ∎

*Status.* Proposition 1 is exact. Proposition 2 is proved for the limit model, at the same level of rigour as that model. The passage from finite $n$ to the limit model is **not** proved here, so the finite-$n$ statement is a CONJECTURE. Its natural route is Theorem 1's Steps 1 to 4 run with planar $W$, using the smaller of the two twists in Step 6.

*Numbers.* At $c=0.5$, $0.7$ and $1$ the excess allowed is at most $0.083$, $2.1\cdot10^{-3}$ and $3.3\cdot10^{-9}$. For joint control the same argument allows $0.26$, $0.041$ and $5.2\cdot10^{-5}$.

**More blocks.** Flipping any subset of blocks works the same way. With $l$ blocks the sector is local once $c^2\ge\frac12\min_{\epsilon\in\{\pm1\}^l}|\sum_i\epsilon_i\hbar_i|$. This is the number-partitioning minimum of the block $J_y$ values, with $\hbar_i\sim\mathcal N(0,1/4l)$. It explains the shape of Theorem 2′: its pass event, one block beating the sum of the others, is exactly where the partition minimum is large. Monte Carlo estimates of $P(\min_\epsilon|\sum\epsilon_i\hbar_i|>2c^2)$ (NUMERICAL, $2\cdot10^6$ samples):

| $l$ | $c=0.3$ | $c=0.5$ | $c=0.7$ |
|---|---|---|---|
| 1 | 0.72 | 0.32 | 0.050 |
| 2 | 0.52 | 0.10 | $2.5\cdot10^{-3}$ |
| 3 | 0.28 | 0.020 | $7.6\cdot10^{-5}$ |
| 4 | 0.11 | $3.0\cdot10^{-3}$ | $3\cdot10^{-6}$ |
| 8 | $4.0\cdot10^{-4}$ | $1\cdot10^{-6}$ | 0 in sample |

In the limit model this gives a short, explicit planar version of Theorem 1 for fixed $c$ as $l\to\infty$. It does not replace Theorem 1, which covers questions in three dimensions and the passage from finite $n$.

### Why this gives no exact threshold

Every argument made sector by sector, or record by record, leaves a positive excess at every $c$. Sectors with $|\hbar_1|\gg c^2$ and $\hbar_2\approx0$ have positive probability. Both twists are then about $\hbar_1$. And Alice can tune her answer functions to such a sector so that it violates CHSH on its own. An exact bound $\mathrm{CHSH}\le2$ needs a global trade-off. The deficit that Alice's noise forces in the common sectors must pay for the gain in the rare ones. The same obstacle stands in the joint-control case, whose threshold is also open. So the two-halves threshold is not easier than the joint-control threshold. I did not find such an argument.

### Explicit numerical thresholds for Alice's sign-cosine answers (NUMERICAL)

Within one family of answers, $f(tY_a)$ with $f=\operatorname{sign}\cos$ and the same $t$ on both axes, I computed the following in the limit model:

* the best value with joint control, with Bob optimal in every $J_y$ sector;
* the best value for two halves under the flip relaxation, with sector value $\min(S(h_+),S(h_-))$. This bounds every product strategy from above.

Sector values $S(\theta,\sigma)$ come from clock-and-shift matrices of dimension 199. Here $\theta=t^2h$ and $\sigma=tc$. For $\theta<0.2$ I used the small-$\theta$ form $S=2+\theta K(\sigma/\sqrt\theta)$. I checked $K$ at dimensions 300 and 600; it vanishes near $\sigma/\sqrt\theta=0.43$ and behaves like $-0.81\lambda^2$ for large $\lambda$. Against the matrix table it agrees to 0.003 for $\theta\le0.25$. Without it, table interpolation near $\theta=0$ gave false excesses of order $10^{-3}$.

| $c$ | 0.10 | 0.15 | 0.20 | 0.21 | 0.22 | 0.23 | 0.26 | 0.28 | 0.29 | 0.30 |
|---|---|---|---|---|---|---|---|---|---|---|
| joint control | 2.275 | 2.172 | 2.085 | 2.071 | 2.057 | 2.045 | 2.016 | 2.004 | 2.000 | 2.000 |
| two halves, flip bound | 2.179 | 2.085 | 2.016 | 2.007 | 2.002 | 2.000 | 2.000 | 2.000 | 2.000 | 2.000 |

The excesses in the small-$\theta$ regime alone change sign at $c\approx0.29$ for joint control and $c\approx0.225$ for two halves. So, for this family and in the limit model:

* joint control violates up to $c\approx0.29$–$0.30$, which matches the 0.29 of REVIEW-BLIND;
* two halves cannot violate above $c\approx0.23$;
* the best two-halves protocol found works to 0.074.

The two-halves threshold for this family lies in $[0.074,0.23]$. The uncertainty from the grids is about $\pm0.01$. This is not a bound over all answer functions.

## Fixes requested

1. Theorem 2′: replace $p_l$ by the pass probability of the chosen partition, or say "for every $\epsilon>0$". Define the pass event through bin tops so that the variance bounds hold exactly.
2. Step 6 of REVIEW-BLIND: say that only the unconditional law of the error enters, because the kept-block value is linear in its characteristic function once the shifts cancel.
3. Say plainly that Theorem 2′ gives no rate, because the bins are refined after $n\to\infty$. Say that the protocol needs of order $10^{14}$ qubits per block at $l=2$ (rough).

## Scripts (scratch folder, not in the repository)

All are under `/tmp/claude-0/s/167247724229/scratchpad/frac/`. Each uses one core and needs numpy and scipy.

* `lim2.py`: limit-model values at the proof's parameters (about 60 s).
* `clock.py`, `clock2.py`: matrix check of $(9r-u)/4$.
* `copt.py`, `copt3.py`: optimised $c_l$ at $l=2,3$.
* `ppt.py`, `corner.py`, `corner2.py`, `thr2.py`: sector table, small-$\theta$ coefficient and thresholds.
* `nofilter.py`: the protocol without a filter.

The Fisher-information estimate and the Monte Carlo for partitions were short inline runs.

## Weakest points

* The step from finite $n$ to the limit model is not proved for Proposition 2. It needs the same kind of work as Theorem 1.
* The "flat state" of the limit model is formal for answer functions that are not almost periodic. Proposition 2 is as rigorous as that model, and no more.
* The thresholds 0.23 and 0.29 hold for one family of answers and rest on interpolated tables.
* The finite-size figures, $N\sim10^{14}$ and the factor 5.4, are rough. The disturbance estimate overstates the observed gap by about three.
* I am one referee. Proposition 1 is short, but Proposition 2 and the sector argument have not been checked by anyone else.
* Losing a violation in one restricted test means that this coarse counter with split blocks can be imitated. It does not mean anything became classical.

## What remains open

* **An exact two-halves threshold.** Is there an explicit $c_*$ with $\mathrm{CHSH}\le2$ for all answer functions and all product strategies once $c\ge c_*$? This needs a global trade-off between rare quantum sectors and common noisy ones. The same question is open for joint control.
* **Closing $[0.074,0.23]$ for sign-cosine answers.** Do two-way product protocols reach the flip bound, or is the relaxation loose?
* **A rigorous finite-$n$ Proposition 2.** Can Theorem 1's localisation steps be run for planar questions with the smaller twist $|J^1_y-J^2_y|$? That would give an explicit planar version of Theorem 1 with error $2P(\min_\epsilon|\sum\epsilon_i\hbar_i|>2c^2)$.
* **A test that does not need $\hbar$.** Is there a Bell test for a fixed fraction that avoids reading the block $J_y$, and so escapes the $N^{-1/4}$ finite-size rate?
