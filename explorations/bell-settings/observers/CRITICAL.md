# Is there a finite critical constant for a noisy counter?

D122 · Working proof · 27 December 2026. AI-assisted, no specialist review. No independent referee has read this file yet.

This continues [SPIN.md](../counts/SPIN.md) and [BLIND.md](../counts/BLIND.md). Alice holds one half of each of $n$ Bell pairs. For a chosen axis $a$ she reads $J_a+N(0,s^2)$ once. Bob may measure all his halves together in any way. Put $s=c\,n^{1/4}$. Run [check_critical.py](check_critical.py) for the main numbers. The $n=160000$ run and the random-start searches were separate scratch runs and are not in that script.

## Answer in brief

"Two-setting test" means this: Alice has two axes, and turns each reading into a two-valued answer by any rule, which may be random and may change with $n$.

| Statement | Status |
|---|---|
| For $c\ge0.67$ (hand estimate) or $c\ge0.62$ (one-dimensional integrals evaluated by computer) every two-setting CHSH value is at most $2+o(1)$, uniformly over all rules. | PROVED |
| In that range one local model reproduces, up to $o(1)$, all of Bob's collective measurements at once for the chosen pair of rules. The relative-entropy evidence goes to zero. | PROVED |
| For $c\le0.1$ a written-out test has limiting value above 2. This doubles the 0.05 in Foundations 05. | PROVED, with a computed series |
| Square waves with long periods violate CHSH in the limit for every $c<0.2909$. | NUMERICAL, two methods |
| The two-setting critical constant is exactly this $c_*\approx0.2909$, set by a single sign corner. | CONJECTURE |
| For every finite $c$ Alice's two unbinned readings are not jointly measurable. | PROVED |
| There is a finite critical constant for each fixed number $m\ge3$ of binned settings. | CONJECTURE |
| With unboundedly many settings a violation survives at every $c$. | OPEN. The expected argument does not work, see below. |

So incompatibility never disappears at fixed $c$, but two-setting CHSH violation does. "Evidence disappears" here is about this restricted readout. It does not mean the pairs became classical.

## The limit model

Use Alice's noise as the unit of length: $X=J_x/s$, $Z=J_z/s$. In the limit
$$[X,Z]=-ik,\qquad k=h/c^2,\qquad h\sim N(0,\tfrac14),\qquad k\sim N\big(0,\tfrac1{4c^4}\big).$$
The number $k$ is central. Bob can learn it. It is independent of Alice's coarse position, so she cannot.

For $v>0$ let $\gamma_v$ be the centred Gaussian density of variance $v$, and $f_v=f*\gamma_v$. For periodic measurable $f,g:\mathbb R\to[-1,1]$ let $\tau_k$ be the trace on the algebra of periodic functions of $X$ and $Z$, so $\tau_k(a(X)b(Z))=\bar a\,\bar b$ with bars for averages over a period. Put $F=f_1(X)$, $G=g_1(Z)$ and
$$S_k(f,g)=\tau_k(|F+G|+|F-G|),\qquad S_*(c)=\sup_{f,g}\mathbb E_k S_k(f,g).$$
For fixed $f,g$, $S_k$ is Bob's best CHSH value in sector $k$.

**Perpendicular axes are the best case.** For axes at angle $\theta$ the commutator is $k=(a\times b)\cdot J/s^2$, of standard deviation $\sin\theta/(2c^2)$. This is the perpendicular problem at the larger constant $c/\sqrt{\sin\theta}$. Also $S_*$ is nonincreasing in $c$, because extra Gaussian noise is a processing of the answer.

### Theorem 1 (transfer). PROVED

For fixed $c$ and perpendicular axes,
$$\lim_n\ \sup_{f_n,g_n}\ S_n(f_n,g_n)=S_*(c),$$
the supremum running over all measurable rules $\mathbb R\to[-1,1]$, which may depend on $n$.

*Proof, lower bound.* Fix periodic $f,g$. $F$ and $G$ have absolutely convergent Fourier series. Take a word in $e^{i\omega J_x/s}$ and $e^{i\eta J_z/s}$. Its normalised trace is the $n$th power of a one-qubit trace. Multiply the rotations. If the $x$ angles or the $z$ angles do not sum to zero, the base is $1-\delta n^{-1/2}+o(n^{-1/2})$ with $\delta>0$ and the power tends to zero. If both sums vanish, the product is a rotation by $An^{-1/2}/c^2+O(n^{-3/4})$, with $A$ the signed area of the word, and the power tends to $e^{-A^2/(8c^4)}=\mathbb E_he^{ihA/c^2}$. This is the averaged Weyl trace of the word. All moments of $F\pm G$ converge, so by polynomial approximation of $|t|$ on $[-2,2]$ the CHSH value converges to $\mathbb E_kS_k$.

*Upper bound.* Work in a spin-$j$ block with $x=j/\sqrt n\in[\eta,1/\eta]$ and centre direction $u$ with $|u_y|\ge\eta$. The rest has probability $o_\eta(1)$. The constants below are uniform in these $j,u$ and in $f,g$.

(a) *Patches.* Let $N_u=j-J\cdot u$ and $K_u=(2j+1)^{1/2}Z^{-1/2}e^{-\varepsilon N_u/2}$, with $Z=\operatorname{Tr}e^{-\varepsilon N_u}$. By rotation invariance $\int K_u^2du=1$ for the normalised measure on the sphere. Put $\rho_u=e^{-\varepsilon N_u}/Z$ and $T(F)=\int K_uFK_u\,du$. By the triangle inequality for the trace norm
$$\tau_j|T(F)\pm T(G)|\le\int\|\sqrt{\rho_u}(F\pm G)\sqrt{\rho_u}\|_1\,du .$$

(b) *Local oscillator.* Identify the number basis of $N_u$ with that of one oscillator $(Q,P)$. On $N_u\le M$ we have $J_a=j\,a\cdot u+\sqrt j\,(a\cdot e_1Q+a\cdot e_2P)+R$ with $\|R\|\le C_M$. Dividing by $s$, Alice's two operators are approximated by $X^\circ,Z^\circ$ with commutator $-iju_y/s^2=-ik$, and the error is $O_M(1/s)$. By Duhamel's formula $e^{itJ_a/s}$ is approximated by its oscillator version on $N_u\le M$, uniformly for $|t|\le t_0$. The oscillator exponentials are displacements, so they keep all number moments bounded.

This passes to arbitrary rules. Cut $f$ to a window of length $2\Lambda$ around the centre $j\,a\cdot u/s$. The cut rule has $\int|\hat f(t)|e^{-t^2/2}dt\le C\sqrt\Lambda$ by Cauchy–Schwarz, with a uniformly small tail beyond $t_0$. The removed part has small mean square in $\rho_u$, because the second moment there is bounded and the blur is Gaussian. Hence, for fixed $\varepsilon$,
$$\sup_{f}\|(F-F^\circ)\sqrt{\rho_u}\|_2\to0,$$
and patch trace norms may be computed with $F^\circ,G^\circ$.

(c) *The patches cost little.* $T$ is a self-adjoint contraction in the trace $L^2$ norm, so
$$(\tau_j|F-TF|)^2\le2(\|F\|_2^2-\langle F,TF\rangle)=\int\|[F,\sqrt{\rho_u}]\|_2^2\,du .$$
By (b) replace $F$ by $F^\circ$, a function with Lipschitz constant at most one of $r\hat q+$ constant, where $\hat q$ is a unit quadrature and $r\le(\sqrt\eta c)^{-1}$. In the $\hat q$ representation the kernel of the commutator is $(F(x)-F(y))\sqrt{\rho}(x,y)$. So its square norm is at most $r^2\|[\hat q,\sqrt\rho]\|_2^2\le r^2\varepsilon$ for $\varepsilon\le1$. Therefore $S_n$ rises by at most $O(r\sqrt\varepsilon)+o(1)$ above the patch average.

(d) *Averaging.* The vector $(j/\sqrt n)u$ tends in law to $N(0,I/4)$, by the block formula in BLIND.md and Riemann sums in $j$. The operators $X^\circ,Z^\circ$ are the centres $(ju_x/s,ju_z/s)$ plus linear forms with coefficients continuous in $(j/\sqrt n)u$ and independent of $n$. Divide the plane of centres into squares of side $R$. A square is macroscopically small, so all coefficients except $k$ are constant on it up to $o(1)$, and $k$ has conditional law tending to $N(0,1/(4c^4))$. Split $k$ into short bins and freeze it at any point of each bin. By the estimate in (b) this changes patch norms by a uniformly small amount. Replace $f,g$ by the $R$-periodic extensions $f_W,g_W$ of their restrictions to the square. This matters only for centres within $\Lambda$ of the edge, a fraction $O(\Lambda/R)$. Only now use $\|\sqrt\rho A\sqrt\rho\|_1\le\operatorname{Tr}\rho|A|$. The average over centres in the square of $\operatorname{Tr}\rho|F^\circ\pm G^\circ|$ is exactly $\tau_k|F\pm G|$, since translation over a full period leaves just the zero frequency. Choose in each bin the $k$ that makes $S_k(f_W,g_W)$ no larger than its bin average. The result is at most $\mathbb E_kS_k(f_W,g_W)+$ error $\le S_*(c)+$ error. Send $n\to\infty$, then $R,\Lambda,M\to\infty$, the bin width to zero, then $\varepsilon\to0$, then $\eta\to0$. ∎

For axes $a_n,b_n$ varying with $n$ pass to a convergent subsequence. If the limiting angle is not $0$ or $\pi$ the proof applies. Otherwise the two local operators commute in the limit, each patch contributes at most $2+o(1)$, and there is no violation.

## Theorem 2: a finite critical constant. PROVED

*For $c\ge0.67$ and all periodic $f,g$, $\ \mathbb E_kS_k(f,g)\le2$. With the integrals (6) evaluated numerically this holds for $c\ge0.62$. Hence for $s\ge0.62\,n^{1/4}$ every limiting two-setting violation is zero.*

The idea is that both the loss in ordinary sectors and the gain in rare ones are controlled by the same product, one factor for each of Alice's rules. The rare sectors then lose by their rarity. Write $P_v=\overline{1-|f_v|}$ and $Q_v=\overline{1-|g_v|}$. By Jensen both are nondecreasing in $v$.

**Step 1, loss.** For $|k|\le2$,
$$S_k\le2-2P_{1-|k|/2}\,Q_{1-|k|/2}.\tag{1}$$
The coherent-state measurement gives a point $(x,z)$ with uniform law and adds variance $|k|/2$ to each coordinate. Add independent noises of variance $v=1-|k|/2$. This reproduces both of Alice's readings. So Bob's value is at most the average of $2\max(|f_v(x)|,|g_v(z)|)$. Now use $\min(p,q)\ge pq$ for $p,q\in[0,1]$, and the fact that $x$ and $z$ are independent.

**Step 2, gain.** For any self-adjoint contractions $F,G$ in a finite trace,
$$\tau(|F+G|+|F-G|)\le\sqrt{4+2\,\tau|[F,G]|}\le2+\tfrac12\tau|[F,G]|.\tag{2}$$
Give Alice two ancilla qubits in state $|0\rangle$. Let $A=F\sigma_z+\sqrt{1-F^2}\sigma_x$ use the first and $B=G\sigma_z+\sqrt{1-G^2}\sigma_x$ the second. These are involutions with $\langle00|A|00\rangle=F$, $\langle00|B|00\rangle=G$ and $\langle00|[A,B]|00\rangle=[F,G]$. With Bob's involutions $B_0,B_1$, the CHSH operator satisfies $C^2=4-[A,B]\otimes[B_0,B_1]$. Take expectations and use $\langle C\rangle^2\le\langle C^2\rangle$ and $\|[B_0,B_1]\|\le2$.

**Step 3, the commutator factorises.** Split the unit blur as $1=a+b$. Then $F$ equals a constant plus $\int f_b'(s)\,\Phi((X-s)/\sqrt a)\,ds$ (subtract the value at $X=0$ to make it converge), with $\Phi$ the normal distribution function. The same holds for $G$. Unfold the periods. The trace per unit area of a trace-class operator is $2\pi|k|$ times its trace, so
$$\tau_k|[F,G]|\le a\,\mathcal N(|k|/a)\;\overline{|f_b'|}\;\overline{|g_b'|},\qquad \mathcal N(\kappa)=2\pi\kappa\,\|[\Phi(X),\Phi(Z)]\|_1\ \text{ when }[X,Z]=-i\kappa.\tag{3}$$

**Step 4, a pointwise bound.** For $v>b$
$$|f_b'(x)|\le D\,(1-|f_v(x)|),\qquad D^2=\frac{v}{e\,b^3(1/b-1/v)}.\tag{4}$$
Put $w=(1+f)/2$. Since $\int\gamma_b'=0$, $w_b'$ is an integral of $\gamma_b'$ against $w$, or minus one against $1-w$. The constant $D$ is the maximum of $|\gamma_b'|/\gamma_v$. So $|w_b'|\le D\min(w_v,1-w_v)$, and $1-|f_v|=2\min(w_v,1-w_v)$. The best choice is $v=2b$, where $D^2=4/(eb)$.

**Step 5, the trace norm.** In the $X$ representation $[\Phi(X),\Phi(Z)]$ has, up to phase, the kernel
$$\frac1{2\pi}\int_0^1\varphi\big((1-t)y+tx\big)\,e^{-(x-y)^2/2\kappa^2}\,dt .$$
Each $t$ gives a Gaussian kernel. Its singular values are geometric by Mehler's formula. With $\mu=\kappa^{-2}$ and $C_t=\mu-t(1-t)$ its trace norm is $2^{-1/2}\big(\sqrt{C_t^2+\mu}-|C_t|\big)^{-1/2}$. Hence
$$\mathcal N(\kappa)\le\bar{\mathcal N}(\kappa)=\frac{\kappa^2}{\sqrt2}\int_0^1\Big(\sqrt{C_t^2+\kappa^{-2}}+|C_t|\Big)^{1/2}dt .\tag{5}$$
For $\kappa\ge2$ we have $|C_t|\le1/4$, so $\bar{\mathcal N}(\kappa)\le0.64\,\kappa^2$.

**Step 6, balance.** Use (1) for $|k|\le2$ and (2)–(5) for $|k|>2$. Let $V=\overline{|f_b'|}\;\overline{|g_b'|}$. By (4), $P_vQ_v\ge V/D^2(b,v)$. Then $\mathbb E_kS_k\le2$ whenever
$$\tfrac a2\,\mathbb E\big[\bar{\mathcal N}(|k|/a);|k|>2\big]\le2\,\mathbb E\big[D(b,v_k)^{-2};|k|\le2a\big],\qquad v_k=\min(1-|k|/2,\,2b).\tag{6}$$

*By hand.* Take $a=0.7$, $b=0.3$, $v=0.6$, $c=0.67$, so $k$ has standard deviation $1.114$. After multiplying by $D^2=4/(0.3e)=4.905$ the left side is at most $2.243\,\mathbb E[k^2;|k|>2]\le1.00$. The right side is at least $2\Pr(|k|\le0.8)\ge1.05$. *By computer.* With $a=0.66$ inequality (6) holds down to $c=0.6183$. At $c=0.62$ the ratio of the two sides is $0.974$. Monotonicity in $c$ covers all larger values. ∎

This bound is not sharp. In a single corner the true $S_k-2$ stays negative until $k\approx5.49$, while Step 2 allows a gain from $k=2$.

## Theorem 3: one local model for all of Bob's measurements. PROVED

*Let $s_n\ge0.62\,n^{1/4}$ and fix any two-valued rules $f_n,g_n$. There is one local model per $n$ whose joint laws are within $o(1)$ in total variation of the quantum ones, uniformly over both of Alice's settings and every finite collective measurement by Bob. It can be chosen so that the relative entropy also tends to zero uniformly.*

*Proof.* A deterministic strategy for Alice is a pair of signs. Its law $\rho$ has fixed single marginals, so it has just one free number $\pi=\rho(--)$. Take a Bob measurement $y$ with outcome probabilities $P_b$, and let $p_b,q_b$ be Alice's conditional probabilities of minus. A coupling of the two conditional laws with total $\pi$ exists exactly when
$$\pi\in I_y=\Big[\sum_bP_b\max(0,p_b+q_b-1),\ \sum_bP_b\min(p_b,q_b)\Big].$$
Given such couplings, Bob draws $b$ conditionally on Alice's shared pair of signs. This is a local model. So one local model for all $y$ exists exactly when the intervals $I_y$ share a point. By Helly's theorem on the line, with compact intervals, it is enough that they meet in pairs. The condition that the lower end of $I_y$ is at most the upper end of $I_{y'}$ is the CHSH bound for coarse-grained versions of $y$ and $y'$. If every CHSH value is at most $2+\delta_n$, the gap is at most $\delta_n/2$. Enlarging each interval by that amount gives a common point, and the couplings change by $O(\delta_n)$ in total variation.

For relative entropy mix this model with weight $\sqrt{\delta_n}$ of the product of the true marginals. Terms where the likelihood ratio is at most $1+\delta_n^{1/4}$ contribute at most $\delta_n^{1/4}$. The others have total probability $O(\delta_n^{1/4})$. There the ratio is at most $1/(\sqrt{\delta_n}P(a))$, and $m\log(1/P(a))\le m\log(1/m)$ for the part $m\le P(a)$ of the probability. So their contribution also vanishes. ∎

KNOWN: the exact finite statement behind this proof is Theorem 1 of S. Pironio, "All CHSH polytopes", [arXiv:1402.6914](https://arxiv.org/abs/1402.6914). It says CHSH is the only non-trivial facet when one side has two two-valued measurements.

This theorem fixes Alice's two rules. It does not give a local model for her full unbinned readings, nor for several rules per axis at once.

## Where violation is certain, and the best numerical witness

**PROVED (computed series), $c\le0.1$.** Use the cubic Bob observables of SPIN.md with $t=1.87\,n^{-1/4}$. With $w_k=8/(\pi^2k^2)$ on positive odd $k$ and $d=1.87c$, the same Fourier calculation gives
$$\liminf S_n\ge\frac14\Big(9\sum_kw_ke^{-d^2k^2/2}-\sum_{k,l}w_kw_le^{-d^2k^2/2}e^{-1.87^4k^2l^2/8}\Big).$$
At $c=0.1$ this is at least $2.0009$, tails included. Smaller $c$ is easier because Alice can add noise herself.

**NUMERICAL, up to $c=0.2909$.** Take $f,g$ square waves whose period is much longer than the noise. The violation per period is then a sum over isolated corners where both signs change. Define $G(k)$ as the integral of $S_k-2$ over phase space around one corner, in noise units.

| $k$ | 0 | 2 | 5 | 10 | 20 |
|---|---:|---:|---:|---:|---:|
| $G(k)$ | $-8$ | $-6.749$ | $-1.215$ | $13.87$ | $55.80$ |

The entry at zero is exact. Two methods agree to about three decimals at $k=2,5,10$: a finite rotation algebra, and an oscillator number basis with no periodic images. $\mathbb E_kG(k)$ changes sign at $c=0.2909$. Below that value long periods give a limiting violation, of size about $4\,\mathbb E G/L^2$ at period $L$. Typical limiting values from the periods tried are $2.270$ at $c=0.1$, $2.168$ at $0.15$, $2.080$ at $0.2$ and $2.024$ at $0.25$.

Exact spin calculations at finite $n$ are consistent with this. At $c=0.2$, period 20, they give $2.089$ for both $n=1000$ and $5000$, and $2.0876$ at $n=160000$, against a limit of $2.085$. Convergence is slow here, slower than we expected, and we have not explained the rate. At $c=0.3$ they give $1.984$ against $1.984$.

**Why we conjecture $c_*=0.2909$.** Alternating improvement of both rules from 25 random starts found no positive value at $c=0.3$. At $c=0.25$, from 15 random starts, every violating pattern was a set of separated corners. Shorter periods, unequal periods and unequal duty cycles all had lower thresholds. None of this is a proof. The rigorous interval is $0.1\le c_*\le0.62$.

## Incompatibility survives at every $c$. PROVED

Suppose the two noisy readings in sector $k$ had a joint measurement. Average it over phase-space translations. It becomes covariant with the same marginals. A covariant measurement is a displaced copy of one density operator $\rho_0$, and its two added noises have the $X$ and $Z$ laws of $\rho_0$. So $1=\operatorname{var}X\operatorname{var}Z\ge k^2/4$. Hence for $|k|>2$ the readings are not jointly measurable. These sectors have $|h|>2c^2$ and probability $\operatorname{erfc}(2\sqrt2c^2)$, which is positive for every $c$ and of order $e^{-8c^4}$ up to a power. A parent measurement for the whole limit model would give one in almost every sector. So if Bob's device is trusted, two unbinned settings can still in principle show steering at any $c$. The rarity $e^{-8c^4}$ in BLIND.md is the right scale for incompatibility. Theorem 2 shows it is not the right scale for CHSH.

## More settings

**What is established.** For $m$ binned settings with $d$ outcomes each, the law of Alice's strategy strings lives in dimension $D=d^m-1-m(d-1)$. Each Bob measurement allows a compact convex set of such laws. By Helly's theorem a single local model for all Bob measurements exists exactly when one exists for every $D+1$ of them. So for each $(m,d)$ the question is finite. For $m=d=2$ this is the proof above.

**What the numerics say.** We took three axes with a triple crossing, four axes, and two rules on one axis. We optimised over all Bell inequalities built from Bob's two-outcome tests with small integer weights. The optimum was the CHSH pair every time. At $c=0.30$ no such inequality was violated, and at $c=0.28$ CHSH was. This does not cover Bob measurements with many outcomes or large $m$.

**What fails in the simplest proof.** The gain bound (2) is linear in a commutator, and that is what matches the product form of the loss. We do not have the analogous bound for three settings or three outcomes. Bounding one Bob measurement at a time, instead of a CHSH pair, needs the negative part of $FG+GF$ in terms of $\|[F,G]\|_1$. For general operators that kind of comparison can lose a logarithm. So $c_*(m)<\infty$ is a CONJECTURE for $m\ge3$.

**Unboundedly many settings.** The expected argument was that a rare sector of weight $\epsilon$ can be hidden only from about $1/\epsilon$ settings. That is not a general fact about Bell tests. N. Gisin and B. Gisin, [quant-ph/9905018](https://arxiv.org/abs/quant-ph/9905018), give an exact local model for the singlet, for spin measurements along all directions, when one side always fires and the other fires half the time. A flagged sector of weight one half is hidden there from infinitely many settings. Here is a heuristic in the same direction. Alice's blur hides interference over distances much larger than $k$, so sector $k$ behaves like a system of effective dimension of order $k$. A flagged event for such a system can be imitated at a rate exponentially small in $k$. The sector itself has weight about $e^{-2c^4k^2}$, which is smaller at large $k$. This suggests a finite critical constant even with unlimited settings. It is not a proof: the tails and the exact matching are not controlled. We found no evidence for a violation at every $c$.

## What could be wrong

- Theorem 1 is the longest argument and has had no independent check. Its weakest step is (d), where the sector label is frozen before the absolute value is taken.
- The value $0.62$ relies on ordinary double-precision quadrature of smooth one-dimensional integrals. The value $0.67$ needs just a calculator.
- The value $0.2909$ is a numerical lower estimate for $c_*$, with no rigorous error bound.

## What remains open

- Is $c_*=0.2909$? One route is a bound that keeps the loss as well as the gain in sectors with $2<k<5.5$.
- Is $c_*(m)$ finite for three binned settings, and does it grow with $m$?
- Is there a complete local model for two unbinned axes at large $c$? Alice's Gaussian tails are the obstacle we met.
- With unlimited settings, is there a finite critical constant or a violation at every $c$?
