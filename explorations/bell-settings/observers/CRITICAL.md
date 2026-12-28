# Is there a finite critical constant for a noisy counter?

D122 · Working proof · 27 December 2026. AI-assisted, no specialist review. An independent referee agent has checked it. A second referee checked Theorem 1(d) and both bounds: [REVIEW-CRITICAL-2.md](REVIEW-CRITICAL-2.md). See Status.

This continues [SPIN.md](../counts/SPIN.md) and [BLIND.md](../counts/BLIND.md). Alice holds one half of each of $n$ Bell pairs. For a chosen axis $a$ she reads $J_a+N(0,s^2)$ once. Bob may measure all his halves together in any way. Put $s=c\,n^{1/4}$. Run [check_critical.py](check_critical.py) for the main numbers. The $n=160000$ run and the random-start searches were separate scratch runs and are not in that script.

## Status

The referee report is [REVIEW-CRITICAL.md](REVIEW-CRITICAL.md), with its own script [check_critical_bounds.py](check_critical_bounds.py).

- It found no fatal error. It asked for three repairs to Theorem 1(d). They are made below. The repaired text was checked by a second referee, who found one wrong sentence (in the averaging step (d)) and asked for one estimate to be written out.
- It gave better bounds on both sides. They are the referee's results, not ours. We reread the proofs and recomputed the numbers with separate code. They were then checked by a second referee.
- Theorem 2 as first written gave $0.62$, or $0.67$ by hand. It is correct and is kept below because it is simpler.
- The repaired Theorem 1(d) and both bounds were checked by a second, independent referee, [REVIEW-CRITICAL-2.md](REVIEW-CRITICAL-2.md), with independent code in [critical-code/review2/](critical-code/review2/) that imports nothing from our scripts. It found both bounds correct and Theorem 1(d) correct as an outline proof. The corrections made in response to that report have not been re-read by anyone. They are the sentence in (d) on what is constant on a square, the written-out continuity estimate for the patch norms, the clause on frame invariance, and the inequality added to the sector move.

Rigorous interval now: $0.288\le c_*\le0.55$, both ends PROVED with computer assistance; the statements for spins rest on Theorem 1, an outline proof. Both ends are computer-assisted proofs with bounded arithmetic error, checked by a second referee. The same method also certified $c_*\ge0.289$ (a 12-minute run), and $c_*\le0.547$ could be stated. $c_*\approx0.2909$ stays a CONJECTURE.

## Answer in brief

"Two-setting test" means this: Alice has two axes, and turns each reading into a two-valued answer by any rule, which may be random and may change with $n$.

| Statement | Status |
|---|---|
| For $c\ge0.55$ every two-setting CHSH value is at most $2+o(1)$, uniformly over all rules. By hand: $c\ge0.585$. | PROVED, computer-assisted: one-dimensional integrals bounded by proved one-sided Riemann sums, gain/loss $\le0.961$. The proof is the first referee's. Checked by us and by a second referee, whose code gives the one-sided sums. |
| The same for $c\ge0.62$, or $c\ge0.67$ by hand. | PROVED here, refereed |
| In those ranges one local model reproduces, up to $o(1)$, all of Bob's collective measurements at once for the chosen pair of rules. The relative-entropy evidence goes to zero. | PROVED, refereed |
| For $c\le0.288$ one square wave per axis has limiting CHSH above 2. Foundations 05 had $0.05$. | PROVED, computer-assisted with bounded floating-point error. The proof is the first referee's. Checked by us and by a second referee, whose code bounds every arithmetic error and also certifies $c\le0.289$. |
| For $c\le0.1$ a written-out test does so. | PROVED here, with a computed series, refereed |
| Square waves with long periods violate CHSH in the limit for every $c<0.2909$. | NUMERICAL, three codes |
| The two-setting critical constant is exactly this $c_*\approx0.2909$, set by a single sign corner. | CONJECTURE |
| In the limit model Alice's two unbinned readings are not jointly measurable at any finite $c$. | PROVED. The sector statement is KNOWN |
| There is a finite critical constant for each fixed number $m\ge3$ of binned settings. | CONJECTURE |
| With unboundedly many settings a violation survives at every $c$. | OPEN. The expected argument does not work, see below. |

So incompatibility never disappears at fixed $c$, but two-setting CHSH violation does. "Evidence disappears" here is about this restricted readout. It does not mean the pairs became classical.

That incompatible measurements can fail to give any Bell violation is KNOWN in general. See E. Bene and T. Vértesi, [arXiv:1705.10069](https://arxiv.org/abs/1705.10069), and F. Hirsch, M. T. Quintino and N. Brunner, [arXiv:1707.06960](https://arxiv.org/abs/1707.06960). Those results cover every shared state. Ours is about one fixed state, an average over sectors, and an explicit scale.

## The limit model

Use Alice's noise as the unit of length: $X=J_x/s$, $Z=J_z/s$. In the limit
$$[X,Z]=-ik,\qquad k=h/c^2,\qquad h\sim N(0,\tfrac14),\qquad k\sim N\big(0,\tfrac1{4c^4}\big).$$
The number $k$ is central. Bob can learn it. It is independent of Alice's coarse position, so she cannot.

For $v>0$ let $\gamma_v$ be the centred Gaussian density of variance $v$, and $f_v=f*\gamma_v$. For periodic measurable $f,g:\mathbb R\to[-1,1]$ let $\tau_k$ be the trace on the algebra of periodic functions of $X$ and $Z$, so $\tau_k(a(X)b(Z))=\bar a\,\bar b$ with bars for averages over a period. Put $F=f_1(X)$, $G=g_1(Z)$ and
$$S_k(f,g)=\tau_k(|F+G|+|F-G|),\qquad S_*(c)=\sup_{f,g}\mathbb E_k S_k(f,g).$$
For fixed $f,g$, $S_k$ is Bob's best CHSH value in sector $k$.

**Perpendicular axes are the best case.** For axes at angle $\theta$ the commutator is $k=(a\times b)\cdot J/s^2$, of standard deviation $\sin\theta/(2c^2)$. This is the perpendicular problem at the larger constant $c/\sqrt{\sin\theta}$. Also $S_*$ is nonincreasing in $c$, because extra Gaussian noise is a processing of the answer.

### Theorem 1 (transfer). PROVED in outline (no rate in $n$)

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

(d) *Averaging.* Convergence in law is not enough here, because the squares below have relative size $n^{-1/4}$. We need local densities. For each $j$ the direction $u$ is exactly uniform on the sphere. The block weights satisfy $\sqrt n\,p_j\to8\sqrt{2/\pi}\,x^2e^{-2x^2}$ uniformly on compact sets of $x=j/\sqrt n$, by BLIND.md.

Fix $j$ first. Divide the plane of centres $(ju_x/s,ju_z/s)$ into squares of side $R$. Where $|u_y|\ge\eta$ each of the two sheets $\pm u_y$ has a smooth density of centres, constant on a square up to a factor $1+o(1)$. On one sheet over one square, $k=ju_y/s^2$ varies by only $O(Rn^{-1/4})$. Now sum over $j$. This is a Riemann sum with a smooth density. It gives, on each square at coarse position $(L_x,L_z)$, a conditional law of $k$ that converges uniformly over squares in compact sets.

For the full Gaussian vector $(L_x,L_y,L_z)$ that conditional law is exactly $N(0,1/(4c^4))$, because $a\times b$ is orthogonal to $a$ and $b$. We have cut to $x\in[\eta,1/\eta]$ and $|u_y|\ge\eta$. After the cuts independence and the normal law hold only approximately. The total variation error, averaged over squares, is $o_\eta(1)$. Since $0\le S_k\le2\sqrt2$, this costs $o_\eta(1)$ in the CHSH value.

The operators $X^\circ,Z^\circ$ are the centres plus linear forms in $(Q,P)$. The coefficients of these forms are continuous functions of $(j/\sqrt n)u$ and do not depend on $n$ otherwise. They need a frame $(e_1,e_2)$ on the sphere, and no continuous global frame exists. This does not matter: $\rho_u$ is invariant under rotations of $(Q,P)$, so the patch norms do not depend on the frame. On a square the direction $u$ and $j/\sqrt n$ change by $O(Rn^{-1/4})$ on each sheet, so the coefficients depend, up to $o(1)$, only on $L_y$, that is on $k$. ($L_x$ and $L_z$ themselves range over the whole square, and the centre-average below uses that range.) Split $k$ into short bins. In each bin freeze $k$ *and* all the coefficients of the linear forms, at any one point of the bin. The patch norms are uniformly continuous in these coefficients, so this costs a uniformly small amount. Here is the estimate. Write $X_\alpha=\alpha\cdot\hat R$ for the linear form with coefficients $\alpha$, where $\hat R=(Q,P)$; the common centre $x_0$ only adds a phase $e^{itx_0}$ below. By Cauchy–Schwarz with $\|\sqrt\rho\|_2=1$, a change of patch norm is at most $\|(f_1(X_\alpha)-f_1(X_{\alpha'}))\sqrt\rho\|_2$ plus the same for $g$. Write $f_1(X)=\int\hat f(t)e^{-t^2/2}e^{itX}dt$ for the windowed rule. For displacements
$$\|(e^{it\alpha\cdot\hat R}-e^{it\alpha'\cdot\hat R})\sqrt\rho\|_2\le|t|\,|\alpha-\alpha'|\,\|\hat R\sqrt\rho\|_2+\tfrac12t^2|\alpha\times(\alpha-\alpha')| ,$$
and $\|\hat R\sqrt\rho\|_2=O(\varepsilon^{-1/2})$. The factor $e^{-t^2/2}$ and $\int|\hat f(t)|e^{-t^2/2}dt\le C\sqrt\Lambda$ from (b) make this uniform over rules at fixed $\varepsilon$ and $\Lambda$, which is the order of limits used below. This is done before any absolute value is taken inside the trace. The opposite order would fail, because $\operatorname{Tr}\rho|A|$ has no such uniform continuity.

Replace $f,g$ by the $R$-periodic extensions $f_W,g_W$ of their restrictions to the square. This matters only for centres within $\Lambda$ of the edge, a fraction $O(\Lambda/R)$. Only now use $\|\sqrt\rho A\sqrt\rho\|_1\le\operatorname{Tr}\rho|A|$. At frozen $k$ and frozen coefficients, the average over centres in the square of $\operatorname{Tr}\rho|F^\circ\pm G^\circ|$ is exactly $\tau_k|F\pm G|$, since translation over a full period leaves just the zero frequency. Choose in each bin the $k$ that makes $S_k(f_W,g_W)$ no larger than its bin average. The result is at most $\mathbb E_kS_k(f_W,g_W)+$ error $\le S_*(c)+$ error. Send $n\to\infty$, then $R,\Lambda,M\to\infty$, the bin width to zero, then $\varepsilon\to0$, then $\eta\to0$. ∎

For axes $a_n,b_n$ varying with $n$ pass to a convergent subsequence. If the limiting angle is not $0$ or $\pi$ the proof applies. Otherwise the two local operators commute in the limit, each patch contributes at most $2+o(1)$, and there is no violation.

## Theorem 2: a finite critical constant. PROVED

This is the first, simpler proof. The referee's sharper version follows it.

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

### The referee's sharper bound: $c\ge0.55$

Status: PROVED by the first referee, computer-assisted. Checked by a second referee ([REVIEW-CRITICAL-2.md](REVIEW-CRITICAL-2.md), section 3). Its [certify_upper.py](critical-code/review2/certify_upper.py) replaces each one-dimensional integral by a Riemann sum whose direction is proved, and gives a gain/loss ratio of at most $0.961$ at $c=0.55$. At $c=0.5465$ the ratio is at most $0.991$, so $c_*\le0.547$ could also be stated. Full proofs are in [REVIEW-CRITICAL.md](REVIEW-CRITICAL.md). By convexity it is enough to take rules with values $\pm1$. Three changes are made.

1. *Step 4 is replaced by an averaged bound.* For $b\ge v/2$, $\ \overline{|f_b'|}\le\sqrt{\pi/4v}\;\overline{1-f_v^2}$. For smaller $b$ there is an explicit extra factor $R(b/v)$. The proof uses subadditivity of $\overline{|f(y+d)-f(y)|}$ in $d$. Isolated sign changes give equality.
2. *Loss is kept in every sector.* $S_k\le2-\frac12\overline{\min(1-f_1^2,1-g_1^2)}+\frac12\tau_k|[F,G]|$, where the bar averages $x$ and $z$ independently.
3. *Balance.* With $a=0.65$ gain equals loss at $c=0.5455$. At $c=0.55$ the ratio is $0.950$. By hand with $a=b=\frac12$ and $c=0.585$ the two sides are $0.703<0.713$.

**Our check.** We followed each line of the lemma, of the sector bound and of the balance, and found no error. One step is used there without comment: the constant for general $v\le1$ is taken at $R(b)$ instead of $R(b/v)$. It is justified, because $\overline{|f_b'|}\le\overline{|f_{bv}'|}$ and the lemma at $(bv,v)$ has factor $R(b)$. With our own code we reproduced $R(0.3)=1.141$, $R(0.35)=1.037$, the ratios at $0.5455$ and $0.55$, and the hand values. On 60 random rules the lemma held up to $10^{-5}$ discretisation error, and on 25 random pairs the sector bound held. Our verdict: correct. A second referee also checked every step, including the use of $R(b)$.

Neither bound is sharp. In a single corner the true $S_k-2$ stays negative until $k\approx5.49$, while Step 2 allows a gain from $k=2$. The referee has a stronger sector inequality whose single-corner constant is $0.332$ (NUMERICAL), but no version for all rules.

## Theorem 3: one local model for all of Bob's measurements. PROVED

*Let $s_n\ge0.62\,n^{1/4}$, or $0.55\,n^{1/4}$ with the referee's bound, and fix any two-valued rules $f_n,g_n$. There is one local model per $n$ whose joint laws are within $o(1)$ in total variation of the quantum ones, uniformly over both of Alice's settings and every finite collective measurement by Bob. It can be chosen so that the relative entropy also tends to zero uniformly.*

*Proof.* A deterministic strategy for Alice is a pair of signs. Its law $\rho$ has fixed single marginals, so it has just one free number $\pi=\rho(--)$. Take a Bob measurement $y$ with outcome probabilities $P_b$, and let $p_b,q_b$ be Alice's conditional probabilities of minus. A coupling of the two conditional laws with total $\pi$ exists exactly when
$$\pi\in I_y=\Big[\sum_bP_b\max(0,p_b+q_b-1),\ \sum_bP_b\min(p_b,q_b)\Big].$$
Given such couplings, Bob draws $b$ conditionally on Alice's shared pair of signs. This is a local model. So one local model for all $y$ exists exactly when the intervals $I_y$ share a point. By Helly's theorem on the line, with compact intervals, it is enough that they meet in pairs. The condition that the lower end of $I_y$ is at most the upper end of $I_{y'}$ is the CHSH bound for coarse-grained versions of $y$ and $y'$. If every CHSH value is at most $2+\delta_n$, the gap is at most $\delta_n/2$. Enlarging each interval by that amount gives a common point, and the couplings change by $O(\delta_n)$ in total variation.

For relative entropy mix this model with weight $\sqrt{\delta_n}$ of the product of the true marginals. Terms where the likelihood ratio is at most $1+\delta_n^{1/4}$ contribute at most $\delta_n^{1/4}$. The others have total probability $O(\delta_n^{1/4})$. There the ratio is at most $1/(\sqrt{\delta_n}P(a))$, and $m\log(1/P(a))\le m\log(1/m)$ for the part $m\le P(a)$ of the probability. So their contribution also vanishes. ∎

KNOWN: the exact finite statement behind this proof is Theorem 1 of S. Pironio, "All CHSH polytopes", [arXiv:1402.6914](https://arxiv.org/abs/1402.6914). It says that all non-trivial facets are CHSH inequalities when one side has two two-valued measurements and the other has any finite number of settings with any finite numbers of outcomes. The interval argument above also covers infinitely many Bob settings at once, which a polytope theorem does not.

**The constant belongs to the readout and the Bell state together.** M. M. Wolf, D. Perez-Garcia and C. Fernandez, [arXiv:0905.2998](https://arxiv.org/abs/0905.2998), show that every incompatible pair can violate a Bell inequality for some state. At large $c$ Alice's binned pair may still be incompatible in rare sectors. A different shared state, concentrated in those sectors, would then violate CHSH.

This theorem fixes Alice's two rules. It does not give a local model for her full unbinned readings, nor for several rules per axis at once.

## Where violation is certain, and the best numerical witness

**PROVED, $c\le0.288$ (and $c\le0.289$). Computer-assisted with bounded floating-point error. Checked by a second referee.** One square wave per axis is enough. The proof is the first referee's, and it has two ideas. First, $S_k$ at noise variance $v$ is at least $S_{k+\delta}$ at variance $v+\delta/2$, by adding a vacuum oscillator with the opposite commutator. The product of $\tau_{k+\delta}$ and the vacuum restricts to the trace $\tau_k$ on the algebra of the new pair. The step that makes Bob's best strategy legal is this inequality: if a state restricts to a trace $\tau$ on Alice's von Neumann algebra, then $|\langle\psi|AB|\psi\rangle|\le\tau|A|$ for every $B$ with $\|B\|\le1$ that commutes with $A$. (Write $A=w|A|$, apply Cauchy–Schwarz to $\langle|A|^{1/2}w^*\psi,B|A|^{1/2}\psi\rangle$, and use $\tau(w|A|w^*)=\tau|A|$.) So finitely many sectors bound the whole average from below. Second, at rational sectors averaging over phases inside the trace norm gives one finite matrix and a lower bound with no discretisation error. The first referee's values, in double precision without error bounds, are $2.0016$ at $c=0.28$ (period 34), $2.0004$ at $0.285$ (period 34) and $2.00002$ at $0.288$ (period 42).

The certified values come from the second referee's [certify_lower.py](critical-code/review2/certify_lower.py), which bounds every floating-point error and computes cell means and Gaussian weights at 30 digits. All error terms together are below $10^{-9}$. At period 42 it gives $\mathbb E_kS_k\ge2.000113$ at $c=0.288$ with 1334 sectors (the default run, under two minutes), $\ge2.000249$ with 2157 sectors (`fine`), and $\ge2.000146$ at $c=0.289$ with 4532 sectors (`extra`, a 12-minute run). In a scratch run that referee repeated the computation in ball arithmetic (Arb, through python-flint), and the two codes agree to 11 digits; the per-sector ball-arithmetic routine is kept as [certify_lower_ball.py](critical-code/review2/certify_lower_ball.py) (it spot-checks single sectors; the full sector loop was run from scratch code). The true value at $0.288$ is about $2.00046$ (NUMERICAL, a different method: [estimate_true.py](critical-code/review2/estimate_true.py)).

**Our check.** We followed the proof and found no error. Our own code, with a different choice of sectors, gave $2.0003$ at $c=0.28$ and $2.00035$ at $0.285$, both at period 34, and $2.00034$ at $0.288$ with 2572 sectors. Those were double-precision scratch runs without error bounds. They are not in the repository and cannot be reproduced from it. Nothing depends on them now: use [certify_lower.py](critical-code/review2/certify_lower.py).

**PROVED (computed series), $c\le0.1$.** This is now superseded in range, but the test is explicit. Use the cubic Bob observables of SPIN.md with $t=1.87\,n^{-1/4}$. With $w_k=8/(\pi^2k^2)$ on positive odd $k$ and $d=1.87c$, the same Fourier calculation gives
$$\liminf S_n\ge\frac14\Big(9\sum_kw_ke^{-d^2k^2/2}-\sum_{k,l}w_kw_le^{-d^2k^2/2}e^{-1.87^4k^2l^2/8}\Big).$$
At $c=0.1$ this is at least $2.0009$, tails included. Smaller $c$ is easier because Alice can add noise herself.

**NUMERICAL, up to $c=0.2909$.** Take $f,g$ square waves whose period is much longer than the noise. The violation per period is then a sum over isolated corners where both signs change. Define $G(k)$ as the integral of $S_k-2$ over phase space around one corner, in noise units.

| $k$ | 0 | 2 | 5 | 10 | 20 |
|---|---:|---:|---:|---:|---:|
| $G(k)$ | $-8$ | $-6.749$ | $-1.215$ | $13.87$ | $55.80$ |

The entry at zero is exact. The referee's own code gives the same threshold. Two methods agree to about three decimals at $k=2,5,10$: a finite rotation algebra, and an oscillator number basis with no periodic images. $\mathbb E_kG(k)$ changes sign at $c=0.2909$. Below that value long periods give a limiting violation, of size about $4\,\mathbb E G/L^2$ at period $L$. Typical limiting values from the periods tried are $2.270$ at $c=0.1$, $2.168$ at $0.15$, $2.080$ at $0.2$ and $2.024$ at $0.25$.

Exact spin calculations at finite $n$ are consistent with this. At $c=0.2$, period 20, they give $2.089$ for both $n=1000$ and $5000$, and $2.0876$ at $n=160000$, against a limit of $2.085$. Convergence is slow. The referee finds that even moments of $F+G$ already agree well, and that the lag sits in eigenvalues near zero, where the absolute value is not smooth. The cause of that is still a guess. At $c=0.3$ they give $1.984$ against $1.984$.

**Why we conjecture $c_*=0.2909$.** Alternating improvement of both rules from 25 random starts found no positive value at $c=0.3$. At $c=0.25$, from 15 random starts, every violating pattern was a set of separated corners. Shorter periods, unequal periods and unequal duty cycles all had lower thresholds. The referee tried 40 more random starts at $c=0.2909$, and paired, grouped and unequal steps. Every interaction between neighbouring steps lowered the value. None of this is a proof. The rigorous interval is $0.288\le c_*\le0.55$.

## Incompatibility survives at every $c$. PROVED in the limit model

The statement for one sector is KNOWN. C. Carmeli, T. Heinonen and A. Toigo, "On the coexistence of position and momentum observables", [quant-ph/0504168](https://arxiv.org/abs/quant-ph/0504168), Proposition 7, show that if a position and a momentum observable have a joint observable then they have a covariant one. Their Corollary 8 says that the two noise laws must then come from one state, so the uncertainty relation is necessary. The short argument is repeated here. We have not written the compactness step that would carry it to spins at finite $n$.

Suppose the two noisy readings in sector $k$ had a joint measurement. Average it over phase-space translations. It becomes covariant with the same marginals. A covariant measurement is a displaced copy of one density operator $\rho_0$, and its two added noises have the $X$ and $Z$ laws of $\rho_0$. So $1=\operatorname{var}X\operatorname{var}Z\ge k^2/4$. Hence for $|k|>2$ the readings are not jointly measurable. These sectors have $|h|>2c^2$ and probability $\operatorname{erfc}(2\sqrt2c^2)$, which is positive for every $c$ and of order $e^{-8c^4}$ up to a power. A parent measurement for the whole limit model would give one in almost every sector. So if Bob's device is trusted, two unbinned settings can still in principle show steering at any $c$. The rarity $e^{-8c^4}$ in BLIND.md is the right scale for incompatibility. Theorem 2 shows it is not the right scale for CHSH.

## More settings

**What is established.** For $m$ binned settings with $d$ outcomes each, the law of Alice's strategy strings lives in dimension $D=d^m-1-m(d-1)$. Each Bob measurement allows a compact convex set of such laws. By Helly's theorem a single local model for all Bob measurements exists exactly when one exists for every $D+1$ of them. So for each $(m,d)$ the question is finite. For $m=d=2$ this is the proof above.

**What the numerics say.** We took three axes with a triple crossing, four axes, and two rules on one axis. We optimised over all Bell inequalities built from Bob's two-outcome tests with small integer weights. The optimum was the CHSH pair every time. At $c=0.30$ no such inequality was violated, and at $c=0.28$ CHSH was. This does not cover Bob measurements with many outcomes or large $m$.

**What fails in the simplest proof.** The gain bound (2) is linear in a commutator, and that is what matches the product form of the loss. We do not have the analogous bound for three settings or three outcomes. Bounding one Bob measurement at a time, instead of a CHSH pair, needs the negative part of $FG+GF$ in terms of $\|[F,G]\|_1$. For general operators that kind of comparison can lose a logarithm. So $c_*(m)<\infty$ is a CONJECTURE for $m\ge3$.

**Unboundedly many settings.** The expected argument was that a rare sector of weight $\epsilon$ can be hidden only from about $1/\epsilon$ settings. That is not a general fact about Bell tests. N. Gisin and B. Gisin, [quant-ph/9905018](https://arxiv.org/abs/quant-ph/9905018), give an exact local model for the singlet, for spin measurements along all directions, when one side always fires and the other fires half the time. A flagged sector of weight one half is hidden there from infinitely many settings. Here is a heuristic in the same direction. Alice's blur hides interference over distances much larger than $k$, so sector $k$ behaves like a system of effective dimension of order $k$. A flagged event for such a system can be imitated at a rate exponentially small in $k$. The sector itself has weight about $e^{-2c^4k^2}$, which is smaller at large $k$. This suggests a finite critical constant even with unlimited settings. It is not a proof: the tails and the exact matching are not controlled. We found no evidence for a violation at every $c$.

## What could be wrong

- Theorem 1 is the longest argument. The first referee accepted it subject to three repairs in (d), and a second referee checked the repaired text. It is an outline proof with no explicit rate in $n$. The statements for spins of both bounds rest on it; in the limit model they do not need it.
- The value $0.62$ relies on ordinary double-precision quadrature of smooth one-dimensional integrals. The value $0.55$ uses one-sided Riemann sums whose direction is proved. The values $0.585$ and $0.67$ need just a calculator.
- The value $0.2909$ is a numerical lower estimate for $c_*$, with no rigorous error bound.

## What remains open

- Is $c_*=0.2909$? It would follow if neighbouring sign changes always repel at that value and a corner is the only unit. Can the referee's $0.332$ inequality be made local?
- Is $c_*(m)$ finite for three binned settings, and does it grow with $m$?
- Is there a complete local model for two unbinned axes at large $c$? Alice's Gaussian tails are the obstacle we met.
- With unlimited settings, is there a finite critical constant or a violation at every $c$?
