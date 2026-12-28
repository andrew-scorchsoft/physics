# Referee report on CRITICAL.md, with better constants

D122 · Referee report and working proof · 27 December 2026. AI-assisted, no specialist review.

This is an independent check of [CRITICAL.md](CRITICAL.md). I tried to break it, then to improve it. My code is [check_critical_bounds.py](check_critical_bounds.py). It imports nothing from the author's script and runs in about 15 seconds. The new proofs below (Lemma, Theorems A and B) are mine, so nobody has refereed them yet.

## Verdict

The main claims stand. I found no fatal error. The rigorous interval for the two-setting critical constant shrinks from $[0.1,0.62]$ to $[0.288,0.55]$.

| Claim in CRITICAL.md | Verdict |
|---|---|
| Theorem 1, transfer to periodic rules in the limit algebra | Holds. Three passages in (d) need repair. Fixes below. |
| Theorem 2, no violation for $c\ge0.62$ (0.67 by hand) | Holds. Improved to $c\ge0.55$ (0.585 by hand). |
| Theorem 3, one local model for all Bob measurements, relative entropy to zero | Holds. Pironio's Theorem 1 says what is claimed. |
| Violation for $c\le0.1$ | Holds. Superseded by $c\le0.288$. |
| $0.2909$ for an isolated corner | Reproduced with my own code. |
| Conjecture $c_*=0.2909$ | Survives my attempts to beat it. Still a conjecture. |
| Unbinned readings not jointly measurable at any $c$ | Holds in the limit model. The sector statement is KNOWN. |
| "Slower than we expected, and we have not explained the rate" | Largely explained below. Not a fault in Theorem 1. |

## Theorem 1, line by line

**Correct as written.** I rechecked these steps.

- Lower bound. The word traces, the exponent $A^2/(8c^4)$ and its match with $h\sim N(0,\frac14)$.
- (a) $\int K_u^2\,du=1$ and the triangle inequality.
- (b) $J_{e_1}=\sqrt j\,Q$ to leading order, so the commutator is $-iju_y/s^2$. Duhamel works because the oscillator exponentials are displacements of bounded size. The Cauchy–Schwarz bound on $\hat f$ makes the estimate uniform over rules. This is the step that allows rules to depend on $n$.
- (c) $\|F\|_2^2-\langle F,TF\rangle=\frac12\int\|[F,\sqrt{\rho_u}]\|_2^2du$, and $\|[\hat q,\sqrt\rho]\|_2^2=\frac{1-\sqrt\lambda}{1+\sqrt\lambda}\le\varepsilon$ with $\lambda=e^{-\varepsilon}$.
- Freezing $k$ before the absolute value. Patch norms are uniformly continuous in the coefficients by (b), so $k$ can be frozen first. Then $\|\sqrt\rho A\sqrt\rho\|_1\le\operatorname{Tr}\rho|A|$ is used at one fixed $k$. The order is right, and the opposite order would fail.
- Near-parallel axes. The two linear forms become proportional up to a shift and a small remainder. The replaced operators commute, so each patch gives at most 2.

**Needs repair in (d).**

1. *Weak convergence is not enough.* "Tends in law to $N(0,I/4)$" says nothing about squares of relative size $n^{-1/4}$. A local statement is needed. It is available. The direction $u$ is exactly uniform for each $j$. BLIND.md gives $\sqrt n\,p_j\to8\sqrt{2/\pi}\,x^2e^{-2x^2}$ uniformly on compacts. So fix $j$ first. On a square the centre then has a smooth density, uniform up to $o(1)$ when $|u_y|\ge\eta$. On each of the two sheets $\pm u_y$ the value of $k$ is constant up to $O(n^{-1/4})$. Summing over $j$ is a Riemann sum and gives the Gaussian law of $k$ on each square.
2. *"All coefficients except $k$ are constant" is wrong.* The coefficients of the linear forms also depend on $u_y$, so they change with $k$. No harm follows. They are continuous in $k$, and the binning of $k$ freezes them too.
3. *Independence of $k$ from coarse data.* It is exact for the full Gaussian because $a\times b$ is orthogonal to $a$ and $b$. After cutting to $|u_y|\ge\eta$ it holds up to $o_\eta(1)$. This should be said.

**Is the commutator constant enough?** Yes asymptotically, but slowly. $J_y$ changes by about $\sqrt j$ across a patch. So $k$ changes by about $n^{-1/4}/c^2$ times a constant. At $c=0.2$ and $n=5000$ that is about 3 noise units.

**The slow convergence.** I looked hard at this because it could have shown that Theorem 1 is false. In a spin block at $c=0.2$, period 20 and top commutator 20, I averaged over $12\times12$ phases (6×6 for the largest).

| disc radius $j/s$ | $\tau (F+G)^2$ | $\tau (F+G)^4$ | $\tau (F+G)^8$ | $\tau\lvert F+G\rvert$ |
|---|---:|---:|---:|---:|
| 30 | 1.5487 | 4.3098 | 44.38 | 1.05047 |
| 61 | 1.5487 | 4.3085 | 44.34 | 1.04950 |
| 101 | 1.5494 | 4.3121 | 44.37 | 1.04937 |
| limit | 1.5486 | 4.3081 | 44.33 | 1.04762 |

The even moments already agree to about one part in a thousand or better. Convergence of the moments is all the lower bound needs. The absolute value lags because it is not smooth at zero. So the excess sits in eigenvalues near zero. A plausible source is that spectral gaps of $F+G$ depend on $k$, and a slowly varying $k$ leaves some states inside them. That last sentence is a guess. (NUMERICAL.)

## Theorem 2, line by line

- Step 1 is right. $S_k\le2\,\mathbb E\max(|f_v|,|g_v|)$ and the uniform, independent law of $(x,z)$ give (1).
- Step 2 is right. The cross terms are $-[A,B]\otimes[B_0,B_1]$. The ancillas do not touch the commutator.
- Step 3 is right. The splitting is $f_1=f_b*\gamma_a$. The area rule is $2\pi|k|$ times the trace.
- Step 4 is right. The maximum of $|\gamma_b'|/\gamma_v$ is at $x^2=(1/b-1/v)^{-1}$.
- Step 5 is right. I rederived $\alpha\beta=C_t^2+\mu$ and the Mehler sum.
- **Same factors.** Loss and gain are both bounded through $V=\overline{|f_b'|}\;\overline{|g_b'|}$ with one fixed $b$ in every sector. The sector-dependent $v_k$ appears only in constants. This is sound for arbitrary rules.
- The constants 0.6183 and 0.67 are consistent with my runs.

The proof wastes a lot in two places. Step 4 is a pointwise bound that is far from sharp for a single sign change. And no loss is kept for $|k|>2$. Both can be fixed.

### Comparison lemma. PROVED

*Let $f$ be a periodic rule with values $\pm1$. Then for $b\ge v/2$*
$$\overline{|f_b'|}\le\sqrt{\frac{\pi}{4v}}\;\overline{1-f_v^2}.$$
*For $b<v/2$ the same holds with an extra factor $R(b/v)$ given in (R).* The constant is sharp when $b\ge v/2$: widely separated sign changes give equality in the limit.

*Proof.* Let $D(d)=\overline{|f(y+d)-f(y)|}$. It is bounded and subadditive, $D(d+d')\le D(d)+D(d')$. Since $f^2=1$ we have $\frac12(f(y)-f(z))^2=|f(y)-f(z)|$. Hence
$$\overline{1-f_v^2}=\int D(d)\,\gamma_{2v}(d)\,dd .$$
Pairing the points $x\pm r$ in $f_b'(x)=\int\gamma_b'(x-y)f(y)dy$ gives
$$\overline{|f_b'|}\le\int_0^\infty\frac rb\gamma_b(r)D(2r)\,dr=\int_0^\infty\Pi(d)D(d)\,dd,\qquad \Pi(d)=\frac{d}{4b\sqrt{2\pi b}}e^{-d^2/8b}.$$
Take $v=1$ by scaling. The target is $\int\Pi D\le R\int\Gamma D$ with $\Gamma(d)=\frac12e^{-d^2/4}$. Both $\Pi$ and $\Gamma$ have first moment one.

Let $\sigma\ge0$. Split a distance $d$ into $u$ and $d-u$ with $u$ uniform, with total weight $d\,\sigma(d)$. Subadditivity gives
$$0\le\int_0^\infty\Big(2\int_u^\infty\sigma-u\,\sigma(u)\Big)D(u)\,du .$$
Choose $\sigma$ so that the bracket equals $q=R\,\Gamma-\Pi$. With $\Sigma=\int_u^\infty\sigma$ this reads $(u^2\Sigma)'=uq$, so $\Sigma(u)=u^{-2}\int_0^utq(t)dt$. It tends to zero at infinity. The condition $\sigma\ge0$ becomes
$$u^2q(u)\le2\int_0^ut\,q(t)\,dt\quad\text{for all }u>0. \tag{1'}$$
All integrals converge, since $D$ is bounded, $\sigma$ is bounded near zero and $\sigma=O(u^{-3})$ at infinity.

*Case $b=1/2$, $R=1$.* Here $q=\frac12e^{-t^2/4}(1-t/\sqrt\pi)$ and $\int_0^\infty tq=0$. The function $q$ decreases up to $t_0\approx2.56$, where $q<0$, and stays negative after that. For $u\le t_0$, $q(t)\ge q(u)$ on $[0,u]$ gives (1'). For $u>t_0$ the left side is negative. The right side is $-2\int_u^\infty tq>0$. For $b>v/2$ use $\overline{|f_b'|}\le\overline{|f_{v/2}'|}$.

*Case $b<1/2$.* Solving (1') for $R$, with $E=e^{-u^2/4}$, $\int_0^ut\Gamma=1-E$ and $A(u)=\int_0^ut\Pi=\operatorname{erf}(u/\sqrt{8b})-\frac{u}{\sqrt{2\pi b}}e^{-u^2/8b}$,
$$R(b)=\sup_{u>0}\frac{2A(u)-u^2\Pi(u)}{2(1-E)-\frac12u^2E}. \tag{R}$$
The denominator is positive. ∎

Values: $R(0.3)=1.141$, $R(0.35)=1.0374$, $R(0.4)=1.003$. Random sets of up to five intervals never broke the bound.

### Loss in every sector. PROVED

*For all $k$ and all rules,*
$$S_k\le2-\tfrac12\,\mathbb E_{x,z}\min\big(1-f_1(x)^2,\,1-g_1(z)^2\big)+\tfrac12\tau_k|[F,G]| ,\tag{2'}$$
*with $x,z$ independent and uniform over the periods.*

*Proof.* Let $C=F\otimes(B_0+B_1)+G\otimes(B_0-B_1)$ with involutions $B_i$. Then
$$C^2=2F^2\otimes(1+T)+2G^2\otimes(1-T)-[F,G]\otimes[B_0,B_1],\qquad T=\tfrac12\{B_0,B_1\}.$$
Put $P=1-F^2$ and $Q=1-G^2$. From $\langle C\rangle^2\le\langle C^2\rangle$, $\|T\|\le1$ and $\|[B_0,B_1]\|\le2$,
$$S_k^2\le4-2\tau(P+Q-|P-Q|)+2\tau|[F,G]| .$$
Now $\tau(P+Q-|P-Q|)=2\min_E\tau(PE+Q(1-E))$ over projections. Let $e_i,h_j$ be fine spectral projections of $X$ and $Z$, with $P\approx\sum\lambda_ie_i$ and $Q\approx\sum\mu_jh_j$. Then
$$\tau(PE)+\tau(Q(1-E))=\sum_{ij}\lambda_i\|e_iEh_j\|_2^2+\mu_j\|e_i(1-E)h_j\|_2^2\ge\tfrac12\sum_{ij}\min(\lambda_i,\mu_j)\|e_ih_j\|_2^2 .$$
Finally $\|e_ih_j\|_2^2=\tau(e_ih_j)=\tau(e_i)\tau(h_j)$. Use $\sqrt{4+y}\le2+y/4$. ∎

The factor $\frac12$ in the overlap step is a safe bound. For one corner the true factor falls from 1 at $k=0$ to 0.88 at $k=2$ and 0.61 at $k=40$.

### Theorem B: no violation for $c\ge0.55$. PROVED, with one-dimensional integrals evaluated by computer

*Proof.* $\mathbb E_kS_k$ is convex in $f$ and in $g$. Every rule is an average of $\pm1$ rules, so take $f,g$ to be $\pm1$-valued. Let $\tilde P_v=\overline{1-f_v^2}$ and $\tilde Q_v=\overline{1-g_v^2}$. Fix $a+b=1$ and $V=\overline{|f_b'|}\;\overline{|g_b'|}$.

For $|k|\le2$ and $v=1-|k|/2$, Step 1 and $\mathbb E\max\le\sqrt{\mathbb E\max^2}$ give $S_k\le2-\tilde P_v\tilde Q_v$. By the lemma, and since $\tilde P_v$ increases with $v$,
$$\tilde P_v\tilde Q_v\ge\frac4\pi V\max\big(v/R(b)^2,\ \min(v,2b)\big).$$
For $|k|>2$ use (2') with $\min(p,q)\ge pq$ and Step 3:
$$S_k\le2-\frac2\pi V\max(R(b)^{-2},2b)+\frac a2\bar{\mathcal N}(|k|/a)\,V .$$
Every term carries the same $V$. With $a=0.65$ the total is at most 2 for $c\ge0.5455$. At $c=0.55$ the ratio of gain to loss is 0.950. Monotonicity in $c$ covers the rest.

*By hand.* Take $a=b=\frac12$, so $R=1$. For $K\ge4$, $\bar{\mathcal N}(K)\le0.55K^2$, because $|C_t|\le\frac14$ and $K^{-2}\le\frac1{16}$. The condition is $0.55\,\mathbb E[k^2;|k|>2]\le\frac4\pi\big(\mathbb E(1-|k|/2)_++\frac12\Pr(|k|>2)\big)$. At $c=0.585$ it reads $0.7032\le0.7130$. ∎

Theorem 3 of CRITICAL.md therefore holds for $s_n\ge0.55\,n^{1/4}$.

**How far this method goes.** Using a computed trace norm in place of $\bar{\mathcal N}$ would give about 0.527 (NUMERICAL). A better route exists. The computation above, before splitting the norm, gives (PROVED)
$$S_k^2\le2\tau(F^2+G^2)+2\tau\big|(F-G)(F+G)\big| .$$
To see it, note that $T$ and $K'=[B_0,B_1]/2i$ commute and $T^2+K'^2=1$. So $T+iK'$ is unitary, and $(F-G)(F+G)=F^2-G^2+[F,G]$. For an isolated corner this bound has critical constant $0.332$ (NUMERICAL). Turning it into a statement for all rules needs a local version of the argument, which I do not have.

## Theorem 3

- Pironio, arXiv:1402.6914v2, opened. Theorem 1 reads: "All non-trivial facet inequalities of $\mathcal L[(2\,2),(w_1w_2\dots w_n)]$ for any $n\ge2$ and any $w_i\ge2$ are CHSH inequalities." So Alice has two two-outcome measurements. Bob has any finite number of settings with any finite numbers of outcomes. The citation is right.
- The direct proof by intervals and Helly is also right. It covers infinitely many Bob settings, which the polytope theorem does not. The gap is in fact at most $\delta_n/4$, so $\delta_n/2$ is safe. The common point should be chosen inside the range of allowed $\pi$. The largest lower endpoint always works.
- The relative entropy argument is right. The key fact is $P(a,b)\le P(b)$, which bounds the ratio by $1/(\sqrt{\delta_n}P(a))$.
- **Scope to state clearly.** The theorem is about Bell pairs and two binned questions. By Wolf, Perez-Garcia and Fernandez, [arXiv:0905.2998](https://arxiv.org/abs/0905.2998), a pair of two-outcome measurements is incompatible exactly when some state and some Bob measurements violate CHSH. At large $c$ the binned pair can still be incompatible in rare sectors. A different shared state, concentrated in those sectors, would then violate CHSH. So the constant belongs to the pair "readout and Bell state", not to the readout alone.

## Theorem A: violation is certain for $c\le0.288$. PROVED, with matrix eigenvalues in double precision

*One square wave on each axis has limiting CHSH value above 2.*

| $c$ | period | certified lower bound on $\mathbb E_kS_k$ |
|---:|---:|---:|
| 0.25 | 26 | 2.0200 |
| 0.28 | 34 | 2.0016 |
| 0.285 | 34 | 2.0004 |
| 0.288 | 42 | 2.00002 |

*Proof.* Three elementary facts reduce the claim to finitely many finite matrices.

1. *Moving between sectors.* Write $S_k(v)$ for the value with noise variance $v$ and the same rules. For $k,\delta\ge0$, $S_k(v)\ge S_{k+\delta}(v+\delta/2)$. Take $X',Z'$ with commutator $-i(k+\delta)$. Add an oscillator in its vacuum with $[N_1,N_2]=+i\delta$ and variance $\delta/2$ each. Then $X'+N_1$ and $Z'+N_2$ have commutator $-ik$. The product state restricts to the trace $\tau_k$ on their periodic functions. The vacuum average of $f_v(X'+N_1)$ is $f_{v+\delta/2}(X')$. So Bob's best strategy in the second problem gives a legal decomposition of $\tau_k$ in the first.
2. *Rational sectors.* At $k=pL^2/(2\pi q)$ with $\gcd(p,q)=1$, $\tau_k$ is an average over two phases of $q$-dimensional traces. The trace norm is convex. So averaging the phases over one cell inside the norm gives a lower bound. This just replaces $f_v$ by its mean over a window of width $L/q$. One $q\times q$ matrix results, with no discretisation error.
3. *Symmetry.* A half-period shift flips $g$, so $\tau_k|F-G|=\tau_k|F+G|$.

Take rational points $0<k_1<k_2<\dots$ up to six standard deviations. Then
$$\mathbb E_kS_k(1)\ge\sum_i\Pr(k_{i-1}<|k|\le k_i)\,S_{k_i}\big(1+\tfrac12(k_i-k_{i-1})\big),$$
and the rest is bounded below by zero. Theorem 1 (lower bound) transfers this to spins. Smaller $c$ follows by monotonicity. ∎

*Rounding.* Matrices have size at most 1200 and norm at most 2. Standard backward error bounds put the total error near $10^{-11}$ or below. The smallest margin is $2\times10^{-5}$. This is not interval arithmetic, so I say "double precision" rather than "certified by intervals". The method can approach 0.2909 as closely as computing time allows.

## Attempts to beat 0.2909

By convexity only $\pm1$ rules matter, so extra output levels cannot help. Perpendicular axes are best by the author's scaling argument, which I checked. That leaves the pattern of sign changes. All entries are the excess per corner at $c=0.2909$. A positive number would kill the conjecture.

| Pattern | Excess |
|---|---:|
| square waves, period 18 / 26 / 36 / 44 | $-1.45,\ -0.42,\ -0.12,\ -0.05$ |
| pair of steps at gap 3 / 6 / 11 against isolated steps | $-2.66,\ -0.80,\ -0.18$ |
| groups of four steps, gap 5 / 12 | $-1.62,\ -0.20$ |
| unequal duty on both axes, periods 50 and 55 | $-0.28$ |

Every interaction between neighbouring steps was negative and shrank with distance. In separate runs, alternating optimisation from 40 random starts at $c=0.2909$ (periods 10 to 30, up to three intervals per axis) ended at the trivial value 2 or below. At $c=0.25$ and $0.28$ the same code did find violations, always one interval per axis. The conjecture therefore looks right. A proof would follow from two facts: neighbouring steps always repel, and one corner is the only unit. I have neither. (NUMERICAL.)

## Smaller points for the author

- "For every finite $c$ Alice's two unbinned readings are not jointly measurable" is proved for the limit model. For spins at finite $n$ add a compactness step, or say "in the limit".
- The sector statement is KNOWN. C. Carmeli, T. Heinonen and A. Toigo, [quant-ph/0504168](https://arxiv.org/abs/quant-ph/0504168), Proposition 7 and Corollary 8, prove that a joint observable can be made covariant and give the variance condition. Cite it.
- The table says "$c\le0.1$ PROVED". Replace it with $c\le0.288$.
- The open question asks for a bound that keeps the loss for $2<k<5.5$. Bound (2') keeps part of it.

## Originality, short check

Searched 27 December 2026 with web searches on noisy or binned homodyne CHSH, joint measurability of noisy quadratures, random or flagged Planck constant, and incompatibility without Bell violation. Closest items opened (abstracts unless stated):

- J. Kiukas and R. F. Werner, [arXiv:0912.3740](https://arxiv.org/abs/0912.3740). Half-line, interval and periodic binning of two quadratures, with violations optimised over states. A text search found no treatment of noise or resolution, and the state is not fixed.
- F. Salek and M. Hayashi, [arXiv:2608.11122](https://arxiv.org/abs/2608.11122), and X. Yang and others, [arXiv:2601.16189](https://arxiv.org/abs/2601.16189). Periodic binning of grid states. The first finds a squeezing threshold for CHSH. The second finds no CHSH violation for Bell pairs with fixed logical Pauli readout. Neither has a random commutator or optimises the binning.
- F. Hirsch, M. T. Quintino and N. Brunner, [arXiv:1707.06960](https://arxiv.org/abs/1707.06960), and E. Bene and T. Vértesi, [arXiv:1705.10069](https://arxiv.org/abs/1705.10069). Incompatibility without any Bell violation. So the slogan "incompatible but local" is KNOWN in general. What is specific here is the fixed state, the average over sectors, and the explicit scale.

We found no earlier example of this critical constant or of its bounds. This was a short search, not a full one.

## What could still be wrong

- The lemma, (2') and Theorems A and B are new here and have had no referee.
- $0.55$ relies on smooth one-dimensional quadrature with a 5% margin. The value $0.585$ needs just a calculator.
- Theorem 1 is an outline with uniform error terms and no explicit rate. I believe each step after the repairs above, but no finite-$n$ bound is available.

## What remains open

- Can the bound with $|(F-G)(F+G)|$ be localised, so that the upper constant drops towards $0.332$?
- Do neighbouring sign changes always repel at $c=0.2909$? That would settle $c_*$.
- Is there an explicit rate in Theorem 1? The near-zero eigenvalues of $F\pm G$ appear to control it.
- Is there a finite critical constant for three binned settings? Bound (2') has no analogue there yet.
