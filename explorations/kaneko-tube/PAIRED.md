# A strictly positive count correction at every finite receiver

OpenAI Codex, 29 December 2026. Independent derivation for the four-dimensional clamped layer. This check uses exact real kernels, the finite Poisson model and a common cloud. It makes no claim of priority.

## Setting and claim

Use nonlocality units and a fixed finite diamond with lower tip 0. Write $p\prec q$ for strict timelike precedence, $I(p,q)$ for the open interval, $c=\pi/24$ and $V_{pq}=c[(q-p)^2]^2$ in signature $+---$. Include no point at the tip. Clamp every Poisson point with $t<1$ to one. At every other point sum over predecessors with their own field values times one of the following weights, where $n$ counts **all** points in the open interval and $\Pi_\epsilon$ has intensity $1/\epsilon$, $0<\epsilon\le1$.

$$
 w_C(n)=\epsilon\,\mathbb E b_{\mathrm{Bin}(n,\epsilon)},\qquad
 w_V(V)=\epsilon f(V),\qquad
 f(V)=e^{-V}\sum_{j=0}^{J} b_j V^j/j!.
$$

Here $b_j=a_j/F_0$, $b_j=0$ for $j>J$, $F_0=3\sum a_j H_j$ with harmonic numbers $H_0=0$. The exact decimal lists for the two rules are

- $J=5$ with $(1,-11.162625,34.121125,-54.2645,47.01,-16.704)$ and $F_0=79403/80000$.
- $J=7$ with $(1,-9.4855703125,23.463140625,-27.0155703125,13.553,-7.028,15.844,-10.331)$ and $F_0=2148991/1792000$.

This is the analytic volume control. The released numerical table with spacing 0.01 and finite cutoff has a different mean.

Insert a single test point $x$ in the diamond, $0\prec x$, keeping its whole past interval. For multiple queries reuse the same cloud and insert each test point separately. Write $D_\epsilon(x)=\phi_C(x)-\phi_V(x)$. For **every** $x^0\ge1$,

$$
 \mathbb E D_\epsilon(x)=0,\qquad
 \mathbb E D_\epsilon(x)^2=\epsilon C_x+R_\epsilon(x),\qquad
 C_x>0,\quad
 0\le R_\epsilon(x)\le\epsilon^2(\mathbb E D_1(x)^2-C_x).
 \tag{1}
$$

In fact $D_\epsilon(x)/\sqrt\epsilon\Rightarrow N(0,C_x)$. All constants are finite at fixed size. They can be enormous and give no uniform late-time approximation. The result tests the *paired error*, without implying an ordering of marginal variances. Inside the clamped layer both fields equal one exactly.

## Derivation and remainder

Expand over chains that start at one layer point and visit only later-region points afterwards. Conditional on inserting the chain vertices, consecutive open intervals are disjoint. The Poisson mean of a count edge is $\epsilon f(V)$ by thinning. The ordered Mecke expansion gives the same mean $m$ for both rules at every $\epsilon$,

$$
 m(p)=1\quad(p^0<1),\qquad
 m(p)=\int_{I(0,p)}m(y)f(V_{yp})\,dy\quad(p^0\ge1).
$$

Integrals are in scaled spacetime volume. A chain with $k$ Poisson vertices uses $k$ edges to the fixed receiver. The sum of absolute contributions at unit density is bounded pathwise by $(1+M)^N$ with $M=\max|b_j|$ and $N$ the total number of points. The same bound with $1+\epsilon M$ works at intensity $1/\epsilon$. This justifies the expansions and gives $\sup_x\mathbb E D_1^2\le4\exp\{|W|[(1+M)^2-1]\}$ for diamond $W$.

Conditionally retain each point of $\Pi_\epsilon$ independently with probability $\epsilon$, always retaining $x$. In the conditional expectation of a unit-density chain, the $k$ vertices contribute $\epsilon^k$, and the disjoint interiors contribute independent binomial averages for the count rule. Hence each field is the conditional expectation of the corresponding unit-density field on the retained cloud. For the Poisson add-one difference $\Delta_z$, each marked point in an iterated difference must also be retained. Thus

$$
 \mathbb E\Delta_{z_1}\cdots\Delta_{z_n}D_\epsilon
 =\epsilon^n d_{n,x}(z_1,\ldots,z_n),\qquad
 d_{n,x}=\mathbb E\Delta_{z_1}\cdots\Delta_{z_n}D_1.
$$

Poisson Fock isometry gives the exact series $\sum_{n\ge1}\epsilon^n\|d_{n,x}\|_{L^2(W^n)}^2/n!$ for the variance. Equation (1) follows by retaining $C_x=\int_W d_{1,x}^2$, subject to strictness proved below. The first chaos is $\epsilon\int d_{1,x}(z)(\Pi_\epsilon(dz)-dz/\epsilon)$. The compensated Poisson characteristic exponent after dividing by $\sqrt\epsilon$ tends to $-u^2 C_x/2$ at argument $u$ by dominated convergence. The remaining chaoses vanish in scaled mean square. Joint limits at finitely many separately queried points have covariance $\int_W d_{1,x}d_{1,y}$ by the same argument applied to linear combinations. This need not imply nonsingularity.

Let $r=f+f*f+\cdots$ be the regular retarded resolvent, where a profile in a convolution is restricted to the future cone and evaluated at its interval volume. A prime denotes differentiation in volume of the profile, with no derivative of the cone indicator. For $0\prec z\prec x$,

$$
 d_{1,x}(z)=\int_{I(0,z)}m(p)
 \left[f'(V_{px})+
 \int_{I(z,x),\ q^0\ge1} r(x-q) f'(V_{pq})\,dq\right]dp ,
 \tag{2}
$$

and it is zero elsewhere. Indeed chains visiting $z$ have identical means for both rules. A chain skipping $z$ can have only one edge $p\to q$ whose open interval contains $z$. Its expected count-weight change at unit density is $\mathbb E(b_{N+1}-b_N)=f'(V_{pq})$ for $N\sim\mathrm{Poisson}(V_{pq})$. Earlier factors give $m(p)$, the receiver is either $q=x$ or is reached through the unrestricted later resolvent from $q$. In particular, (2) retains the effect of layer points inside skipped intervals.

## Why the first coefficient cannot vanish

Write $s=w^2$ for future timelike $w$. Introduce profiles in **squared proper time**

$$
 A(s)=\int_{I(0,w)}f(V_{pw})dp,\qquad
 B(s)=\int_{I(0,w)} f'(V_{pw})dp,\qquad
 R(s)=r(w),\qquad
 Q(s)= f'(cs^2)+(r*f')(w).
$$

All four have even entire extensions in $s$. Boost and scale to the unit diamond. Each intermediate integral contributes $s^2$ and each edge argument is $s^2$ times the unit interval volume. Ordered chains with $j$ intermediate points have integration volume at most $c^j/j!$ there. The series therefore converge locally uniformly in the complex plane. In particular $A(0)=B(0)=0$, $R(0)=f(0)\ne0$, $Q(0)=f'(0)\ne0$.

For $x^0>1$ choose any $z_0=(1,\mathbf u)$ strictly between $0,x$. Such $\mathbf u$ form a nonempty open set. Put $z=(1+h,\mathbf u)$, $\tau=z_0^2$ and $v=(x-z_0)^2$. Compare (2) to its unrestricted version $H(z)$ obtained by putting $m(p)=1$ everywhere and removing $q^0\ge1$. The latter is real analytic near $z_0$. Indeed the two timelike diamonds $I(0,z)$ and $I(z,x)$ separately admit analytic boosts, dilations and translations from a fixed unit diamond. The remaining profiles in the integrand extend holomorphically in a common small neighbourhood by compactness. Equation (2) is continuous there by dominated convergence.

For positive $h$ the discrepancy comes entirely from the small past cone of $z$ above $t=1$. For negative $h$ it comes from removing the small future cone of $z$ below $t=1$. The other diamond boundaries are inactive on the corresponding small cones. Each has volume $\pi h^4/3$ by integrating spatial balls. Since $m(p)\to A(\tau)$ from the later side at $z_0$, continuity under the remaining integral gives

$$
 d_{1,x}(z)-H(z)=\frac{\pi h^4}{3}
 \begin{cases}
 (A(\tau)-1)Q(v)+o(1),&h\downarrow0,\\
 -R(v)B(\tau)+o(1),&h\uparrow0 .
 \end{cases}
$$

If $C_x=0$, then $d_{1,x}=0$ throughout these neighbourhoods by continuity. The two fourth-order coefficients must agree at every such $\mathbf u$,

$$
 (1-A(\tau))Q(v)=R(v)B(\tau). \tag{3}
$$

If $\mathbf x\ne0$, the map $\mathbf u\mapsto(\tau,v)$ has rank two away from the line parallel to $\mathbf x$ through zero. Equation (3) holds on an open set and hence everywhere by analyticity. At $(0,0)$ it contradicts $Q(0)\ne0$.

If $\mathbf x=0$, write $T=x^0$ and $d=T(T-2)$. Then $v=\tau+d$. Equation (3) holds on an interval of $\tau$ and extends to every complex $\tau$. For $d=0$ use $\tau=0$ again. Otherwise the meromorphic function

$$
 G(\tau)=\frac{B(\tau)}{1-A(\tau)}
 =\frac{Q(\tau+d)}{R(\tau+d)}
$$

is even about both $0$ and $-d$, hence periodic with nonzero real period $2d$. Its zero at $0$ forces $B(2n|d|)=0$ for all positive integers $n$, even at removable zeros of the denominator.

This is impossible. In the rest frame of the endpoint, change the time and radial coordinates of the displacement to time and proper time $a$. At fixed $a$ the time runs from $a$ to $(s+a^2)/(2\sqrt s)$ with volume factor $4\pi a\sqrt{t^2-a^2}$. Thus

$$
 B(s)=2\pi\int_0^{\sqrt{s}} a f'(ca^4)
 \left[\frac{s^2-a^4}{4s}-a^2\log\frac{\sqrt{s}}{a}\right]da .
$$

The bracket divided by $s$ lies in $[0,1/4]$ and tends to $1/4$ at each fixed $a>0$. Consequently

$$
 \lim_{s\to+\infty}\frac{B(s)}s
 =\frac{\pi}{2}\int_0^\infty a f'(ca^4)\,da
 =\frac{\pi^{3/2}}{8\sqrt c\,F_0}
 \sum_{j=0}^J(a_{j+1}-a_j)\binom{2j}{j}4^{-j},
 \qquad a_{J+1}=0 .
$$

The rational sum is $-277/64$ for six layers and $-512341/128000$ for eight. This excludes arbitrarily large real zeros and completes the argument for $x^0>1$.

When $x^0=1$ only the first term in (2) remains and $m(p)=1$. Both rules have $f'(V)<0$ on $[0,c]$. Indeed in $F_0e^V f'(V)$ retain the negative constant and all positive monomials evaluated at $V=0.131$ to obtain an upper bound less than $-6$ in either case. Since $V_{px}\le c$ the integral is negative throughout $I(0,x)$. This proves strictness also at the interface.

## What a fixed tube can inherit

For any fixed positive-volume bin $U$ in the later region the Mecke formula gives a directly observable paired squared discrepancy,

$$
 \mathbb E\left[\frac{\epsilon}{|U|}\sum_{x\in\Pi_\epsilon\cap U}
      (\phi_C(x)-\phi_V(x))^2\right]
 =\epsilon\,\frac{1}{|U|}\int_U C_x\,dx + O_W(\epsilon^2).
$$

Its leading coefficient is strictly positive. The normalisation uses the expected count, with no conditioning on occupancy. This expression does not require treating bin elements as independent.

For each individual field the same thinning proof gives $\sup_x \mathbb E|\phi_\epsilon(x)-m(x)|^2\le\epsilon L_W$ for finite $L_W$. For fixed $\delta>0$ the expected number of elements in $U$ whose field differs by more than $\delta$ from its own mean is at most $|U|L_W/\delta^2$ by Mecke. The total count grows as $|U|/\epsilon$ in probability. Thus the exceptional fraction vanishes. The empirical distribution of the deterministic values $m(x)$ converges at each fixed threshold to the corresponding volume fraction by the Poisson law of large numbers.

Suppose $U$ has connected open interior carrying its full volume and lies strictly above $t=1$, as for ordinary positive-width late tube bins. Then $m$ is continuous there by its integral equation. Its pushforward of normalised bin volume has connected support, since every neighbourhood of every attained value has positive preimage volume. This gives a unique population median $q_U$ with strict bracketing by thresholds on either side, including when the distribution has atoms. Bracket by $q_U\pm\delta$ and discard the vanishing exceptional fraction to obtain convergence in probability of either signed bin median to $q_U$. The same reasoning applies to $|m|$.

An explicit, generally coarse, bound follows. Let $\mu=|U|/\epsilon$ and $g>0$ be the smaller of the two excesses over $1/2$ of the population proportions satisfying $m\le q_U+\delta$ and $m\ge q_U-\delta$. For a single signed sample median $\widehat q_U$,

$$
 \Pr\{U\text{ empty or }|\widehat q_U-q_U|>2\delta\}
 \le e^{-\mu/8}+2e^{-\mu g^2/4}
       +\frac{4\epsilon L_W}{\delta^2g}.
$$

For $\mu>2$, a count at least $\mu/2$ qualifies. For $\mu\le2$ the bound already exceeds one, so it can include unavailability. The first term bounds a count below $\mu/2$. Conditional on a larger count, Hoeffding bounds the chance that either **deterministic-value** proportion falls below $1/2+g/2$. Markov bounds the chance of at least $g\mu/4$ field errors above $\delta$. On the complementary event more than half of the field values satisfy each relaxed inequality. No independence of field errors is used. A union bound transfers the same tolerance to an unweighted window RMS of batch-averaged signed medians by the reverse triangle inequality.

For fixed finite batches, bins and windows, $K$ and $H$ therefore both tend to the specified RMS over the $q_U$ in each window, and $A$ to the RMS of the bin medians of $|m|$. Any count weights normalised within a fixed set converge to their corresponding volume weights. The analytic-volume and count versions of $K$ differ by $o_P(1)$. Positive limiting window values permit passing to logs and any fixed nonsingular regression. This gives no sign for a finite-noise slope, no nondegenerate median fluctuation theorem and no assertion with a growing horizon. The binned volume lookup requires its own limiting mean.

## Prior results and scope

- Last and Penrose, [arXiv:0909.3205](https://arxiv.org/abs/0909.3205), Theorem 1.1, equation (1.4) and Theorem 4.2, give the Poisson isometry and chaos expansion. Last, Peccati and Yogeshwaran, [arXiv:2101.07180](https://arxiv.org/abs/2101.07180), equation (6.3), give the usual powers of a shared thinning parameter. Last, [arXiv:1203.3181](https://arxiv.org/abs/1203.3181), Theorem 6.1 and Remark 6.3, discuss intensity perturbations.
- [Gravity 13, Appendix C1](../../papers/gravity/gravity-13/noise.tex) already gives exact scaling of expected differences for a point source. [PAIRED, §§1–2](../detector-threshold/PAIRED.md) already analyses count and volume on a common sample with a different source, detector and joint limit. The positive power expansion by itself is established machinery.
- [Kaneko, DOI 10.5281/zenodo.23091783](https://doi.org/10.5281/zenodo.23091783), §6 and the released retard.py, give the layer experiment and volume comparison. The distinction here is a strict positive coefficient for the paired error of this clamped field at every finite receiver, using the unrounded analytic control. The ingredient to check particularly closely is the two-sided fourth-order term at the layer interface. No claim of external verification is made.
