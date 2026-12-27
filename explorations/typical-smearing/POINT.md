# A Gaussian fluctuation inside a growing point response

D51 · 27 December 2026 · Working proof

This is the part of the argument that distinguishes a typical fluctuation from a second moment carried by very rare samples. We work in units of the smearing length. A source and an observation point are inserted at fixed positions in an otherwise ordinary Poisson process. We prove a limit averaged over a region of possible displacements. That averaging will be supplied by the random positions of the switches in the detector argument.

## 1. Statement

Let $L=\epsilon^{-1/2}\to\infty$, $l=\log L$, $\delta=l^{-2}$, and let $N$ have intensity $\epsilon^{-1}d^4z$. Write $\widetilde N$ for its compensated measure. Use the exact six-layer weights and causal regular kernel $r$ of [D49](../smearing-limit/MEAN.md). Write $F(y)$ for the raw point response from 0 to $y$, a sum of edge products with **both endpoints fixed**. Define

$$
 R(y)=e^{-\lambda y^0/L} r(y),\qquad
 a=R^2,\qquad
 \epsilon\int a=1-\delta,\qquad
 v=\sum_{j\ge1}\epsilon^{j-1}a^{*j}.
$$

The third condition specifies $\lambda=\lambda_L>0$. There is a unique choice for all large $L$, bounded above and away from zero. Indeed, at fixed $\lambda>0$, changing time to $t/L$ and spatial radius to squared proper time $s$ gives by dominated convergence

$$
 L^{-2}\int a\ \longrightarrow\
 2\pi\int_0^\infty u e^{-2\lambda u}\,du
 \int_0^\infty r(\sqrt s)^2\,ds .
$$

Use continuity and strict decrease in $\lambda$. In particular $\lambda_L$ tends to the positive solution obtained by setting the right hand side to one.

Fix positive constants $b<B$ and $C$. Consider a random, independently selected displacement $Y$ supported on

$$
 b L l^2\le Y^0\le B L l^2,\qquad |\mathbf Y|\le C L l,
$$

with Lebesgue density at most $L^{-4}l^{C_0}$ for some fixed $C_0$. Constants may be enlarged without changing the conclusions. Then

$$
 \frac{ e^{-\lambda Y^0/L} F(Y)}{\epsilon\sqrt{v(Y)-a(Y)}}\ \Longrightarrow\ {\cal N}(0,1).
 \tag{1}
$$

In particular, with probability tending to one,

$$
 |F(Y)|\ge \epsilon\,e^{\lambda Y^0/L} L^{-1} l^{-4}. \tag{2}
$$

These are uniform assertions over the indicated densities. We have not claimed pointwise convergence of the law at every deterministic displacement.

## 2. The comparison process and its size

Define the predictable field $H$ by the causal stochastic integral equation

$$
 H(y)=R(y)+\epsilon\int R(y-z)H(z)\,\widetilde N(dz). \tag{3}
$$

Use strict time order and the filtration of the process in lab time. Expanding the equation in iterated integrals gives the all-visited terms of the Poisson expansion of $e^{-\lambda y^0/L}F(y)/\epsilon$. Orthogonality gives $\mathbb E H^2=v$ and $\int v=(1-\delta)L^2/\delta$. This constructs (3) in mean square on all spacetime. Equivalently iterate the stochastic integral, which contracts the space-time mean-square norm by $\sqrt{1-\delta}$. On bounded time intervals all required local moments exist for fixed $L$. One can bound the absolute iteration by replacing the integrator with $\epsilon N+dz$, the kernel with a constant and the domain with the causal hull. Strict order lets each atom occur at most once, and the ordered continuous variables give the exponential series. The resulting bound is a deterministic constant times a constant to the power of the Poisson count.

The [count comparison](COUNTS.md) proves for some fixed $c_1$ that

$$
 \int\mathbb E\left|e^{-\lambda y^0/L}F(y)/\epsilon-H(y)\right|^2d^4y
 \le C l^{c_1}. \tag{4}
$$

The distinction between the two fields is important. The noise in (3) uses the same sample as the count weights. Discarding the changes of counts without (4) would replace the model.

We use two bounds on $v$. First, $\|v-a\|_2\le C l^2$. The convolution of two radial future profiles absolutely integrable in squared proper time is bounded by a constant times the product of their integrals, by the two-shell formula [D49 §3](../smearing-limit/PROOF.md). Keeping the exponential damping outside the convolution gives $\|a*a\|_2\le C L^2$. Sum the remaining factors in $L^1$ with ratio $1-\delta$.

Second, throughout the region of §1,

$$
 v(y)-a(y)\ge c L^{-2} l^{-4} . \tag{5}
$$

Here is a direct local limit argument for this lower bound. Give $U=z/L$ the law of a step with density $\epsilon a(z)/(1-\delta)$ in the $z$ coordinate. In the limit $U$ has the law $(u,u\omega)$, with $\omega$ uniform on the sphere and independent of $u$, whose density is proportional to $u e^{-2\lambda_\infty u}$. This follows by the same radial calculation used for $\lambda_L$. The moments through order three converge with uniformly bounded absolute third moments. The covariance limit is positive definite.

The characteristic functions $\phi_L(\xi)$ obey $|\phi_L(\xi)|\le C/(1+|\xi|)$ uniformly. For the spatial frequency integrate the sphere first. Its sinc bound removes the spatial radius from the radial Jacobian and yields $C/|\boldsymbol\xi|$. For the temporal frequency fix the direction and $s=z^2$. Change variables to $u=z^0/L$ and $d=(u^2-s/L^2)^{1/2}$. The integrand before time oscillation is proportional to $d e^{-2\lambda u}$ times the angular phase. For the temporal bound use the **spherical average** $d\,\operatorname{sinc}(|\boldsymbol\xi|d)$ whose derivative in $d$ has magnitude at most one, including zero frequency. Its damped total variation in $u$ is uniformly bounded, by integrating $e^{-2\lambda u}d'(u)$ by parts and using $d\le u$. Integrate in $s$ against $r(\sqrt s)^2$.

On compact annuli away from zero the limiting characteristic function has modulus strictly below one, since no nonconstant linear functional on the limiting support lies in one translate of a lattice. Convergence there is uniform by the moment bounds. Near zero the centred functions have Gaussian modulus bound $e^{-c|\xi|^2}$ by the covariance and third moments. Fourier inversion now gives convergence of the densities of the centred sums of $n$ steps divided by $\sqrt n$ to the limiting normal density, uniformly in position, as $L,n\to\infty$. Indeed use the Gaussian bound up to $c\sqrt n$, then change frequency back and use $n^2\theta^{n-6}\int|\phi_L|^6$ with $\theta<1$ on the rest.

Choose $n$ nearest to $y^0/(L\mathbb E U^0)$, so $n\asymp l^2$ and the centred, rescaled displacement stays in a fixed compact set. The term $\epsilon^{n-1}a^{*n}$ is at least $c\epsilon^{-1}(1-\delta)^n L^{-4}n^{-2}$, proving (5).

## 3. A truncation that loses vanishing probability

We need a concentration estimate for the conditional variance in (3). A purely global fourth-moment bound can lose the growth exponent. We instead truncate the integrand in a predictable manner.

Restrict attention to the future cone up to time $B L l^2$, enlarging $B$ if needed. With $M=L^{1/10}$ define

$$
 G(z)=H(z)\,\mathbf1_{\{|H(z)|\le M\}}
 \mathbf1_{\{\int_{u^0<z^0} H(u)^2\,du\le L^2 l^4\}},
 \qquad H'(y)=R(y)+\epsilon\int R(y-z)G(z)\,\widetilde N(dz).
$$

Take $G=0$ beyond the time horizon. The energy cutoff is exceeded with probability $O(l^{-2})$ by the integrated second moment. We show that, with probability tending to one, $G=H$ almost everywhere up to the horizon, including at the atoms. In particular the integrals in (3) and those with $G$ agree there.

For each deterministic $y$ the compensated integral defining $H'(y)$ has jumps bounded by $C\epsilon M$ and predictable quadratic variation bounded by $C\epsilon L^2 l^4=C l^4$. Its probability of exceeding $M/2$ in absolute value is at most $2\exp(-c M^2/l^4)$ for large $L$. Indeed the exponential supermartingale for jumps bounded by $d$ gives $\Pr\{|X|>u\}\le2\exp[-c\min(u^2/V,u/d)]$ when the bracket is at most $V$. To see the bound, for each sign use $e^{s x}-1-sx\le C s^2x^2$ for $|s x|\le1$ in the compensator of the exponential, and optimise over $0<s\le1/d$.

With probability tending to one **all** values of $H'$ on this region have magnitude at most $M/2$ up to an immaterial increase of the tail threshold by a constant. We give the uniformity argument next.

On the future cone the undamped radial function $r(s)$, now with $s$ denoting proper time, is uniformly Hölder continuous of exponent $1/2$. For $s\ge1$ use [D49 MEAN (1)](../smearing-limit/MEAN.md). There $m^2|w(m^2)|$ is integrable even after multiplication by $m^{1/2}$, and $J_1$ is bounded with bounded derivative by its angular integral. For $0\le s\le2$ use the local Volterra series in the rest frame. Scale all intermediate vertices by $s$ onto the unit diamond. The $j$-edge term includes $s^{4(j-1)}$ and $j$ smooth factors $f(s\tau_i)$ with $0\le\tau_i\le1$. Their differentiated integral is bounded by $j C^j/(j-1)!$ by time ordering, with the derivative of the scaling power included. Use the one-sided value at zero. The only possible jump in the causal extension is across the cone boundary.

Cover the truncated future cone by a lab mesh of spacing $L^{-40}$ with a polynomial number of nodes in $[-L^2,L^2]^4$. The preceding tail bound and a union bound control all mesh values by, say, $M/3$. For any node the possible changes of cone membership between it and a point in its mesh cell are contained in a strip $|(y-z)^0-|\mathbf y-\mathbf z||\le C L^{-40}$ of volume at most $C L^6 L^{-40}$ in this box, with $y$ the node. With probability tending to one each strip contains at most ten atoms. Indeed the number of nodes is $O(L^{168})$ and the Poisson means are $O(L^{-32})$. The whole box has at most $L^{11}$ atoms with probability tending to one. Away from these strips, the change in $R$ is $O((L^2 L^{-40})^{1/4})$ by the radial estimate and the change in the exponential. For the stochastic integral we must multiply this by at most $C M(L^{11}\epsilon+L^8)$. The strip itself costs $C M(10\epsilon+L^{-34})$. Both are $o(M)$. The deterministic source term is bounded even across its jump. Thus $\sup|H'|\le M/2$ on the event asserted, for large $L$.

For clarity, on the event that the energy cutoff was never reached and this uniform bound holds, compare $H-H'$ directly in (3). The difference on the right uses $H\mathbf1_{|H|>M}$, bounded by $2|H-H'|$ on that event. Iterating this causal inequality with integrator $2\sup|R|(\epsilon N+dz)$ on the bounded region gives zero. Indeed the fields have bounded versions there from the absolute iteration, and the ordered coefficients of this finite measure tend to zero by the factorial bound, excluding repeated atoms. This proves agreement without relying on a first hitting time for the continuum of outputs.

## 4. Concentration of the conditional variance

For fixed $y$ the bracket of (3) at its terminal time is

$$
 Q(y)=\epsilon(a*H^2)(y),\qquad \mathbb E Q(y)=v(y)-a(y).
$$

Put $M_0(y)=H(y)^2-a(y)-Q(y)$. Solving the deterministic convolution identity for $Q$ gives
$Q-(v-a)=\epsilon v*M_0$. All statements can first be made on the finite horizon. The geometric series is absolutely summable in mean by the integrated second moment.

For fixed output $x$ apply the square identity to the martingale in (3) as its integration time increases. With
$H_{<z}(x)=R(x)+\epsilon\int_{u^0<z^0} R(x-u)H(u)\,\widetilde N(du)$ this gives

$$
 M_0(x)=2\epsilon\int R(x-z)H_{<z}(x)H(z)\,\widetilde N(dz)
       +\epsilon^2\int a(x-z)H(z)^2\,\widetilde N(dz).
$$

Let $M_1$ denote the same two terms with just the **outer** $H(z)$ replaced by $G(z)$, including its square. On the high probability event of §3 these are equal to $M_0$ throughout the horizon. The following integrated bound suffices,

$$
 \mathbb E\|\epsilon v*M_1\|_2^2\le C L^{-4/5} l^{C_2}. \tag{6}
$$

We detail the estimates. Moving deterministic convolutions through the integrals is legitimate on bounded boxes by the absolute iteration bound. The same estimates pass to the limit by the isometry or by restriction and exhaustion. For the second term use $\int\mathbb E G^4\le M^2\int v$, $\|v*a\|_2\le \|a*a\|_2/\delta\le C L^2/\delta$. Its squared contribution is at most
$C\epsilon^5 M^2(\int v)\|v*a\|_2^2\le C L^{-4}M^2\delta^{-3}$.

For the first term apply the isometry, bound $G^2\le M^2$ and then expand the remaining partial field by (3) and use the isometry again. The resulting bound is

$$
 C\epsilon^3 M^2 (1+\epsilon\int v)\,\mathcal I,\qquad
 \mathcal I=\int d^4z\,\|v*(|R(\cdot-z)R(\cdot)|)\|_2^2 .
$$

Indeed the deterministic part of $H_{<z}$ gives the indicated integral. The stochastic part includes $\epsilon\int\mathbb E H(u)^2\,du$ after translating both output and $z$ by $u$ and relaxing $u^0<z^0$ in the squared norm.

Write $\Phi_f(d)=\int |f(x)f(x-d)|\,d^4x$. Expanding the square gives
$\mathcal I=\int\Phi_R(d)^2\Phi_v(d)\,d^4d$.
We have $\|\Phi_R\|_2=\||R|*|R|\|_2\le CL^2$ by Plancherel and the two-shell bound. Since $\|v-a\|_2\le C/\delta$ and $\|a\|_2\le CL$,

$$
 \Phi_v\le\Phi_a+C(L/\delta+1/\delta^2).
$$

On $|\mathbf d|\ge1$, $\Phi_a(d)\le CL$ by [the shell intersection bound (5)](COUNTS.md), which applies equally to $a$. On $|\mathbf d|<1$, use $\Phi_a\le CL^2$ and $\sup\Phi_R\le CL^2$, together with

$$
 \int_\mathbb R \Phi_R(d^0,\mathbf d)\,dd^0
 \le\int_{\mathbb R^3}\left(\int_{\mathbb R}|R(t,\mathbf x)|\,dt\right)^2d^3x
 \le CL .
$$

The first inequality is spatial Cauchy–Schwarz. For the second, changing $t$ to squared proper time bounds the inner integral by $C e^{-c|\mathbf x|/L}/(1+|\mathbf x|)$, using boundedness near the tip. Consequently $\mathcal I\le C L^5 l^{C_3}$. With $\epsilon=L^{-2}$ and $M=L^{1/10}$ this proves (6).

## 5. From the bracket to a typical reading

By (5), (6) and the density bound on $Y$, the bracket error divided by $v(Y)-a(Y)$ tends to zero in probability. Indeed its truncated squared expectation is bounded by $C L^{-4/5}$ times a fixed power of $l$ after multiplying by the density and the inverse squared variance. The exceptional event in §3 has probability tending to zero. The bracket with integrand $G$ instead of $H$ therefore also tends to one after normalisation.

Here is a direct terminal martingale argument. Condition on $Y$ as initial information, and integrate with $G$ in (3), dividing the stochastic part by $\sqrt{v(Y)-a(Y)}$. Each jump has absolute size at most $C L^{-1} M l^2=o(1)$. Stop at normalised bracket two. The bracket is continuous in integration time, so the probability of this stop tends to zero. For the stopped martingale $Z$ with bracket $B_0$, apply the jump formula to $\exp(iu Z+u^2 B_0/2)$ for fixed real $u$. In its compensator the linear and quadratic terms cancel. The remainder is bounded in absolute expectation by $C_u$ times the jump bound times $\mathbb E B_0$, which tends to zero as a product. Thus the terminal expectation of this exponential tends to one. Since $B_0\to1$ in probability and is bounded, the characteristic function of $Z$ tends to $e^{-u^2/2}$. Undo both truncations. The deterministic $R(Y)$ is negligible by exponential damping and (5).

Finally (4) and the density bound give a mean-square error at most $C L^{-2} l^{C_4}$ in the normalised comparison. This proves (1). The limiting Gaussian has no atom at zero, so the threshold in (2), which after normalisation is at most $C l^{-2}$, has vanishing small-interval probability. The proof also gives

$$
 \int\mathbb E|e^{-\lambda y^0/L} F(y)/\epsilon|^2d^4y\le C L^2 l^2. \tag{7}
$$

The random displacement range in §1 is intentional. A large integral alone would not have proved a statement in probability about a point drawn in that range.
