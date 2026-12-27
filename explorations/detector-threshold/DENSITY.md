# A power of the density scale for a smooth geometry change

D78 · 27 December 2026 · Working proof

Keep the **nominal** weights, parameters and normalisation of [LOCAL](LOCAL.md). Consider a relative intensity change
$$
 u(x)=a g_0(x)/\sqrt\rho,\qquad U=|a|/(LT^2),\qquad
 |a|\le L^{1-\delta},\quad 0<\delta<1.
$$
Here $g_0$ is fixed and smooth on a neighbourhood of the whole causal hull, with a smooth compactly supported extension. This includes a transverse quadrupole there. We may change the extension anywhere outside the hull since it cannot affect the reading. Work in the logarithmic band and use the cube or any of the single or combined readings in LOCAL with its stated restrictions. Put $\mu,\sigma$ for the homogeneous mean and standard deviation and $\mu',\sigma'$ for the perturbed ones.

**Claim.** We can couple the actual readings $S,S'$ so that
$$
 |\mu'-\mu|\le C U T,\qquad
 \|(S'-\mu')-(S-\mu)\|_2
 \le L^{-1+o(1)}e^{\gamma X}(U L^2+\sqrt U).                   \tag{1}
$$
In particular $\sigma'/\sigma\to1$ and $(S'-\mu)/\sigma$ tends to the same standard normal with convergence of its first two moments. Indeed $\sigma=L^{-1+o(1)}e^{\gamma X}$, $UT\le L^{-1-\delta}$ eventually and $U L^2+\sqrt U\le L^{-\delta+o(1)}$. This includes every fixed multiple of $\sqrt{\log L}$ for the specified profile. It does not assert that $a$ of order $L$ moves the transition. The amplitude restriction arises from the norm estimates below.

## 1. Recompute the ordinary propagator

Use the boosted smearing coordinates of [REDUCTION](REDUCTION.md) for the cubes. For the quartic readings use the corresponding boost and duration D of [FLAT §1](FLAT.md) throughout, including in γ. The exponent δ is fixed. Write $m=1+u$ in these coordinates, extending the smooth perturbation as above, so $\|(T\partial)^\alpha u\|_\infty\le C_\alpha U$ for every fixed multi-index. Its Fourier $L^1$ norm has the same bound, also after these derivatives, by scaling. Write $K$ for the ordinary step, $P=(I-K)^{-1}=I+\mathcal R*$ and
$$
 K_u(v,y)=\mathbf1_{y\prec v}e^{-\lambda(v^0-y^0)/l}
 k\left(V(v-y)+\int_{(y,v)}u(z)\,dz\right),\quad
 P_u=(I-K_u m)^{-1},\quad R_u=P_u K_u .
$$
Here $m$ denotes multiplication and $(y,v)$ is the open causal diamond. The damping uses $l=L$, $\lambda=\lambda_L$ for fluctuations and $l=T$, $\lambda=1$ for the mean. We write $\lesssim_*$ for constants times fixed powers of $\log L$ and set $e=U L^2$. Either choice has $l\lesssim_* L$.

The ordinary incoming field is the field at a prospective vertex before integrating that vertex against $m\,dx$. This accounts for the position of $m$ in the inverse. Counts on an edge have Poisson mean $\epsilon^{-1}\int_{(y,v)} m$. The exact same thinning and disjoint-interval calculation as in [the ordered expansion](../smearing-limit/PROOF.md#2-exact-expansion-with-inserted-points) therefore gives $K_u$ on each unchanged edge, and its $k^{(j)}$ version on an edge with $j$ inserted interior marks. Each **ordinary** vertex is integrated with $m\,dx$. A visited mark is held fixed, with no factor $m$. The chaos integrator for every mark is $M'=\epsilon(N'-\epsilon^{-1}m\,dx)$, including marks changing counts. This gives an expansion of the actual reading under the new law, without translating a likelihood or changing the weight table.

On full space put
$$
 D=P(K_u m-K),\qquad P_u=(I-D)^{-1}P .
$$
For every fixed integer $j\ge0$,
$$
 \|D\|_{H_T^j\to H_T^j}\lesssim_* e,\qquad
 \|(I-D)^{-1}-I\|_{H_T^j\to H_T^j}\lesssim_* e,                 \tag{2}
$$
where the norm uses $L^2$ derivatives $(T\partial)^\alpha$ up to order $j$. We prove the first estimate. The vertex part $PKu=\mathcal R* (u\,\cdot)$ costs $O(l^2 U)$ by Young's inequality. For $P(K_u-K)m$ split at the linear term in the diamond integral. The remainder before $P$ is bounded in absolute kernel by
$C U^2\exp(-\lambda t/l-c V)$ on the future cone, $t=v^0-y^0$, since $|\int u|\le C U V$. Its operator norm after $P$ is $O(U^2 l^4)$ by two cone integrals.

The linear term before the final multiplication by $m$ acts by
$$
 H\longmapsto \int u(z)(B_1 H)(x;z)\,dz ,
$$
with the unscaled operator in [COUNTS §2](../typical-smearing/COUNTS.md#2-a-single-count-change-at-high-incoming-frequency). For $u(z)=\exp(i\eta\cdot z)$, each incoming frequency $\xi$ moves to $\xi+\eta$ with multiplier
$$
 \int e^{-i(\xi+\eta)\cdot X}\,[D_\xi(X)+K_\xi(X)]\,dX .
$$
Its absolute value is $O(l^2\log(2l))$ uniformly in both frequencies. Indeed the envelope in COUNTS (2), with the radial integration in COUNTS §3, integrates to this bound by the radial estimate of [GAUSSIAN §2](GAUSSIAN.md#2-the-envelope-at-the-two-ends), retaining the time exponential to infinity. Plancherel followed by Fourier inversion of $u$ gives the required bound. The frequency calculation can first be made on Schwartz inputs by absolute integration at fixed damping. In taking output derivatives translate the whole integral, so derivatives fall only on the input and $u$ factors, including $m$. Differentiated Taylor remainders still have two small factors with fixed polynomial powers of $V$ absorbed by decreasing $c$. This proves the first bound and a geometric series proves the second. All inverses agree with the ordinary causal chain sums on a finite slab by time ordering, or by iterating the Volterra identity there. Reverse time for the backward field, with the same estimates.

In particular for tilted input $J_*$ and backward tilted input $W_*$ the fields
$$
 H_u=P_u J_*,\qquad \psi_u=(I-K_u^* m)^{-1}W_*
$$
have $H_T^j$ norms $\lesssim_* L^4$, with differences from their homogeneous versions $\lesssim_* e L^4$. Indeed the scaled input norms are $\lesssim_* T^2$ and $\|P\|\le1+\|\mathcal R\|_1=O(l^2)$. In window coordinates the fields divided by $L^2$ and their differences thus have ordinary Sobolev norms $\lesssim_* 1$ and $\lesssim_* e$ respectively, at each fixed order. In particular this controls the supremum norms and weighted Fourier norms needed at the receiver.

## 2. Compare every fluctuation order

We give details since an estimate exponential in the number of visits would change the threshold. Use $l=L$. Compare the deterministic operators in the ordered expansion in the same full-space norms as [COUNTS §§1, 5](../typical-smearing/COUNTS.md), first attaching $L^{-1}$ per mark. Use a bar for this convention. Norms integrate old marks as extra parameters. The unperturbed operators are those in REDUCTION. For the perturbed ones the replacements are as follows.

* A visit followed by ordinary propagation uses $R_u(x,y)$ instead of $\mathcal R(x-y)$.
* A group of $j$ interior marks from ordinary input uses $P_u$ after the changed edge, with the new diamond argument and incoming density $mH$. Call this $B_{j,u}$.
* From an atom at a visit use the same group with no $m$ at the fixed visit. Call the resulting atom kernel $A_{j,u}$. This gives the combined visit and changed edge $C_{j,u}$.

The terminal operations use the backward field $\psi_u$. This includes the contact with the receiver, since $P_u^*m=m(I-K_u^*m)^{-1}$. A terminal visit at $y$ gives $H(y)\psi_u(y)$. A terminal changed edge pairs its far end with $m\psi_u$.

For single nonterminal operations we have
$$
 \begin{aligned}
 \|\bar V_u-\bar V\| &\lesssim_* e,\\
 \|\bar B_{j,u}-\bar B_j\| &\lesssim_* C^j e L^{1-j},\\
 \|\bar C_{j,u}-\bar C_j\| &\lesssim_* C^j e L^{-j},\qquad j\ge1.    \tag{3}
 \end{aligned}
$$
To see the visit estimate use
$R_u=(I-D)^{-1}(\mathcal R*+P(K_u-K))$. For a fixed starting atom the second term in parentheses has output $L^2$ norm $O(U L^2)$ by [the absolute two-shell bound](../smearing-limit/PROOF.md#3-a-bound-for-every-intermediate-operation), and $\|\mathcal R\|_2=O(L)$. Apply (2), uniformly at that atom, then integrate the visit position.

For the other operations first keep $P$ after the edge. The changed derivative kernel differs by at most
$$
 C^{j+1}U\exp(-\lambda_L t/L-c V)
$$
on the cone with the same mark indicators. The absolute estimates (3) and (4) and the paragraph following (4) in [the intermediate bound](../smearing-limit/PROOF.md#3-a-bound-for-every-intermediate-operation) give $O(C^j U L^2)$ for the unscaled operator difference, for either ordinary input or a fixed atom. They retain the ordered simplex within each group. The change from $H$ to $mH$ at an ordinary vertex costs $O(U)$ times the homogeneous norm. Finally apply $(I-D)^{-1}$ to the output and use (2) and the homogeneous bounds $\lesssim_* C^j L$ for $B_j,A_j$. Multiplying by the mark factors gives (3).

In units $L^2$ for the terminal field, the terminal costs for either experiment and the costs for their differences are bounded by the following table, up to $\lesssim_*$.

| Last operation | Either | Difference |
| --- | ---: | ---: |
| Visit or single ordinary count change | $L^{-1}$ | $e L^{-1}$ |
| Ordinary count change, $j\ge2$ | $C^j L^{1-j}$ | $C^j e L^{1-j}$ |
| Visit followed by a changed edge from that atom, $j\ge1$ | $C^j L^{-j}$ | $C^j e L^{-j}$ |

Indeed the absolute terminal bounds of [the detector estimate](../smearing-limit/PROOF.md#4-stop-at-the-detector) apply directly to all but the single ordinary count change. For that change apply [the one-mark terminal estimate](../smearing-limit/TERMINAL.md) with the original derivative kernel and the changed backward profile or its difference, using (2) and a smooth scaled cutoff. The difference of the derivative kernels itself costs only $O(U T^2)$ before attaching the mark factor, by the absolute estimate at the end of that lemma's plane-wave calculation. Factors $m$ at ordinary inputs are bounded multipliers. The duration is at most a fixed multiple of $T$ by causality. No intermediate Fourier estimate requires cutting a prefix to the slab.

Couple by taking a Poisson process of intensity $\epsilon^{-1}dx\,ds$ on $0\le s\le2$. Select points with $s\le1$ or $s\le m(x)$ for the two experiments, respectively. Thus each ordered kernel carries an indicator in each additional coordinate $s$. For a block of $k$ marks a norm bound acquires at most $(1+C U)^{k/2}$. Changing only the indicators costs at most
$C k\sqrt U (1+C U)^{k/2}$ times the original bound, by telescoping and integrating the squared difference in each changed coordinate. All ordered integrals now use the same compensated measure on the enlarged space. Their root mean squares are exactly the ordered norms with the chosen mark factors.

Remove prefix blocks from the right as in [REDUCTION](REDUCTION.md#the-cost-of-an-interior-count-change). A visit costs at most $\beta+O_*(e+\sqrt U)$ where $\beta^2=1-(\log L)^{-2}$. A final $B_1$ in the prefix is grouped with its preceding operation unless it is alone, in which case it is a possible initial factor of cost $O_*(1)$. Other final operations are removed singly. For blocks of length $k\ge2$ the homogeneous sum of costs at that length is
$\lesssim_* C^k L^{-\max(k-2,1)}$ by [COUNTS §5](../typical-smearing/COUNTS.md#5-point-source-every-order-of-the-variance). For the **differences** the sum is
$$
 \lesssim_* C^k (e+\sqrt U)L^{-\max(k-2,0)} .                  \tag{4}
$$
Indeed apply (3) to each factor in turn, bounding the other by the single-operation estimate. At length two this need not retain the extra factor $L^{-1}$ of the homogeneous products $\bar B_1\bar V$ and $\bar B_1^2$. The losses from the indicators fit (4) by increasing $C$. Single-block differences at length one are $\lesssim_* e+\sqrt U$.

Consequently the sum of costs of repeatable blocks in either experiment is at most $\beta+O_*(L^{-1}+e+\sqrt U)\le 1-c(\log L)^{-2}$ for large $L$. Their arbitrary sequences cost only $O((\log L)^2)$ in total. Telescoping a difference of sequences costs two such sums times the sum of difference bounds, hence $\lesssim_* e+\sqrt U$. The optional initial factor obeys the same difference estimate. Summing the terminal table including indicators costs $\lesssim_* L^{-1}$ and its differences $\lesssim_* (e+\sqrt U)L^{-1}$. These estimates compare **all** nonempty patterns. No reversal at the terminal two-mark edge or lower bound on any individual pattern is needed. Restoring the initial norm $\lesssim_* L^4$, terminal unit $L^2$ and factor $\kappa T^{-6}\exp(\lambda_L D X)$, with $D$ here the geometric duration of the respective experiment, proves the second estimate of (1). The bounds are uniform over angles and the fixed smooth gains. The triangle inequality therefore gives the same estimate for the indicated combinations of bounded total variation.

## 3. Keep the mean error below even the small standard deviations

For the mean use damping $l=T$, $\lambda=1$, and $H=PJ_*$. The scaled derivatives of $h=H/T^2$ through every fixed order are bounded, by moving derivatives onto the smooth tilted input and using $\|\mathcal R\|_1=O(T^2)$. We show
$$
 \|(K_u m-K)h\|_\infty\le C U/T .                            \tag{5}
$$
An absolute norm estimate ignoring the signed moments would be too large.

At output $v$, write the earlier input as $y=v-b$ with $b=(t,\sqrt{t^2-p}\,n)$, $p=b^2$, $n$ a spatial unit direction. Write $M$ for the average of $m$ in the diamond from $y$ to $v$, and $c=\pi/24$. The integrand apart from damping and radial measure is
$$
 [m(y)k(c p^2 M)-k(c p^2)]h(y).
$$
Subtract the term with $m(y),M,h(y)$ frozen at $m(v),m(v),h(v)$ respectively. Its full integral is
$$
 h(v)\left[F\left(T^{-2}/\sqrt{m(v)}\right)-F(T^{-2})\right]
   =O(U/T^2)
$$
by dilation and [MEAN §2](../smearing-limit/MEAN.md#2-a-stability-check-for-these-exact-numbers), where $F$ is the damped transform of the original step. In particular its derivative remains bounded at zero from the right.

For the difference from the frozen values factor the radial measure as
$\frac12 t\sqrt{1-p/t^2}\,dt\,dp\,d\Omega$. At fixed $t,n$ put $r=p/t^2$. In the following auxiliary function keep $p$ and $r$ independent. Evaluate the positions and the diamond average with spatial displacement $t\sqrt{1-r}\,n$ and keep $p$ only in the kernel argument. Let $G(r,p)$ be the integrand difference including the factor $\sqrt{1-r}$. Then
$$
 |G(r,p)|\le C U(t/T)e^{-c' p^2}\quad (0\le r\le1).
$$
In fact the derivative bounds of $h,u$ give $O(t/T)$ and $O(Ut/T)$ variations over the diamond. The kernel difference multiplying the variation of $h$ is itself $O(U e^{-c'p^2})$.

For $0\le r\le1/2$ the first two derivatives of $G$ in $r$ obey the same bound times $(1+t/T)^C$. To see this explicitly, a uniform point in the diamond, measured backwards from $v$, is distributed as
$$
 t\big(\tau+\sqrt{1-r}\,z,\ (z+\sqrt{1-r}\,\tau)n+\sqrt r\,w\big),
$$
where $(\tau,zn+w)$ is uniform in the fixed unit-time rest diamond and $w\perp n$. This is a dilation and Lorentz boost. The average is smooth in $q=\sqrt r$ near zero and even by reflection of $w$. A derivative of positive order through four in $q$ costs at most $C U(t/T)(1+t/T)^3$ by the chain rule. For an even function $f$, the derivative of $f(\sqrt r)$ is $\frac12\int_0^1 f''(s\sqrt r)\,ds$, and a second application controls the second derivative by the fourth. The dependence of $y$ itself is smooth in $r$ on this interval. These facts give the asserted derivative estimates after absorbing the polynomial kernel factors into the Gaussian.

For each fixed $r$ near zero,
$$
 \int_0^\infty p^j G(r,p)\,dp=0,\qquad j=0,1.
$$
Indeed by dilation both moments vanish separately for each step profile by $P(1/2)=P(1)=0$ in the moment notation of MEAN. This also holds after differentiation in $r$. Hence one can subtract $G(0,p)+(p/t^2)\partial_r G(0,p)$ integrated on the whole positive half-line. For $p\le t^2/2$ use Taylor's bound, and for $p>t^2/2$ bound each term separately, using $1+p/t^2\le 6(p/t^2)^2$. This includes the tail $p>t^2$ where the original integrand is zero. The resulting absolute integrated contribution for $t\ge1$ is bounded by
$$
 C\frac U T\int_1^\infty e^{-t/T}(1+t/T)^C t^{-2}\,dt
          \int_0^\infty p^2 e^{-c' p^2}\,dp
 \le C' U/T .
$$
For $t<1$ use the original difference bound directly. This proves (5).

Now $H_u-H=P_u(K_u m-K)H$. The input to $P_u$ on the right has supremum norm $O(UT)$ and vanishes before the initial face. On the part of the slab needed for the receiver we may restrict it to the causal past of the receiver inside that slab, a volume $O(T^4)$, by causality. Thus $\|H_u-H\|_2$ on the receiving support is $O(UT^5)$, by (2) and $\|P\|_{2\to2}=O(T^2)$. The remaining vertex factor in the mean contributes $u H$ with norm $O(UT^4)$ there. Pair with $W_*$ of norm $O(T^2)$ and multiply by $\kappa T^{-6}$ and the bounded undoing of the time tilt. This gives the first estimate of (1).

## What remains open

A fixed bounded profile with discontinuities inside the hull need not have an integrable Fourier transform or the smooth diamond averages used here. The power range above is for smooth profiles. At larger scores the ordinary inverse estimate (2) can cease to give a small perturbation. The actual response there requires further control. No change of crossing, monotonicity under the perturbed law or finite-density tolerance follows merely from a loss of these bounds.

## 4. A control that really moves the transition

There is a complementary exact check when the relative multiplier $m$ is constant throughout the hull. Keep all nominal count weights, $h,\rho$ and the nominal prefactor on the changed process. Put
$$
 \rho'=m\rho,\qquad h'=m^{-1/4}h,\qquad
 T'=m^{1/4}T,\qquad X'=m^{1/4}X,\qquad L'=L .
$$
Then $\rho'(h')^4=\rho h^4$, so on the very same points the edge tables coincide. Comparing just the two prefactors $\kappa h^2/\rho$ gives the identity
$$
 S'=m^{3/2} S_{\rm hom}(T',L).
$$
Here the right side uses the usual homogeneous calibration at the primed parameters. This observation also holds for fixed angular combinations. It is specific to a constant density multiplier on the apparatus.

In the logarithmic band let $m=1+b/X$ for fixed real $b$. Then $X'=X+b/4+O(1/X)$. By the [cube](LOCATION.md), [quartic](FLAT.md) and [angular](AVERAGE.md) equivalents, for a single reading or the corresponding angular mean
$$
 \frac{\sigma'}{\sigma}\longrightarrow e^{\gamma b/4},
 \qquad \mu'-\mu=\frac{3b S_0}{2X}+O(X^{-2}+T^{-2}).
$$
Here $S_0$ denotes the respective continuum value. Each tilted integral $I(a,X)$ changes by a factor tending to one at bounded offsets, since its normalised mass concentrates at zero. The same holds for the explicit powers and the grid factors. Use the standard deviation rate $\gamma$ for the given geometry. The [centred normal limit](GAUSSIAN.md) transfers at the effective parameters with centring at the changed mean.

For cubes at nominal $X=X_*(T)+s$ with fixed $s$, the unscaled limit is consequently normal with mean $S_0$ and variance $\exp(2\gamma(s+b/4))$. A positive $b$ moves the unit-noise location towards smaller nominal $X$. This is a bounded-offset statement. Below the crossing the absolute mean shift can exceed the small nominal standard deviation. The required score amplitude is $b\sqrt\rho/X=bL^3X$, far above (1). A uniform density change is a calibration control and gives no onset for the spatial quadrupole.
