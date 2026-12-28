# D108 · What even complete labels cannot resolve

## Independent literature screen before calculation, 27 December 2026

Kill tests. Stop claiming a statistical method if the marked-tip literature already uses the same bump. Check the exponent against a classical derivative theorem. Reject a geometric example if it changes order, omits caps, changes the horizon history or supplies an extra way to distinguish the hypotheses through the total count. Test separately whether missing labels matter in the same way as unknown constant density. A lower bound on an estimator's variance alone does not limit all possible estimates.

* **KNOWN method and exponent.** [Stone, Model 2 and theorem, pp. 1350–51](https://sites.stat.washington.edu/courses/stat527/s13/readings/Stone_Annals_1980.pdf) gives the optimal convergence exponent $(p-m)/(2p+d)$ for a derivative of order $m$ of a density of smoothness $p$ in $d$ variables. [Leskelä, §3.4 and Theorem 5.3](https://arxiv.org/pdf/2404.00294) gives the Poisson Hellinger formula. [Bombelli, §§II–III and V](https://arxiv.org/pdf/gr-qc/0002053) uses a statistical angle between probabilities of sprinkled orders to compare spacetimes. See also the [interval abundance distance, abstract](https://journals.aps.org/prd/abstract/10.1103/txbf-hvz3).
* **Closest.** [How precisely does causal order determine curvature?, v0.1.0-candidate, Theorem 12 and §8](https://github.com/ipitchford/causal-order-curvature-precision/blob/v0.1.0-candidate/manuscript.tex), unrefereed, source blob c15b9a924fcc6e6166431eb2741f7b1af4a5baf8, [release](https://evidencepress.org/releases/causal-order-curvature-precision/). §8.1 already uses a local smooth perturbation of the two-dimensional volume factor, the divergence of coordinate Poisson laws and a two-point bound even with all coordinates. That work also preserves marginals by products of zero-integral bumps in its unmarked example. The target is scalar curvature at a marked diamond tip, a second derivative. Its order-only upper bound uses two anchors to extract ranks. [Tian, indexed abstract](https://ssrn.com/abstract=7472426) reports paired-rank rates for a second derivative with total and marginal volumes preserved. We could not inspect the full text. The [Zenodo sample-complexity series, v2](https://zenodo.org/records/21892019) and [v4, indexed record](https://zenodo.org/records/21931074) discuss mass-dimension $2k$ invariants and restricted bulk chain channels. The attached PDFs did not open. These are scope notes on records, not reviews of their arguments.
* [Barton et al. §§2, 6](https://arxiv.org/pdf/1909.08620) use a marked horizon and slice. [Single-sprinkling candidate §§2, 4–5](https://github.com/ipitchford/horizon-molecules-single-sprinkling/blob/v0.1.1-candidate/manuscript.tex), source blob 43188a4ee649a20cb4398083352de8a5e02cc134, explicitly describes its smoothed rate as achievable and leaves optimality open. [Eichhorn, Gamito and Stokes §§IV–VI](https://arxiv.org/html/2605.06813v1) study ladder expansion in a two-dimensional model. [Madsen §§1–2, 4](https://arxiv.org/pdf/2610.36695) gives reconstruction error bounds for ambient Riemann curvature. [Roy, Sinha and Surya](https://arxiv.org/pdf/1212.0631) use small diamond chains. [Nielsen and Faraoni, Eqs. (50)–(53)](https://arxiv.org/pdf/1103.2089) give the conformal rule already used in [G31](../observers/nodensity.md).
* Searches included arXiv full text, web, indexed GitHub and Zenodo, tagged source and references, work citing and discussing Bombelli, Barton, Tian and both December releases, plus recent-month queries. Terms included causal order, sampling, sprinkling, statistical Lorentzian distance, conformal bump, Hellinger, minimax, Poisson, marked tip, paired ranks, derivative, threshold, inference, missing labels, horizon molecules, null expansion, trapped surfaces and sample complexity. The indexed August [OpenWitness discussion](https://openwitness.net/p/2599) proposed logarithmic differences of tube counts. The page did not open directly. Search indices and access are incomplete. We found no earlier example in these sources of a finite testing bound for the complementary expansion on a four-dimensional marked sphere with fixed intrinsic null history. The general inference argument has clear prior art.

## Finite lower bound on a marked sphere

Use a fixed small slab with $-T<t<0$, $|x|<3T$ and full spheres. Use the extension across the slice when taking derivatives. Write $u=(t-x)/2$, $v=(t+x)/2=t-u$. The far side is $u>0$. The cut has $u=t=0$. At depth $d=-t$ every relevant near anchor has $|x|<d$ and its whole future cap lies in $|x|<2T$. Take
$$
g_0=-dt^2+dx^2+r^2d\Omega^2,\quad
r=R[1+cv-q(u^2+v^2)],\qquad A=4\pi r^2,\quad A_0=4\pi R^2.
$$
Here $R>0, q>0, c\ne0$ are fixed. Make $T$ small enough to keep $r$ bounded away from zero. Let $M=\sup A_0/A$ on an enlarged chart. Choose a smooth even cutoff $\eta$ supported in $(-1,1)$, equal to one near zero. Set $\phi(z)=(z^2\eta(z)/2)'$, $\psi(z)=(z\eta(z))'$. Each has zero integral on each half-line. For $0<a<T/2$ and positive margin $m$ set
$$
D=2ma\,\phi(u/a)\psi(t/a) A_0/A,
\qquad g_\pm=(1\pm D)^{1/2}g_0,
\qquad 2maM\|\phi\|_\infty\|\psi\|_\infty\le1/2.
$$

Both metrics give identical causal relations at fixed coordinates and the same side marks. They agree on the entire horizon, including the affine calibration since the conformal factor is identically one there. At the cut $L_-=\partial_u|_v=\partial_t-\partial_x$, $L_+=\partial_v|_u=\partial_t+\partial_x$. The area becomes $A\sqrt{1\pm D}$. Thus $\theta_+=2c$ is fixed, $\theta_-=\pm m$, and $\mathcal E_-=\pm A_0m$. In particular $c<0$ distinguishes future trapped from untrapped, and $2M_{\rm MS}/R=1\pm cR^2m/2$. No global event horizon or particular matter system is required.

The volume after angular integration is $2A(1\pm D)\,du\,dt$. In each side cell in $(u,t)$ coordinates the perturbation integrates to zero even along either coordinate separately. Thus the two single-coordinate marginals within each cell, every side count law and the total volume $V$ are exactly matched. This does not match the joint distribution of both coordinates.

Let $I_\phi=\int_{-1}^1\phi^2$, $I_\psi=\int_{-1}^0\psi^2$, $B=16MA_0 I_\phi I_\psi$. For the complete coordinate Poisson laws at common known density $\rho$ the Hellinger affinity $F=\int\sqrt{dP_+dP_-}$ satisfies
$$
F^2=\exp\{-\rho\int(\sqrt{1+D}-\sqrt{1-D})^2dV_0\}
\ge \exp(-B\rho m^2a^4).
$$
Indeed the squared difference is at most $2D^2$ and $dV_0$ gives $2A\,du\,dt$ after angular integration. Every statistic of the marked order can also be computed from the coordinates under either law. For any binary sign rule and any estimator $Z$ of $\theta_-$,
$$
\max P(\text{wrong})\ge\tfrac12(1-\sqrt{1-e^{-B\rho m^2a^4}}),
\qquad \max E(Z-\theta_-)^2\ge m^2e^{-B\rho m^2a^4}.
$$
The first follows by equal priors and $\mathrm{TV}\le\sqrt{1-F^2}$ from Cauchy–Schwarz. For the second minimise the average squared error pointwise in $Z$ for densities $p_+,p_-$. The resulting risk $m^2\int 2p_+p_-/(p_++p_-)$ is at least $m^2F^2$ by Cauchy–Schwarz. For $\mathcal E_-$ multiply the risk by $A_0^2$. The bounds survive any common random processing or erasure of the marks. At fixed cardinality $n$, the iid-coordinate affinity squared is at least $(1-Bm^2a^4/(2V))_+^{2n}$ by exactly the same integral.

For integer $s\ge3$ take $m=ba^{s-1}$ with small fixed $b>0$. In these adapted charts all metric derivatives through order $s$ stay uniformly bounded, since differentiating $D$ $j$ times costs at most $O(ba^{s-j})$. The metrics are smooth individually. Fixed tube and cap bounds follow by small $C^2$ perturbation on the compact collar, or directly from the common cones and uniform density bounds. The same construction works for $s=2$ as a uniformly $C^2$ family with no uniform third derivative. To achieve worst-case sign error $\epsilon<1/2$ at margin $m$ small enough for this construction requires
$$
\rho\ge \frac{b^{4/(s-1)}}{B}\,m^{-2-4/(s-1)}\log\frac{1}{4\epsilon(1-\epsilon)} .
$$
Taking $a\asymp\rho^{-1/(2s+2)}$ gives the mean squared lower rate $\rho^{-(s-1)/(s+1)}$. This is $\rho^{-1/2}$ for a uniform $C^3$ bound. With no common derivative budget, at any fixed $m$ shrink $a$ to zero. Even a complete labelled sample of any finite density then has worst-case sign error at least $1/2$. This last assertion drops uniform regularity and energy restrictions.

**Energy check.** Even a local strict dominant energy condition does not remove the smooth lower rate. At the cut $\partial_{tt}r=\partial_{xx}r=-Rq$, $\partial_{tx}r=0$ and $dr$ is null. The base Ricci components are $-2r^{-1}\partial_{ij}r$, and the spherical block is $(1-|dr|^2-r\Box r)d\Omega^2$, directly from $\Gamma^i_{AB}=-r\partial^ir\,\gamma_{AB}$ and $\Gamma^A_{iB}=\partial_i\log r\,\delta^A_B$ with $\gamma$ the unit round metric. Thus the orthonormal Einstein tensor is diagonal with entries $(2q+R^{-2},2q-R^{-2},0,0)$. Energy density strictly exceeds the absolute pressures. The strict inequality for the energy flux on the compact set of future causal vectors normalised to time component one persists by continuity in a small slab and under uniformly small $C^2$ changes. Here stress means $G/(8\pi)$ without a prescribed matter model.

## Additional search before testing sharpness

The direct-product causal test is [Minguzzi, Lemma 2.3 and Theorem 2.5](https://arxiv.org/pdf/gr-qc/0612182). Compare [Casals and Nolan §§I–II](https://arxiv.org/pdf/1509.03911) on reducing Schwarzschild to a conformal product. The [two-dimensional candidate, §8, Proposition 13](https://github.com/ipitchford/causal-order-curvature-precision/blob/v0.1.0-candidate/manuscript.tex) uses extrapolation of smeared operators. Searches for spherical horizon molecules, bias extrapolation, Richardson, higher orders, optimal estimation, causal order and curvature did not turn up a sharp marked-sphere result. Kill test for an upper bound: the cap boundary at grazing incidence must admit a *uniform* higher-order estimate, including the ordered pair integral.

## Sharp upper bound for a uniform spherical class

Use the same slab, slice and marked null surface, with
$$
g=P(t,x)(-dt^2+dx^2)+r(t,x)^2d\Omega^2.
$$
Here $A_0=4\pi r(0,0)^2$. Use smooth positive $P,r$ bounded above and below, with prescribed uniform bounds through integer order $s\ge3$ in **these adapted coordinates**. No coordinates enter the estimator. This specifies a class and does not follow just from a smoothness bound in some unrelated chart. Use a class containing the lower alternatives above. Other uniform collars with cap and tail control work as well.

For each G31 count $Y=(H_1,H_2,M_2)$, the mean at effective density $h^{-4}$ satisfies, uniformly,
$$
h^2 EY=C_0+h C_1+\cdots+h^{s-1}C_{s-1}+O(h^s).
$$
Here is why the stronger remainder is available. In the two radial coordinates use the optical metric $B(-dt^2+dx^2)$, $B=P/r^2$. For radially ordered points the allowed angular separation is bounded by the radial Lorentzian distance $\tau$, up to boundaries of zero measure. The angular speed of a causal curve is bounded by optical proper speed. Conversely traverse a shortest arc in proportion to proper time along any radial curve of sufficient length. For small depths $d$ all such distances are $O(d)<\pi$. Thus the solid angle per step is $2\pi(1-\cos\tau)$. In a two-step chain multiply the factors, integrating the last sphere first. Transitivity imposes no extra test.

Scale both radial coordinates by anchor depth $d=-t_{\rm anchor}$, writing $x_{\rm anchor}=d\alpha$, $|\alpha|<1$. Every scaled radial integration set is fixed in $d$, cut out by the ordinary flat null inequalities, the side marks and the top. For endpoints in these sets
$$
d^{-2}\,2\pi(1-\cos\tau)
$$
has a polynomial expansion through degree $s-1$ with uniform error $O(d^s)$. To see it, replace $B$ by its degree $s-1$ Taylor polynomial at the cut. On each causal rectangle the relative change in $B$ is $O(d^s)$, so the same holds in length on *every* causal curve and in the supremum. The squared distance changes by $O(d^{s+2})$, uniformly even at null separation. For the polynomial metric in scaled coordinates, with the constant factor $d^2$ stripped off, the squared proper interval is smooth in $d$ including at $0$. Indeed, on the bounded scaled domain the metric converges smoothly to a constant metric. The exponential map in initial velocity is the endpoint translation at $d=0$ with identity derivative, so its inverse is smooth uniformly on the compact endpoint and coefficient sets for small $d$. For clarity, the local geodesic is the distance maximiser on the causal pairs. Causal diamonds are compact rectangles, and a maximiser with affine parameter in $[0,1]$ has bounded coordinate velocity, since $|dx/dt|\le1$ and $|d\log(\dot t)/dt|$ is bounded by the Christoffel symbols times a constant. Hence it is in the same inverse branch by compactness as $d\to0$. The smooth function of the squared interval obtained by expanding the cosine proves the assertion.

In the cap calculation only, write $V,v,W$ for full cap volume, far cap volume and ordered near–far chain volume for the anchor. By the solid angle calculation, radial measure $Pr^2\,dt\,dx$ per solid angle, and Taylor expansion, the functions $V/d^4,v/d^4,W/d^8$ have these same expansions, with $V/d^4$ uniformly bounded below. The anchor measure is $4\pi Pr^2 d\,dd\,d\alpha$. The conditional scores are
$$
e^{-V/h^4}\big(v/h^4,\ (v/h^4)^2/2,\ W/h^8\big).
$$
Integrate against $h^{-4}$ times the anchor measure, multiply by $h^2$, and substitute $d=hz$. Taylor expansion to order $s-1$ is integrable with uniform remainder bounded by $Ch^s$ times a polynomial in $z$ times $e^{-c z^4}$. For the exponential use a Taylor polynomial for $V/d^4$ still bounded below on a short collar. Deeper caps have uniformly positive volume. This proves the claimed uniform expansion. Its linear coefficient is exactly G31's, since G31 applies to each fixed smooth metric. The raw variance $O(h^{-2})$ is uniform by G31's same overlap argument using the depth $d$, fixed radial cone speeds, bounded angular speeds and volume bounds. For the spherical class no uniform control of high derivatives of normal charts enters.

Let $U(jh)$ denote conditional thinning with $kj^4$ colours and $h=(k/\rho)^{1/4}$. Take $w_j$ to be the derivative at zero of the Lagrange basis polynomial at node $j$ for nodes $1,\ldots,s$. Thus $\sum w_jj^l=\mathbf1_{l=1}$ for $0\le l<s$. Use G31's weights $b_-$ and gamma factor $c_*$ from [the one-sample calculation](../observers/observer.md), giving
$$
\widehat{\mathcal E}_-=\frac{b_-\cdot\sum_{j=1}^s w_j(jh)^2U(jh)}{hc_*}.
$$
Bias is $O(h^{s-1})$ and variance $O(1/k)$ by conditional colouring and the triangle inequality in $L^2$. Thus $k=\lceil\rho^{(s-1)/(s+1)}\rceil$ in fixed units attains the lower squared-error rate. For $s=3$ take $(-5/2,4,-3/2)$ and $k=\lceil\sqrt\rho\rceil$. At an unknown constant density replace $k$ by $2^{\lfloor((s-1)/(s+1))\log_2 N\rfloor}$ and $h$ in the prefactors by $(k/N)^{1/4}$ for $N>0$. Estimate zero at $N=0$. This targets $\mathcal E_-/V^{1/4}$. On $N\in[\rho V/2,2\rho V]$ at most three deterministic $k$ values are possible, so sum their unconditional errors and bound the extra factor $(\rho V/N)^{1/4}$ as in [G31](../observers/nodensity.md). The complement has exponentially small risk by the Poisson tail and the linear count bound. Since $V$ is uniformly bounded on both sides and fixed across the lower pair, the rate still matches.

For local $\theta_-$ use spherical symmetry and divide by an area estimate. Replace $w_j$ by the Lagrange basis values at zero and use $(jh)^2U_{H_1}(jh)$ divided by $\sqrt3/10$, the [G31 leading coefficient](../observers/estimate.py). Sum with these weights. Bias is $O(h^s)$, variance $O(h^2/k)$ by the same calculation. At unknown density the area target is $A_0/V^{1/2}$ with an additional root mean squared error $O(\rho^{-1/2})$ from the count factor. Clip the denominator from below at the known positive class lower bound on the respective area target. Since the true numerator is uniformly bounded, the ratio attains the same squared-error rate for $\theta_-$ or $\theta_- V^{1/4}$ respectively. The latter target has matching lower rate by the common volume.

For confidence $1-\epsilon$, take the median over $L$ independent, equally coloured Poisson parts, each with density $\rho/L$. The mean square estimate and Chebyshev give sign error at most $1/4$ per part if $\rho/L\ge C m^{-2-4/(s-1)}$ at sufficiently small expansion margin $m$ (area bounded away from zero). A majority fails with probability at most $e^{-L/8}$ by Hoeffding. Thus $L$ odd at least $8\log(1/\epsilon)$ matches the lower confidence dependence for $\epsilon\le1/4$ up to class constants. This is a rate, not a numerical prescription for a specific slab. Independent availability of both marks on a fraction $p$ of points gives the same sufficient condition at $p\rho$. The lower bound still uses $\rho$ if the unlabelled events are retained. No claim of a sharp dependence on $p$ follows.

## A separate obstruction if the horizon marks are absent

In a separate experiment on a wider slab use the fixed metric $-dt^2+dx^2+r^2d\Omega^2$ with $r=R(1-q u^2)$, $q>0$. Consider the two candidate horizons $u=\pm a$, $0<a<T/4$. At their respective cuts on $t=0$, the complementary expansions are $\mp 4qa/(1-qa^2)$ with identical intrinsic histories, identical full metric, order and slice data. Choose $|x|<4T$ with $T$ small enough for positive radius for complete caps. If independently a fraction $p$ of horizon marks is revealed, couple the processes identically. No observation distinguishes the two models when no mark is revealed in $|u|<a$, an event with probability $\exp[-p\rho\operatorname{Vol}(|u|<a)]$. Thus the worst sign error is at least half this probability, an equality for coordinates with these two candidates supplied and fair guessing on ties. The volume is of order $a$, giving an additional necessary budget $p\rho\gtrsim m^{-1}\log(1/(2\epsilon))$ for this example. At $p=0$ the laws coincide. This uses the freedom to mark a different null surface, as in G31. It does not apply if the horizon is defined globally by additional boundary data.

Final search on 27 December 2026 repeated null expansion, minimax testing, horizon marking, spherical extrapolation, smoothing and causal set derivative queries. No closer example surfaced.

## What remains open

Does the extra information in the unmarked points close the gap between the two necessary budgets and the sufficient budget under partial marking? Does a similarly uniform expansion hold without symmetry? See the [internal check](refminimax.md). No specialist review.
