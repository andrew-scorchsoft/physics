# A deterministic growth rate for nonnegative count weights

**Claim.** In the 3+1 dimensional point-source model of Gravity 13, fix the density $\rho>0$ and let $U$ be any bounded nonnegative sequence with $U(k)>0$ for some $k$. There is a deterministic $0<g<\infty$ such that
$$
T^{-1}\log F_T\longrightarrow g\qquad\text{in probability},
$$
where $\log 0=-\infty$. Also $T^{-1}\log(1+F_T)\to g$ in every finite $L^p$, $p\ge1$. No decay assumption is needed. In particular $\Pr(F_T>\exp(cT))\to1$ for each $0<c<g$. The argument requires nonnegative weights. For signed weights with exponential decay see [Theorem 12](../../../../papers/gravity/gravity-13/rate.tex).

Write $Z(a,b)$ for the chain sum in the original Poisson cloud, using $a,b$ as endpoints and counting all interior points. If $a\prec b\prec c$ and **$b$ is an actual cloud point**, then
$$
Z(a,c)\ge Z(a,b)Z(b,c).
\tag{1}
$$
The chains through $b$ give exactly the right side. This is where signs matter. A deterministic intermediate point cannot simply be inserted.

## Two estimates

For fixed endpoints of proper separation $D$,
$$
\Pr(Z(a,b)<2)\le C D^{-4/3},\qquad
\mathbb E Z(a,b)\le C e^{C D}.
\tag{2}
$$
For the first estimate use the triples of Gravity 13, Appendix F.2–F.3, in the rest frame of the endpoints. Its pre-thinning count $N$ of good triples has mean at least $cm$ and variance at most $Cm$, with $m\asymp D^{4/3}$. In the full unthinned cloud (intensity $3\rho/2$), each of these distinct triples gives a four-edge chain of weight $U(k)^4$. Use the same construction with density parameter $2\rho/3$ so the unthinned cloud has exactly the required intensity $\rho$. Chebyshev now proves the first estimate. The count argument uses only the specified integer $k$. For the second estimate replace every weight by $B=\max(1,\sup U)$, as in F.1. Inserting an exponential discount of parameter $s$ on each increment and bounding the final discounted weight by $B$ gives $Be^{sD}\sum_{n\ge0}(8\pi\rho B/s^4)^n$ for sufficiently large $s$.

## Actual Poisson points with good forward connections

On the whole spacetime use unit four-cubes $Q_i$ centred at $(iL,\mathbf0)$, $i\in\mathbb Z$. Choose $L$ large. Different cubes are strictly time ordered, with proper distances comparable to $L|j-i|$. Call $i$ good if $Q_i$ is occupied and every cloud point in it has response at least 2 to every cloud point in every later cube. By the two-point Mecke formula and (2),
$$
p:=\Pr(0\text{ good})\ge 1-e^{-\rho}-CL^{-4/3}\sum_{r\ge1}r^{-4/3}>0.
$$
Here the inserted pair consists precisely of the endpoints. There is no conditioning on the other cubes. Choose the earliest point in every good cube as its anchor. Translation by $L$ in time is ergodic since the Poisson configurations in disjoint time slabs are independent and identically distributed. Good cubes therefore have asymptotic frequency $p$ almost surely.

Condition on cube 0 being good. Let $0=I_0<I_1<\cdots$ enumerate good indices and $A_n$ their anchors. The shift to the next good cube preserves this conditional law and is ergodic by the induced transformation theorem. Kac's formula gives $\mathbb E_0 I_n=n/p$, and $I_n/n\to 1/p$ almost surely. For $Y_n=\log Z(A_0,A_n)$, (1) gives superadditivity under this shift and $Y_n\ge n\log 2$.

To check integrability without conditioning the Poisson estimates on the selected indices, set
$$
W=\sum_{j\ge1}e^{-Kj}\sum_{a\in Q_0,\ b\in Q_j} Z(a,b),
$$
where sums are over cloud points. Mecke and (2) give $\mathbb EW<\infty$ for $K$ large at fixed $L$. Then $Y_n\le K I_n+\log(1+W)$, so $\sup_n\mathbb E_0 Y_n/n<\infty$. Kingman's theorem applied to $-Y_n$ shows
$$
\frac{Y_n}{L I_n}\to g=\frac pL\sup_{n\ge1}\frac{\mathbb E_0 Y_n}{n}\in(0,\infty)
\quad\text{almost surely}.
\tag{3}
$$
By countably many translations, almost surely this holds starting at every good cube simultaneously, along all later good cubes tending to infinity. This permits a random but fixed starting anchor.

## Lower bound at deterministic endpoints

By one-point Mecke and summability in (2), almost surely all but finitely many positive cubes have $Z(0,a)\ge2$ for every cloud point $a$ in the cube. Fix the first positive anchor with this property. For $0<\eta<1/4$, choose a terminal good cube with centre time in $[(1-2\eta)T,(1-\eta)T]$. Such a cube exists eventually almost surely by the frequency statement. The probability of any cloud point in these cubes having $Z(b,x_T)<2$, where $x_T=(T,\mathbf0)$, is $O_\eta(T^{-1/3})$ by one-point Mecke and (2). On success (1) bounds the endpoint response below by four times the response between the two anchors. The deterministic endpoints are outside the intervening diamond. Equation (3) and then $\eta\downarrow0$ give the lower bound in probability.

## Upper bound at deterministic endpoints

The upper bound needs care because inserting both test points within a longer diamond can change many other weights. We instead find actual pairs in a thin proper-time window.

Suppose along an unbounded sequence $\Pr(F_T\ge e^{(g+\epsilon)T})\ge d>0$. Fix $\eta>0$ so small that $(1+4\eta)g<g+\epsilon$. Set $H=T^{3/4}$ and $w=T^{-4}$. Use two four-cubes of half-width $H$ centred at times $2\eta T$ and $(1+2\eta)T$ on the time axis. Count all ordered cloud pairs $(u,v)$ in these respective cubes with
$$
|\tau(u,v)-T|\le w.
$$
Write $M$ for the count and $\mu=\mathbb EM$. Then
$$
\mu\asymp H^7w\to\infty,\qquad
\mathbb E M^2\le \mu^2+\mu+C\mu H^3 w.
\tag{4}
$$
Indeed for fixed spatial coordinates and initial time, the final time has an available interval of length at most $2w$, by differentiating proper time. For an initial time in the middle half, the required displacement in time differs from $T$ by $O(H^2/T)=o(H)$, so the interval has length comparable to $w$. The section for either fixed endpoint has volume at most $CH^3w$. Expanding pairs of pairs under Mecke gives the three terms from distinct pairs with no shared endpoints, identical pairs and pairs with one common endpoint.

For every admissible fixed pair the probability of meeting the same threshold $e^{(g+\epsilon)T}$ is at least $d-o(1)$ uniformly. Indeed after rescaling a rest-frame diamond to unit duration, the conditional law given the point count is independent of duration, since causal order and all counts are unchanged. The two Poisson means differ by $O(T^3w)=o(1)$, so coupling by independent extra points proves the assertion. Consequently Mecke gives expected count at least $(d-o(1))\mu$ for such large pairs.

Require in addition $Z(a,u)\ge2$ for every cloud point $a$ of the original unit cubes with centre times in $[0,\eta T]$, and $Z(v,b)\ge2$ for every cloud point $b$ in those with centre times in $[(1+3\eta)T,(1+4\eta)T]$. The expected number of pairs excluded by these tests is at most $C_\eta\mu T^{-1/3}$. Indeed sum over potential bad triples using three-point Mecke and (2). All tested distances are at least $c_\eta T$, there are $O_\eta(T)$ cubes, and the third inserted point lies outside the tested diamond in each case. This estimate drops the large-value condition.

Thus the number of qualifying large pairs has expectation at least $d\mu/2$ eventually and second moment at most $\mathbb E M^2$. Cauchy–Schwarz and (4) give a probability bounded away from zero of at least one such pair. Almost surely the first positive anchor lies in the early range eventually, and the late range contains a good cube eventually. Take these anchors $a,b$. On the event in question all four points are genuine cloud points and (1) forces
$$
Z(a,b)\ge4 e^{(g+\epsilon)T}.
$$
By (3) the probability of this tends to zero, since the starting anchor is fixed and the index separation times $L$ is at most $(1+4\eta)T$. This contradiction proves the upper bound.

Finally (2) gives uniformly exponential upper tails for $T^{-1}\log(1+F_T)$ above a fixed threshold, for $T\ge1$. Uniform integrability of every fixed positive power gives the stated moment convergence. This does not establish convergence of the unregularised logarithm in mean when zero responses are possible, or almost sure convergence at every deterministic observation time.

Standard background for the ergodic step includes [Lalley, Theorem 1](https://galton.uchicago.edu/~lalley/Courses/Graz/Kingman.pdf) and [Bruin, Induced Transformations and Kac's Lemma](https://www.mat.univie.ac.at/~bruin/ET1_lect7.pdf). The argument above is a working proof without independent specialist review.

## What remains open

For signed weights with exponential decay, [Appendix H](../../../../papers/gravity/gravity-13/limit.tex) now proves existence. General bounded signed weights remain open. The inequality (1) already fails with one intervening point and $U(0)=1$, $U(1)=-1$. The total response vanishes while the path through that point has weight one. Appendix H uses a probabilistic comparison in place of (1). There is no direct observational prediction here.
