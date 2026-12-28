# D108 · How many horizon labels must we ask for?

**Result.** If we can choose which events to ask about, we can recover **every** horizon label on a family of round cuts using an expected number of questions of order $\sqrt{\rho}$ for order $\rho$ events. We give a finite bound and its asymptotic comparison with the number of labels that monotonicity alone cannot supply. This requires exact answers, and the example uses a window extending to both sides of the slice. It does not give a passive procedure when nobody can answer a question.

The practical consequence is that the [mixed count](../observers/observer.md), including its exact averages over thinnings, is identical sample by sample to the fully labelled calculation. We save labels. We still need enough events to resolve the curvature.

## A test that could defeat the saving

Any minimal far point could be moved to the near side on its own without violating the future-set rule. The same holds for changing a maximal near point to far. Hence an algorithm required to recover all labels for **every** future set on the given finite order must ask about each such point unless already supplied. Otherwise the two completions give identical answers to every question asked. This argument also works for a random algorithm required to be exact almost surely, since there are finitely many future sets. Conversely, once all of these extremal points have been labelled, their upward and downward closures determine every label. The algorithm does not know in advance which points they are. This argument gives no lower bound for the sign alone, or for algorithms allowed to rule out label patterns by stronger geometric assumptions.

## An exact accounting for any finite window

Observe the causal order and slice membership in a finite volume. Independently supply each horizon label with probability $q$. Visit the remaining points in uniform random order. A far predecessor settles the point as far, and a near successor settles it as near. Use any previously settled point. If neither rule works, ask for the true label. By transitivity every inference is correct. Both sides remain possible under monotonicity when neither rule applies, as one sees by taking the upward closure of the known far points or the complement of the downward closure of the known near points.

Let $W(x)$ be the volume in the observation window of far predecessors if $x$ is far, or near successors if $x$ is near. This volume is used only in the analysis. At Poisson density $\lambda$ let $D(\lambda)$ be the expected number of minimal far plus maximal near events. At density $\rho$ write $Q$ for the number of **additional** questions. Then
$$
 D(\lambda)=\lambda\int e^{-\lambda W(x)}\,dV_x,\qquad
 \mathbb E Q=\rho\int dV_x\int_q^1 e^{-\rho rW(x)}\,dr
 =\int_q^1 D(\rho r)\,\frac{dr}{r}.
$$
Give each point an independent uniform priority in $[0,1]$, revealing all labels with priority at most $q$. Conditional on inserting a point of priority $r>q$, its label is requested precisely if its witness region has no earlier event. The earlier points form an independent thinning at intensity $\rho r$. The Poisson void probability and [Last and Penrose, Theorem 4.1](https://stoch.math.kit.edu/img/Last/lastpenrose2017.pdf#page=39) give both identities. The integral at $q=0$ is finite since $D(\lambda)\le\lambda V$.

For comparison, using the initial labels alone leaves an expected
$\rho(1-q)\int e^{-q\rho W(x)}\,dV_x$ points undecided by monotonicity. The necessary number of additional questions for exact recovery in the sense above has expectation at least $(1-q)D(\rho)$. With an additional budget $B$ and exhaustion counted as a failure, add at most $\mathbb E Q/(B+1)$ to any full-label failure bound, by Markov's inequality for the integer $Q$. No independence of error and exhaustion is needed.

## A finite bound on a conformal Einstein cylinder

Use the entire open window $0<t<\pi$ with unit spatial three-sphere, and write
$$
 g=\Omega^2(-dt^2+d\chi^2+\sin^2\chi\,d\omega_2^2),\qquad
 0<m\le F=\Omega^4\le M.
$$
Take smooth $\Omega$ and use polar distance $\chi$ from the north pole. The far set $t>\chi$ is the future of the bottom pole in the extension of the conformal diagram. Its complement up to null sets is the past of the top south pole. The slice is $t=t_0$ with $0<t_0<\pi$. The apices lie outside the window. Every cap below the slice is complete. Only the label recovery uses events above the slice.

Take $\Omega$ rotationally symmetric for round cuts. In the slice normalisation the other future null normal is $\Omega^{-1}(\partial_t-\partial_\chi)$. Differentiating the logarithm of the area density $\Omega^2\sin^2\chi$ gives
$$
 \theta_-=\Omega^{-1}\big[-2\cot t_0+2(\partial_t-\partial_\chi)\log\Omega\big]
 \quad\text{at }t=\chi=t_0.
$$
At $t_0=\pi/2$ one can choose $\log\Omega=\pm a(t-\chi)$ near the cut, with $a>0$ and a smooth cutoff supported away from the poles. The two signs occur even though $\Omega=1$ all along the horizon. This example imposes no field equations.

For a far point $x=(t,\chi,\omega)$ the witness region is the interval from the bottom pole to $x$. In spatial polar normal coordinates the spherical metric is bounded above by the Euclidean one. The flat interval from the origin to $(t/2,\chi\omega/2)$ lies in the witness region, since the midpoint can reach $x$ along the radius. All spatial radii in that interval are at most $\pi/2$, so the spherical volume factor $(\sin r/r)^2$ is at least $4/\pi^2$. The flat interval volume is $\pi(t^2-\chi^2)^2/(24\cdot16)$ by integrating two half-cones in the rest frame. Thus
$$
 W(x)\ge c(t^2-\chi^2)^2,\qquad c=m/(96\pi).
$$
For the near side reflect time and interchange poles, giving the same bound in $(\pi-t,\pi-\chi)$. The conformal factor need not be symmetric under this reflection.

Setting $u=t-\chi$ on the far side gives $t^2-\chi^2\ge 2\chi u$. Integrating $\exp(-4\lambda c\chi^2u^2)$ over $0<u<\infty$, then using both sides, gives
$$
 D(\lambda)\le L\sqrt\lambda,\qquad
 L=\frac{2\pi^{3/2}M}{\sqrt c}\int_0^\pi\frac{\sin^2\chi}{\chi}\,d\chi,
 \qquad
 \boxed{\mathbb E Q\le 2L(1-\sqrt q)\sqrt{\rho}} .
$$
One may also use the trivial upper bound $(1-q)\rho V$. For fixed $q>0$ the initially supplied labels themselves cost $q\rho V$ on average. Setting $q=0$ achieves the square-root bound on **all** labels requested. If the window ends on a spacelike face cutting through one of the two witness regions, the interval bound can fail.

## Why the exponent is sharp for exact monotone recovery

For a far point $x$ let $r$ be a possible predecessor's polar radius, $\alpha$ its angular separation from $\omega$, and $d$ its spatial distance from $x$. Its time $s$ must satisfy $r<s<t-d$. Thus $r+d-\chi\le u$ and the allowed duration is at most $u$. By the spherical cosine rule,
$$
 \sin r\sin\chi(1-\cos\alpha)
 =\cos(r-\chi)-\cos d\le d-|r-\chi|\le u.
$$
The allowed directions subtend solid angle at most $2\pi u/(\sin r\sin\chi)$. Integrating with the spherical volume factor gives $W\le4\pi M u^2/\sin\chi$. In the belt $\pi/4\le\chi\le\pi/2$ set $C=4\pi\sqrt2 M$. If $C\rho\ge1$, integrate the probability of minimality over $0<u<1/\sqrt{C\rho}$ in this belt. Since $\sin^2\chi\ge1/2$ there,
$$
 (1-q)D(\rho)\ge (1-q)\frac{m\pi^2}{2e\sqrt C}\sqrt\rho .
$$
The upper and lower bounds have the same density exponent. The lower bound counts only the missing labels which any exact procedure using monotonicity alone must request.

## The cost relative to compulsory questions

For a fixed smooth conformal factor the ratio of the expected number asked to the expected number compulsory tends to $2/(1+\sqrt q)$ for fixed $0\le q<1$. This does not say the protocol is optimal. The calculation below also explains why information along the length of the generator enters the coefficient.

At fixed $0<\chi<\pi$ and $\omega$, as $u\downarrow0$,
$$
 \frac{W(\chi+u,\chi,\omega)}{u^2}\longrightarrow
 b(\chi,\omega)=\frac{\pi}{\sin\chi}
 \int_0^\chi F(r,r,\omega)\sin r\sin(\chi-r)\,dr .
$$
Indeed for fixed $0<r<\chi$, set $v=d-(\chi-r)$. For small enough $u$ the available range is $0<v<u$ and the time interval is $r<s<r+u-v$. The angular element after changing from $\alpha$ to $d$ is $\sin d\,dd\,d\varphi/(\sin r\sin\chi)$, with $\varphi$ the azimuth. The directions approach $\omega$, and the triangle in $(v,s)$ has area $u^2/2$. Each fixed $r>\chi$ eventually contributes zero. The solid-angle bound above dominates the radial integrand after division by $u^2$ by $2\pi M\sin r/\sin\chi$, sufficient for dominated convergence. The reflected calculation gives the corresponding near-side coefficient with the reflected $F$.

Put $u=z/\sqrt\lambda$ in $D(\lambda)/\sqrt\lambda$. On the far side the integrand is bounded by $M\sin^2\chi\,e^{-4c\chi^2z^2}$ in $d\chi\,d\omega\,dz$, which is integrable. Its limit is $F(\chi,\chi,\omega)\sin^2\chi\,e^{-b(\chi,\omega)z^2}$. The near side works identically. Therefore $D(\lambda)/\sqrt\lambda$ has a finite strictly positive limit $d_0$. The finite bound $D(\rho r)/(\sqrt\rho\,r)\le L/\sqrt r$ now gives $\mathbb E Q/\sqrt\rho\to2d_0(1-\sqrt q)$, proving the ratio.

## Secondary literature check, 27 December 2026

The [initial search](p108.md) concerns statistical inference from the counts. For the adaptive version I checked selective sampling, disagreement regions, monotone classification on partial orders, membership queries, records and extrema, causal-set maximal elements, null boundaries, causal diamonds, Einstein cylinders and horizon labels. The searches included arXiv, web results, indexed GitHub and Zenodo and a last-month check. Recent deposits and code may be missing from those indices.

* Asking only when consistent classifiers disagree is **KNOWN**. See [Hanneke, §3.1, Meta-Algorithm 0, steps 5–6](https://jmlr.org/papers/volume13/hanneke12a/hanneke12a.pdf#page=18) for this principle in a different learning protocol. Here the class consists of all future sets on a finite order, updated after every answer.
* The connection between sequential records and final extrema is **KNOWN**. [On the probability of a Pareto record, Remark 1.4](https://www.cambridge.org/core/journals/probability-in-the-engineering-and-informational-sciences/article/on-the-probability-of-a-pareto-record/8E3DFE944DEA9F45F4B716F39EAFB446) gives the exchangeability identity for independent vectors. The Poisson identity above is the corresponding calculation for two sides of a causal order.
* [Rideout and Zohren, §4.1.2, (23)–(24)](https://arxiv.org/pdf/gr-qc/0606065#page=12) already find square-root growth of the expected number of maximal events in the future domain of dependence of a three-ball in flat spacetime. They count extrema for a proposed entropy bound. The density exponent itself is therefore no priority claim. We found no earlier example of this finite adaptive label budget and comparison with compulsory queries for the conformal cylinder.

**Update, 28 December.** [Soons and Feelders](https://ics-archive.science.uu.nl/research/techreps/repo/CS-2014/2014-001.pdf#page=10) already use the random choice rule. For an observation that stops at the slice see the [sharp past-window calculation](refadapt.md) and [independent check and references](adaptfinal.md). The missing question is how many queries suffice for the sign alone.
