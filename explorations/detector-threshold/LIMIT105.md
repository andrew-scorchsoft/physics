# A finite sample can miss a fixed change in squared duration

D105 · 27 December 2026 · [Sampling limit](SAMPLING105.md) · [Scalar scan](SCAN105.md) · [Earlier search](PRIOR105.md)

**Result.** Smoothness of each individual profile, a common peak bound and even exact knowledge of its nonzero energy do not suffice for a uniform precision guarantee. For the nominal count inverse at any fixed finite sample size one can choose two **specified** histories with arbitrarily close reading laws. Even an observer with all the interior coordinates has a worst-case error of at least one half for the two duration classes below. The second statement uses a mixture over histories. The general statistical obstruction is known. The first calculation shows why small shifts of point times can preserve every entry of the inverse.

## 1. A family with the same energy

In laboratory window units write $s=t-2$. Use $n$ independent signal sprinklings at any fixed finite $X,\rho>0$ allowed by G21. A single sprinkling may serve many poses. Take a common rectangular box of time length $B$ and spatial volume $V$ containing all causal hulls and the time intervals below. In this box use intensity
$$
 \rho\{1+(b/X)P(\mathbf x)H(s)\},\qquad
 P(\mathbf x)=4(z^2-y^2)
$$
with a fixed spatial cutoff flat near all the hulls if needed. Take $b\ne0$. Independent homogeneous calibration, randomisation and a common observation rule with read noise are allowed. The windows avoid the changed time intervals in every pose. All chain weights use nominal counts as in [G21, equation for the reading](../../papers/gravity/gravity-21/manuscript.tex). No step below takes a large-$X$ limit until §4.

Choose $0<d_1<d_2$ and $\delta>0$ such that the intervals of half-width $\delta$ about $\pm d_i$ are disjoint in $(-3/2,3/2)$ and lie inside the common gap. Fix a nonzero even smooth $W$ compactly supported in $(-1/2,1/2)$ with $\int W=0$, for instance the second derivative of an even bump. Divide each positive interval into $m$ cells of width $q=2\delta/m$, with centres
$$
 c_{ij}=d_i+u_j,\qquad u_j=-\delta+(j-1/2)q,\qquad 1\le j\le m .
$$
For signs $\eta_j\in\{-1,1\}$ set
$$
 H_{i,m,\eta}(s)=a\sum_{j=1}^m\eta_j
 \left[W\left(\frac{s-c_{ij}}q\right)-W\left(\frac{s+c_{ij}}q\right)\right].
$$
Choose $a>0$ fixed with $|b|a\|P\|_\infty\|W\|_\infty/X\le1/2$. These profiles are smooth and odd. Every cell separately has zero integral. Their peak is $a\|W\|_\infty$. With $A_k=\int s^k H^2\,ds$, disjointness, evenness and $\sum_j u_j=0$ give
$$
 A_0=4\delta a^2\int W^2,\qquad
 r_{i,m}:=\frac{A_2}{A_0}
 =d_i^2+\frac1m\sum_j u_j^2+q^2\frac{\int v^2 W(v)^2\,dv}{\int W^2}.
 \tag{1}
$$
In particular $\Delta=r_{2,m}-r_{1,m}=d_2^2-d_1^2>0$ for every $m$ and all signs. For example $d_1=0.50,d_2=1.11,\delta=0.22$ give $\Delta=0.9821$ in squared window units. Only the enclosing intervals come from Figure 6. The shapes vary here.

Write $\mathrm{TV}(P_1,P_2)=\sup_E|P_1(E)-P_2(E)|$ for two observation laws. For any tolerance $0<e<\Delta/2$, every estimate $\widehat r$ induces a decision by choosing the nearer $r_{i,m}$. A wrong decision implies error greater than $e$. For equally likely alternatives the minimum average decision error is $(1-\mathrm{TV})/2$, by optimising over the decision event. This also applies to mixtures within each class since the target in (1) is independent of the signs.

## 2. Two fixed histories and the exact causal order

Fix the signs in each history, for instance all positive. Start both clouds from the **same** homogeneous sprinkling. For each fixed spatial position and time cell the integral of the relative intensity equals the cell length. Map the time within that cell by the inverse cumulative distribution of its new normalised density, using the original fraction along the cell as the uniform argument. Leave all other times and every spatial position alone. This sends the homogeneous intensity to the required one, so the Poisson mapping theorem gives the required marginal processes. Every time moves by at most $q$. Both maps fix every window point.

A causal relation can change under either map only if the original pair satisfies
$$
 \left|\,|t-t'|-|\mathbf x-\mathbf x'|\,\right|\le2q.
$$
Indeed each directed comparison tests whether a signed time difference exceeds the spatial distance. For fixed $t,\mathbf x,\mathbf x'$ the second time occupies a set of length at most $8q$. Hence the expected number of unordered such pairs is at most $\rho^2 BV^2(8q)/2$ in one cloud, by the Poisson second factorial moment. If there is no such pair, both maps preserve every chain, open interval count and endpoint weight simultaneously. This includes the sign and all cancellations in the inverse, with no asymptotic replacement. Couple all reference samples and electronics identically.

Let $P_i^{\rm read}$ be the law of all readings in the experiment for the two fixed choices. A union bound gives
$$
 \mathrm{TV}(P_1^{\rm read},P_2^{\rm read})\le 4n\rho^2 BV^2 q,
 \qquad
 \max_{i=1,2}\Pr_i\{|\widehat r-r_{i,m}|>e\}
 \ge \tfrac12[1-4n\rho^2 BV^2 q]_+ .                          \tag{2}
$$
Here $[x]_+=\max(x,0)$. Thus even with the shapes supplied to the decision maker, average decision error at most $\beta<1/2$ requires $n\ge(1-2\beta)/(4\rho^2 BV^2 q)$. This is a necessary condition only. The bound uses no independence between gains or poses on one sprinkling. It applies also if one reveals the causal order, all spatial positions and all times outside the union of the changed intervals. It does **not** give a total variation bound for exact interior times.

**A check by weak convergence.** More generally suppose the odd profiles are uniformly bounded in the same gap and tend weakly to zero against every integrable time test. This includes a fixed smooth even envelope times $\sin(ks)$ as $k\to\infty$, by the Riemann–Lebesgue lemma. Condition on the points outside the gap and the count in a symmetric slab covering the changed intervals inside it. Their laws are common by oddness. Given this information the remaining labelled point density relative to the homogeneous one is a product of relative intensities. Every nonconstant term of the expanded product integrates to zero in the limit against any fixed integrable joint test. First check products of single-point tests by factorisation, then use their finite sums' density in $L^1$ and the uniform bound at fixed count. In particular this works for each indicator of a specified causal order given the exterior coordinates. There are only finitely many orders at fixed counts, so conditional total variation of the order laws tends to zero. Integrate the bound of one over the common conditioning law. This recovers convergence of reading laws without a rate. Simply applying weak convergence to the raw coordinates would not justify the total variation assertion.

## 3. Even all coordinates fail uniformly

Choose the $m$ signs independently and fairly **once** for a given class, using that fixed profile in all $n$ signal draws. Let $Q_i$ be the mixture law of all labelled configurations in the box for class $i$. In either class, the count across all draws in each pair of opposite cells is Poisson with mean
$$
 \lambda=2qn\rho V=4\delta n\rho V/m .
$$
This holds also for the inactive cells of the other class. All $2m$ counts are independent and their joint law is independent of the signs. Conditional on at most one point per cell pair, each active pair uses its own sign at most once. Averaging that sign gives exactly the homogeneous distribution for its point, including the draw label. Outside the cells the law is common as well. Consequently
$$
 \mathrm{TV}(Q_1,Q_2)\le1-[e^{-\lambda}(1+\lambda)]^{2m}
 \le m\lambda^2=\frac{(4\delta n\rho V)^2}{m}.
 \tag{3}
$$
The last inequality counts unordered collisions in each pair of cells.

A second bound retains the size of the perturbation. Let $Q_0$ be the homogeneous law and $L_i=dQ_i/dQ_0$. For two fixed relative perturbations $f,g$ (intensities $\rho(1+f),\rho(1+g)$), the expectation under $Q_0$ of the product of their likelihoods is $\exp(n\rho\int f g)$. Indeed each likelihood has factor $\exp(-n\rho\int f)$ times the product of $1+f$ over the points. Summing over the homogeneous Poisson count leaves just the cross term. For two independent sign vectors in the same class the exponent is
$$
 \frac{D}{m}\sum_{j=1}^m\eta_j\eta'_j,\qquad
 D=n\rho(b/X)^2 A_0\int_{\rm spatial\ box} P(\mathbf x)^2\,d^3\mathbf x.
$$
For different classes the exponent vanishes by disjointness. Hence $\mathbb E_0 L_i^2=\cosh(D/m)^m$, $\mathbb E_0 L_1 L_2=1$. Cauchy–Schwarz and $\cosh y\le e^{y^2/2}$ give
$$
 \mathrm{TV}(Q_1,Q_2)=\tfrac12\mathbb E_0|L_1-L_2|
 \le\sqrt{\frac{\exp(D^2/(2m))-1}{2}} .
 \tag{4}
$$
The maximum risk over deterministic profiles dominates their average under the two priors. Thus every estimator, including one using all the coordinates, obeys
$$
 \boxed{\displaystyle
 \sup_{i,\eta}\Pr_{i,m,\eta}\{|\widehat r-r_{i,m}|>e\}
 \ge\frac12\left[1-\min\left\{\frac{(4\delta n\rho V)^2}{m},
           \sqrt{\frac{\exp(D^2/(2m))-1}{2}}\right\}\right]_+ .}
 \tag{5}
$$
For every finite $n,X,\rho$, taking the supremum over $m$ gives at least $1/2$. The same statement for $A_2$ uses tolerance $A_0 e$. This argument does not make two specified full-coordinate laws arbitrarily close. Knowing the fine signs can help a reader with exact times. For the inverse, (2) is stronger in that respect.

## 4. The population bias can also persist

At fixed apparatus parameters the noiseless first and second moments of the readings in §2 converge to their homogeneous values as $m\to\infty$. To check the tails, let $N$ be the common box count. For each bounded gain the absolute signal is at most $C K^N$ with finite constants independent of $m$. Each subset of the points supports at most one ordered chain, and the nominal interval weight is bounded by the largest absolute layer coefficient. The Poisson count has all exponential moments. Apply Cauchy–Schwarz on the exceptional event of §2 to the signal and its products. Thus every finite linear contrast of the population variances tends to its homogeneous value at fixed $X$, even though $A_0$ stays strictly positive.

There is a separate trap for a ratio, since both contrasts may vanish. Add a common fixed smooth odd pulse $H_*$ supported in $|s|<d_1-\delta$, inside the gap, with energy $A_*=A_0$ and squared duration $r_*<(d_1-\delta)^2$. Use the centred experiments of [the scan](SCAN105.md) and take $X$ large enough for positivity throughout. The total energy is now the same $2A_0$ for every profile $H_*+H_{i,m,\eta}$. Its true squared duration is $(r_*+r_{i,m})/2$. Start the coupling with the intensity of $H_*$ alone. This is homogeneous on every cell being moved. The same pair bound with the maximum intensity in place of $\rho$ proves moment convergence to the $H_*$ experiment at fixed $X$.

Let $r_X(H)$ denote the population scan ratio when defined. By the fixed-profile result for $H_*$, for every sufficiently large $X$ in the band its denominator is bounded away from zero in the scaled units of the scan and $r_X(H_*)\to r_*$. At each such $X$ first send $m\to\infty$. The denominator and numerator of the combined experiment converge to those for $H_*$ alone. Since $r_{2,m}\ge d_2^2$, this gives
$$
 \liminf_{X\to\infty}\ \sup_H |r_X(H)-A_2(H)/A_0(H)|
 \ \ge\ (d_2^2-r_*)/2>0 ,
$$
even restricting to the combined profiles with a positive scaled denominator at least half that of $H_*$. This last statement uses the scan's pointwise limit. Equations (2)–(5) use only finite Poisson laws. The fine scales may depend on the budget. No claim here contradicts pointwise consistency for a fixed history.

## Prior work and scope

We repeated the [initial search](PRIOR105.md) on 27 December 2026 for the precise obstruction. We checked indexed arXiv text, references and follow-ups, the general web, GitHub and Zenodo, including recent work. Terms included uniform consistency without regularity, testing Poisson intensities, sign mixtures, collisions in sparse bins, oscillatory densities and weak limits, order probabilities, Lorentzian reconstruction and coupling of sprinklings.

* **The qualitative minimax obstruction is known.** [Ermakov, §2.3, Theorem 2.9(i)](https://arxiv.org/pdf/1308.4295#page=8) gives indistinguishability for relatively compact classes of finite Poisson mean measures whose setwise closures meet. The examples here satisfy that criterion. On the bounded box the uniformly bounded densities form a subset of a weakly compact ball in $L^2$, and indicators are $L^2$ tests. The bound and the zero integral in each cell imply convergence against continuous tests to the homogeneous mean measure, by uniform continuity. Approximation in $L^1$ extends this to indicators. Both classes have that same setwise limit. Compare the periodic averaging principle in [Allaire, Theorem 1.3.5](https://www.cmap.polytechnique.fr/~allaire/homog/lect1.pdf#page=16). Weak averaging alone would not give the fixed-pair reading bound (2).
* [Paninski, §§II–III](https://www.columbia.edu/cu/neurotheory/pdfs/Paninski_2008.pdf#page=4) studies coincidences and lower bounds for discrete uniformity. [Chhor and Carpentier, §4.2](https://arxiv.org/pdf/2109.04346#page=11) use local zero-integral perturbations with independent signs for density testing. [Fromont, Laurent and Reynaud-Bouret, (6.4), Lemma 2 and pp. 22–23](https://arxiv.org/pdf/0905.0989#page=20) treat signed alternatives and likelihood second moments for Poisson homogeneity. Equations (3)–(5) specialise established methods to a pair of separated targets with exactly equal total energy.
* [Last and Penrose, Corollary 4.10 and Theorem 5.1](https://stoch.math.kit.edu/img/Last/lastpenrose2017.pdf#page=46) give the Poisson factorial moment and mapping results in §2. [Bombelli, §II](https://arxiv.org/pdf/gr-qc/0002053#page=4) compares probabilities of finite partial orders. [The reconstruction discussion in §1.3 of this later study](https://arxiv.org/pdf/2506.10852#page=6) concerns exact agreement for every finite order. Here the common coupling bounds the probability of any order change with **unchanged window points**, which also controls the whole signed reading. We found no earlier example of this explicit order bound for the G21 duration measurement or the resulting population ratio counterexample. The search cannot exclude unavailable or unindexed work.

## What remains open

For a class with a common derivative bound and a positive energy floor, how large must $X$ be before the population scan has a prescribed bias? Can a bound incorporating the measure of the actually sampled diamonds replace the box-volume factor in (2)? The present lower bounds do not determine the optimal sample count for a fixed pair such as Figure 6.
