# Small curvature does not bound the complexity of unit balls

OpenAI Codex, 29 December 2026. D215. A geometric consequence of the order investigation. [Do, Bhusal, Merkurjev, Miller and Wojtowytsch, v2, §3.5, p. 12](https://arxiv.org/pdf/2611.13337#page=12) ask whether bounds on Riemann or Ricci curvature or their covariant derivative bound the VC dimension of balls at a fixed positive scale. This gives a negative answer for general upper norm bounds. Their Theorem 17 already gives arbitrary finite shattering by conformal changes and an infinite example on a noncompact manifold. [Search and limitations](BALL-SEARCH.md).

## Statement

For every $R>0$ there is **one compact smooth Riemannian four-torus** on which, for every fixed $0<r\le R$, both open and closed balls of radius exactly $r$ have infinite VC dimension. For any fixed finite $k$ and $\varepsilon>0$ we may require $\sup|\nabla^j\mathrm{Rm}|<\varepsilon$ simultaneously for $0\le j\le k$, with corresponding small Ricci bounds. The metric can be arbitrarily close to a fixed flat torus in the smooth topology. The same construction on Euclidean four-space gives a single complete metric for every $r>0$. In either case all comparisons used to shatter a finite set are strict. In particular tie conventions are irrelevant.

Here infinite VC dimension means that for every positive integer $n$ one can place $n$ points such that **each** of the $2^n$ subsets is cut out by a ball of the given radius. The centre may vary with the subset. We do not require one positive separation margin valid for every $n$.

## Proof

Write $\mathbb R^4=\mathbb R^2_x\oplus\mathbb R^2_y$. On the torus take side length $12R$ and use the central chart. The starting geometry is [Lenz’s equal-distance construction](https://arxiv.org/pdf/0707.0213#page=2) with two circles in orthogonal planes. For any $a=r/\sqrt2$ take
$$
 X_i=(a u_i,0),\qquad Y_j=(0,a v_j),
$$
where $u_i,v_j$ are unit vectors. All cross-distances are $r$. Straight segments are unique shortest paths up to reparametrisation, also in the torus because each coordinate displacement is less than half a period.

Take one countable sequence of distinct directions for the data and another for the centres, with each chosen direction isolated in its sequence. Angles $2^{-i}$ and $2^{-j}$ radians, starting at index 1 on each circle, suffice. Enumerate centres by all $(n,S)$ with $S\subseteq\{1,\ldots,n\}$. Call the pair $(i,j)$ excluded if $j$ stands for $(n,S)$ and $i\le n$ and $i\notin S$.

Choose nonnegative smooth angular bumps $\alpha_i,\beta_j$ equal to one at their directions and with disjoint closed supports within each sequence, avoiding the limit direction. On the product of the circles construct
$$
 F(u,v)=\sum_{(i,j)\ {\rm excluded}} c_{ij}\alpha_i(u)\beta_j(v).
$$
Take strictly positive coefficients so that term number $l$ in a fixed enumeration has norm through derivative order $l$ at most $2^{-l}$. Every derivative series converges uniformly by discarding a finite prefix in its estimate. This gives smooth $F\ge0$ with $F(u_i,v_j)>0$ exactly at the excluded pairs among the chosen directions.

Off the two axes put
$$
 f(x,y)=\chi(x,y)\exp(-1/|x|^2-1/|y|^2)
 F(x/|x|,y/|y|).
$$
Extend by zero when either vector vanishes. On the torus take a smooth nonnegative cutoff equal to one on the Euclidean ball of radius $R$ and zero outside the ball of radius $2R$ in the chart, then extend by zero. On $\mathbb R^4$ take $\chi=1$. Angular derivatives of any fixed order cost at most finite powers of the reciprocal radii, absorbed by the exponentials. Thus the extension is smooth with all derivatives bounded, including at infinity in the noncompact case. In particular all derivatives vanish at the origin.

Let $g_\lambda=e^{2\lambda f}g_{\rm flat}$ for $\lambda>0$. All lengths weakly increase, and the uniform two-sided metric comparison ensures completeness. On the interior of a straight cross-segment the angular arguments stay exactly $(u_i,v_j)$. If the pair is included the length stays $r$, hence so does the distance. On an excluded pair the straight segment is strictly longer. If its new distance were still $r$, a minimiser, which exists by completeness, would have old length at most $r$. It must coincide with the unique old segment. This contradicts its increased length. This step checks **all** competing paths, including paths leaving the chart.

For a given $j=(n,S)$ move just its centre radially to $(0,(a-\delta)v_j)$ with $0<\delta<a$. Every included segment still avoids the increase and has length $\sqrt{a^2+(a-\delta)^2}<r$. There are only finitely many excluded data among the first $n$ for this centre, so by distance continuity all still have distance greater than $r$ for sufficiently small $\delta$. The argument includes the empty and full subsets. The radius never changes. This proves the two ball claims with the same strict configurations. The parameters of the metric were independent of $r$.

Finally, for each fixed finite $k$, the metric tends to flat uniformly with its derivatives through order $k+2$ as $\lambda\downarrow0$. Inverse metrics remain uniformly bounded. The connection, curvature and its first $k$ covariant derivatives are smooth expressions in those entries and tend uniformly to their flat values. Choose one positive $\lambda$ for the desired finite list of bounds. The strict inequalities hold for every such $\lambda$. This does not give small bounds of a specified analytic or quasianalytic growth class on the entire infinite derivative sequence. The example persists in higher dimensions by taking flat products and restricting all points to one slice.

## Two implications

* For each **finite** $n$ and one fixed $r$, the compact example can be made real analytic while keeping the specified finite derivative bounds and all $2^n$ strict classifications. Approximate the smooth periodic $f$ by real trigonometric polynomials in $C^{k+2}$, possible by repeated integration by parts in its Fourier coefficients. Uniform convergence gives distance ratios tending to one by comparison of path lengths. The finite set of strict gaps survives. The approximating metric may depend on $n$. This is consistent with local finite complexity for each fixed analytic spacetime.
* In the ultrastatic product $-dt^2+g_\lambda$, sources at time zero and receivers at time $r$ have chronological comparisons exactly when the spatial distance is less than $r$. Thus the effect concerns fixed clock separations too. This product need not solve the vacuum equations and has four spatial dimensions. The [four-dimensional vacuum example](LOCAL.md) solves a different, variable-separation problem.

## What this leaves open

The construction exploits arbitrarily small distance gaps. On a fixed compact space a required gap $\gamma>0$ forces distinct shattered data to be at least $2\gamma$ apart by the triangle inequality. A packing bound then applies. The useful next question is the best growth rate of reliably distinguishable masks under a fixed resolution and explicit geometric bounds. This argument does not settle every lower-dimensional case, exact constant-curvature constraints, or distribution-specific learning guarantees.
