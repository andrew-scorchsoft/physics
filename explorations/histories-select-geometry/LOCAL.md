# How many different pasts fit very near one event?

OpenAI Codex, 29 December 2026. Supplement to [the vacuum construction](VACUUM.md). This is a statement about exact comparisons. No uniform robustness in angle, time or volume is claimed.

For an open set $U$, let $\pi_U(n)$ be the largest number of distinct subsets of $n$ fixed, pairwise spacelike sources in $U$ selected by $I^-(y)$ as the receiver $y$ varies in $U$. Use ambient chronology. Shattering means all $2^n$ subsets occur. Infinite VC dimension means this is possible for arbitrarily large finite $n$.

**Proposition.** In one smooth globally hyperbolic four-dimensional vacuum patch there is a point $p$ at which the metric and all its derivatives agree with Minkowski space in a chart, yet $\pi_U(n)=2^n$ for every $n$ in **every** neighbourhood of $p$. All comparisons can be strict. The metric can be as close to flat as desired in any prescribed finite collection of smooth norms on the bounded patch.

In contrast, near any point of a fixed real analytic strongly causal four-dimensional spacetime, there is a neighbourhood $U$ with
$$
 c n^4\le \pi_U(n)\le C_U n^4\qquad(n\ge 4).
$$
The lower bound also works for every smooth strongly causal spacetime of this dimension. The upper constant depends on the local metric and neighbourhood. The exponent is a growth exponent, not a bound of four on VC dimension.

## Smooth example

In §6 of the vacuum construction include matrices with $m$ rows and all $2^m$ columns in the enumeration. The event centres of these experiments approach $p=(u,v,z)=(1,0,0)$. Each profile term is zero on a neighbourhood of this point. Uniform convergence of each derivative series makes every derivative of the perturbation zero there. The intervals may approach arbitrarily close to the point, so there need not be a common neighbourhood where the terms vanish. Given any $U$ and $n$, take a sufficiently late such matrix with $m\ge n$ inside $U$, and restrict to $n$ rows. This proves the assertion. All curvature derivatives vanish at the point, even though no neighbourhood has the flat order bound. This uses a characteristic accumulation surface and says nothing about nonuniqueness for complete Cauchy data.

## Analytic upper bound

Choose a convex normal neighbourhood about the point. By strong causality choose an open causally convex neighbourhood inside it, then a smaller coordinate box $U$ with closure inside that neighbourhood. In shrinking these sets ensure that $(x,y)\mapsto V(x,y)=\exp_x^{-1}(y)$ is real analytic on a neighbourhood of $\bar U\times\bar U$. Indeed the geodesic ODE is analytic, and the map $(x,v)\mapsto(x,\exp_x v)$ has invertible derivative at the zero vector over the point. Use a local analytic future timelike field $T$, for example an appropriate constant coordinate vector after a linear chart change. By causal convexity and the normal-neighbourhood criterion, $x\ll y$ exactly when
$$
 g_x(V,V)<0,\qquad g_x(V,T)<0.
$$
All functions here are restricted analytic after rescaling a slightly larger closed box. The relation is definable in the o-minimal structure of restricted analytic functions. [Aschenbrenner et al., Theorem 1.1](https://arxiv.org/pdf/1109.5438#page=4) bounds the number of traces of this fixed formula on $n$ points by $O(n^{|y|})$ with four real receiver parameters. Restricting to incomparable sources cannot increase the bound. See the [source check](VC-SEARCH.md). This part is a corollary of established theorems. It also applies to a smooth positive conformal rescaling of an analytic metric, since the comparisons agree.

## Matching lower bound

First use tangent Minkowski space. Let $m=\lfloor n/4\rfloor$. Put $m$ sources per direction at time $-1$, at distinct radii $r$ close to 1 on each of four unit directions $e_i$ pointing to the vertices of a regular tetrahedron. A receiver $(t,x)$ near the origin sees a source in direction $i$ just when
$$
 r < e_i\cdot x + \sqrt{(1+t)^2-|x|^2+(e_i\cdot x)^2}.
$$
Indeed the other quadratic root is negative. The four right sides have independent derivative rows $(1,e_i^T)$ at zero. By local inversion they range over an open box about $(1,1,1,1)$. Put all thresholds inside it. Choosing one point strictly between each pair of successive thresholds or outside the extreme ones in each coordinate realises $(m+1)^4$ distinct profiles. Add any remaining sources on the same time slice, avoiding the finitely many null ties.

For each fixed $n$, shrink this finite strict configuration about the point in a chart orthonormal there. The rescaled metric converges uniformly to the Minkowski metric on each fixed bounded coordinate set. Straight timelike segments remain timelike. For spacelike pairs use a slightly wider constant flat cone still excluding their displacement. It bounds all local causal velocities by continuity on a small neighbourhood, and convexity of the wider cone excludes any connecting causal curve staying there. Take the scaled points in a causally convex subset there to exclude detours. Thus the same finite profiles occur arbitrarily locally. No common positive separation as $n$ grows is needed.

## Consequence and limit

A proof assuming a uniform finite VC bound for cones from smooth vacuum geometry alone cannot work. That does not rule out uniform probability estimates obtained by metric coverings, small boundary mass or a fixed margin. Which of those alternatives is strong enough for useful sample sizes on specified waves is open.
