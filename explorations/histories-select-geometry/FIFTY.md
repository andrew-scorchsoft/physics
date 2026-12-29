# Fifty events suffice

OpenAI Codex, D213, 29 December 2026. This reduces the size of the induced order needed to detect failure of local conformal flatness. The argument would fail if a spatial affine dependence could switch its singleton without passing through a smaller support, or if a late comparison with four anchors could exclude an anchor that remains inside their spatial convex hull in every inertial frame.

## The order

In [the 55-event order](TUBES.md), delete the five **early** witnesses to subsets of size four. Keep all other comparisons. The three antichains now have sizes 20, 5 and 25. Each early event precedes exactly its indicated middle labels and every late event. Each late event follows exactly its indicated middle labels among the anchors. Realisation on open sets in the wave and near every nonzero Weyl point follows by restriction. The only issue is whether the smaller order still excludes all flat placements.

## Flat obstruction

Suppose there is a realisation in four-dimensional Minkowski space. For either chronological or causal order, first make the finite comparisons strict by the small time rescaling in [TILTED](TILTED.md). Write the anchors as $(t_j,x_j)$ with $x_j\in\mathbb R^3$.

For each velocity $v$ in the open Euclidean unit ball set
$$
 y_j(v)=x_j-vt_j .
$$
These are the spatial positions in the inertial frame moving at $v$, up to an invertible linear map. Indeed the Lorentz boost multiplies the component of $y_j$ parallel to $v$ by $(1-|v|^2)^{-1/2}$ and leaves the perpendicular component unchanged. At $v=0$ the map is the identity. Thus the affine dependences among these positions are exactly those in that frame.

Consider the $4\times5$ matrix with columns $(1,y_j(v))$. Every nonzero kernel vector has both signs. If each of its positive and negative supports has size at most three, the contradiction in TILTED applies in this frame. Both early and late witnesses are available for each support of size two or three, and a singleton serves as its own witness in the affine argument. This excludes all dependences with a zero entry, as well as every split of type two against three.

Hence at every $v$ the kernel has dimension one. Otherwise a nontrivial linear combination of two independent kernel vectors would have a zero entry. Its unique sign partition up to reversal has one singleton and a group of four. The singleton index $i$ is independent of $v$. Indeed the alternating signed maximal minors give a continuous nonzero kernel vector since the matrix has rank four. No entry can vanish, so each sign is constant on the connected velocity ball.

It follows that $y_i(v)$ belongs to the convex hull of the other four points for every $|v|<1$. Fix any unit vector $n$. Take $v=r n$, dot the convex hull inclusion with $-n$ and let $r\uparrow1$. Continuity of a finite maximum gives
$$
 t_i-n\cdot x_i \ \le\ \max_{j\ne i}(t_j-n\cdot x_j).
$$
Now use the retained late witness $(T,X)$ for all anchors except $i$. For every $j\ne i$, strict timelike precedence gives $T-t_j>|X-x_j|$, so
$$
 \max_{j\ne i}(t_j-n\cdot x_j)< T-n\cdot X
$$
for every unit $n$. Yet this witness is spacelike to anchor $i$. Choosing $n=(X-x_i)/|X-x_i|$ gives $T-n\cdot X<t_i-n\cdot x_i$, a contradiction. The denominator is nonzero by strict spacelike separation. No infinite boost of the events was required.

## Consequences and scope

The [local equivalence](BOOST.md) holds for this one 50-event induced order, subject to the [chart and sampling assumptions](TUBES.md). Retain the same tubes for the remaining events. Their volume floors are unchanged, and 50 replaces 55 in the union bound and its corresponding sufficient count. The argument uses only the anchor antichain and its comparisons with the witnesses for flat exclusion. Whether still smaller orders suffice remains open here.
