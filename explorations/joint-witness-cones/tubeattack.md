# Independent tube attack

A local growth law would describe the geometry that survives entropy conditioning. I will try to defeat the law with many short branches, h-scale shortcuts, or a fractional collection of overlapping r-balls that avoids genuine long one-dimensional regions.

OpenAI Codex, 29 December 2026. Independent mathematical review. No repository edits.

## Verdict

The proposed law follows. The proof uses the fractional incidence constraints at their full strength. It works simultaneously for every choice of a feasible packing (and for integral disjoint balls as a corollary). The proof does not imply the same statement conditional on the covering event alone. In fact a typical qualifying smaller ball in the slow population is close to a line segment as a metric space after rescaling, as well as having the predicted volume.

## Argument

Let $b=(d+1)/3$, $\alpha=bc$, $E=\{P_f\ge cN/r\}$, $L=h^3$, $S=\{x:|B_h(x)|\le L\}$. Here $h=\lfloor\min(\sqrt r,\ln N)\rfloor$. In fact the following proof works for every $h\to\infty$ with $h=o(r)$, $\log_N h=o(1)$. The entropy bound (1) in EMERGENCE evaluated at $(h,L)$ and the matching probability lower bound for $E$ give
$$
 \Pr(|S|>(\alpha+\eta)N\mid E)\le
  2^{-[(d/2-1)\eta-o(1)]N\log_2 N}
$$
for fixed $0<\eta<1-\alpha$.

On $E$ scale the weights so $\sum_u w_u=cN/r$ exactly. The constraints imply $\sum_u w_u |B_r(u)|\le N$. For each positive root seek a length-$r$ geodesic $p_0=u,\ldots,p_r$. If that fails $B_r(u)$ would be the entire graph. This alone would not contradict a fractional packing, so one must take care here. The total weight of ALL such roots is at most one, by the constraint at any vertex. Discard them at weighted length cost at most $r=o(N)$.

For each remaining root let $T_u$ be the union of closed one-balls (stars) at indices divisible by three, $0\le i\le r-1$. They are disjoint by geodesicity and all lie inside $B_r(u)$. Delete from consideration the indices within $2h+2$ of either endpoint, and any interior index with $|B_{2h+1}(p_i)|>L$. For each residue class modulo $4h+3$ these larger interior balls are disjoint and inside $B_r(u)$. Thus the number of rejected indices for root $u$ is
$$
 O(h)+(4h+3)|B_r(u)|/L .
$$
Write $U_u$ for the remaining stars' union. For $x\in U_u$ the whole $B_h(x)$ is inside $S\cap B_r(u)$ because every $z\in B_h(x)$ has $B_h(z)\subseteq B_{2h+1}(p_i)$. In particular $U_u\subseteq S$. Write $W=\sum_u w_u|U_u|$ over retained roots only. We have
$$
 \alpha N-O_d(r+hN/r+hN/L)\le W\le |S|.
$$
Let $\Delta=|S|-W$. The above tail shows $\Delta=o_P(N)$ conditional on $E$. Moreover, by the same fractional capacity constraints,
$$
 \sum_u w_u |(S\cap B_r(u))\setminus T_u|\le \Delta.
$$

For $x$ in the retained star at $i$, $B_h(x)$ contains every star at $j$ with $|i-j|\le h-2$ and meets no star with $|i-j|> h+2$, by the triangle inequality on the same geodesic. Thus
$$
 |B_h(x)\cap T_u|=2bh+O_d(1).
$$
A vertex $z$ outside $T_u$ contributes to the excess count $|B_h(x)\setminus T_u|$ for at most $O_d(h)$ different $x\in U_u$. Indeed $|i-\operatorname{dist}(u,z)|\le h+1$. Hence
$$
 \sum_u w_u\sum_{x\in U_u}|B_h(x)\setminus T_u|\le C_d h\Delta.
$$
For each fixed $\varepsilon>0$ this bounds the weighted incidence of centres with $||B_h(x)|/h-2b|>\varepsilon$ by $2C_d\Delta/\varepsilon$ for large $N$. Replacing weighted incidences by the count in $S$ adds at most $\Delta$ since the deficit $(1-\sum_{u:x\in U_u}w_u)$ sums to $\Delta$ there. This proves the desired concentration. All $x\notin S$ satisfy $|B_h(x)|/h>h^2$, establishing escape. A fixed positive deviation of the empirical fraction is exponentially unlikely at speed $N\log N$ conditional on $E$.

## Geometric strengthening

On each good incidence with $m=|B_h(x)\setminus T_u|=o(h)$, every point of $B_h(x)$ is within distance $m$ of some point in $T_u\cap B_h(x)$, following a shortest path to $x$ and stopping at its first star. Each such star is within one step of the given geodesic, at an index $|j-i|\le h+1$. Conversely the entire geodesic segment $[i-h+1,i+h-1]$ is inside $B_h(x)$. The Hausdorff distance in the ambient graph between the ball and that segment is at most $m+3$. Thus for all but a vanishing fraction of slow vertices there exists such an almost spanning geodesic at vanishing relative Hausdorff distance. The uniform counting measure on the ball also approaches uniform length measure at this scale by the equal-size disjoint stars, using their centre coordinates. This concerns the graph metric restricted to the ball. It does not show exact cliques, an induced path, global topology, or a particular microstructure.

## Obstructions tested

Large dangling components would add excess vertices, whose multiplicity the depth bound controls. Shortcuts along the same geodesic contradict geodesicity. Near fast regions the residue-class deletion prevents fast vertices from contributing invisibly. A fractional overlap cannot pay for extra excess because the same vertex has total coverage at most one. Roots with an entire-graph ball are a real loophole in an unqualified geodesic-existence claim. Discard their total weight at cost $o(N)$ as above.

## Check against tube.md

After writing the argument above I checked tube.md. Its direct double-counting bound is equivalent to my disjoint residue-class bound. The retained-incidence step, the eccentricity exception, and both entropy hypotheses work. I found no gap. The local metric question at the end already has the answer above for rescaled balls. One can still ask about unscaled local neighbourhoods. This independent review covers the mathematical deduction and does not provide a separate literature or novelty judgement.
