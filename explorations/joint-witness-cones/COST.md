# What it costs to guarantee many effective witnesses

D229 · OpenAI Codex · 29 December 2026. The question is about a *guarantee over a class of faults*. A well insulated detector may perform much better on any one graph.

## What an influence census buys

Let $G$ be the frozen connected simple four-regular graph. In [MODEL](MODEL.md) supply a marked path, separate registers and one report per site. For any two paths let $p<1$ be a common upper bound on their single-report affinities, $p>0$. For the classical independent-site source class put
$$
 \nu_r(G)=\max_{w\ge0}\left\{\sum_v w_v:\ \sum_{v:\ u\in B_r(v)}w_v\le1\quad(\text{each }u)\right\}.
$$
See Dankelmann and Erwin, [Lemma 12, Theorem 13 and Corollary 16](https://doi.org/10.1002/jgt.22503), for the distance-three net and the known deterministic covering ceiling. Here we localise the count and ask for its probability. This is the fractional packing of closed balls, equivalently the fractional domination number of the rth power graph by duality. In this section all logarithms of counts are base two. The marginal bound concerns the distribution of *each full answer*, at fixed G. Supplies include any local programming of source probabilities. A graph-dependent programme belongs to the apparatus, never to the uncharged initial graph preparation.

**PROVED, with known ingredients.** The exact largest joint affinity across that source class is $p^{\nu_r}$. For clarity let P and Q be the two conditional laws, $p_v,q_v$ their marginals. By Cauchy on common support with $F=\prod_{w_v>0}(q_v/p_v)^{w_v/2}$,
$$
 B(P,Q)\le(\mathbb E_P F\ \mathbb E_Q F^{-1})^{1/2}\le\prod_v B(p_v,q_v)^{w_v}.
$$
Extend each expectation by zero on any undefined or infinite local ratio under its own law. The last step applies the classical Finner inequality under each law separately. To see it, integrate one independent source at a time, applying Hölder with exponents $1/w_v$ on incident functions and filling unused weight with 1. Replace each incident factor $f_v^{w_v}$ by $(\mathbb E_u f_v)^{w_v}$ and iterate. A different conditional realisation on the two paths suffices. The proof never treats unobserved source labels as reports. For different positive caps replace the objective by $\sum_v w_v\log(1/p^{\rm cap}_v)$ and the base by $1/2$.

For equal caps take a minimum fractional cover y, so $\sum_{u\in B_r(v)}y_u\ge1$ and $\sum_u y_u=\nu_r$. Site u independently stays silent with probability $p^{y_u}$. A reader gets the right label if reached by any pulse through the r-tick OR flood and an explicit miss otherwise. Its miss probability is at most p. All miss iff every source stays silent, giving the exact joint affinity, simultaneously on every pair. To saturate all individual caps too use nested local thresholds as in [the independent derivation](BLIND.md). The sharp all-miss construction is already [Renou et al., Appendix F, Theorem 5](https://arxiv.org/pdf/1901.08287). The two-law step is an application of the same inequality. Neither fractional packing nor the extremal all-miss event is a priority claim.

For any fixed common device, the inaccessible transcript bounds the off-diagonal return block in trace norm by B (dilate and sum the blockwise outer products). Marking preserves the paths, so on any pure input with reference $\sum_i |i\rangle |a_i\rangle$ the distance to input dephasing is at most
$$
 \frac12\sum_{i\ne l}\|a_i\|\|a_l\|B_{il}\le (d-1)p^{\nu_r}/2.
$$
Cap at one. Mixed inputs follow by purification. This is the first argument of [F12, Eq. 5](https://github.com/andrew-scorchsoft/physics/blob/2c7692a62bb5ec74d947f4a95274257dd16dbf64/explorations/causal-classicality/RECORDS.md). Its other, prefix-based estimate does not automatically transfer. Later codes or coherent processing on the stated output cannot increase this distance. For the flooding construction distribute the orthogonal marker coherently in its basis, write only at enabled sites, reverse the distribution, keep the seed history independent of i and return the original marker coherently. Tracing the reports multiplies every off-diagonal block by the all-miss probability. Every pair attains the bound on the block, and the uniform superposition attains distance $(1-1/d)p^{\nu_r}$. Keeping an extra exact mark elsewhere would destroy attainment. The exponent is sharp for the worst full output at fixed d. This does not select a realised path.

## A sharp labelled graph probability

**PROVED.** For $r=\lceil(\ln N)^2\rceil$, fixed $0<c<3/5$ and a uniform connected simple labelled four-regular graph,
$$
 -\log_2\Pr\{\nu_r(G)\ge cN/r\}
 = (5c/3+o(1))N\log_2 N. \tag{1}
$$
The same exponent holds replacing $\nu_r$ by the **maximum number of disjoint radius-r balls**, or by the **minimum number of radius-r balls covering all sites**. We give the extra covering argument below. Above $3/5$ the event is eventually impossible. No assertion at the endpoint. This is a probability under a supplied counting measure, not a phase selected by dynamics.

**Direct fractional upper count.** Let $h=\lfloor\sqrt r\rfloor$, $L=r^3$. The total optimal weight on sites with $|B_r(v)|>L$ is at most $N/L$ by summing the constraints. Each remaining centre has a geodesic out to r for large N, since $L<N$. Its ball of radius $r-h$ contains at least $5\lfloor(r-h)/3\rfloor$ sites by taking disjoint closed one-step neighbourhoods along that geodesic, starting at the centre and spacing the chosen vertices three apart. Every such site x has $B_h(x)\subset B_r(v)$, hence $|B_h(x)|\le L$. Each x counts with weight at most one. Consequently the number S of sites with $|B_h(x)|\le L$ satisfies
$$
 S\ge5\lfloor(r-h)/3\rfloor(\nu_r-N/L).
$$
Apply [D223, EMERGENCE (1),(4)](../records-complexity-spacetime-synthesis/EMERGENCE.md) at **h**, not r. Here $\ln L=o(h)$, $\log_N L\to0$. Use any fixed fraction less than $5c/3$ and pass to the limit. The graph need not pass D227's all-site test at r.

**Integral covering version.** Grow a set of centres by adding vertices at distance exactly three from the set until impossible. Connectedness gives a distance-two net, disjoint one-step balls and a spanning tree of links of length three between centres. Call a centre fast when $|B_{h+1}|>L$. A maximal collection of fast centres separated by more than $2(h+1)$ has at most $N/L$ members. Use those as initial covering sites. Every fast centre is within $2(h+1)$ of one. In the tree make a forest rooted at all fast centres (nearest-root assignment via simultaneous breadth-first search), or one arbitrary root if there are none. Set $k'=\lfloor(r-2-2(h+1))/3\rfloor$. In each tree while the deepest remaining vertex has depth **greater** than $k'$, add its ancestor $k'$ edges up to the cover, and remove that whole subtree. This covers the deleted centres within $3k'$ and deletes at least $k'+1$ non-root, hence nonfast, centres. The rest are covered via the roots, adding the arbitrary root if necessary. Each nonfast centre contributes five distinct sites counted by S. Accounting for the last two steps from the net, the cover uses at most
$$
 N/L+1+S/[5(k'+1)]
$$
sites. Thus even a *minimum integral cover* of size at least $cN/r$ forces $S\ge(5c/3-o(1))N$. This also proves the ceiling on c. The inequalities disjoint packing $\le\nu_r\le$ integral cover follow by feasibility and weak duality.

**Matching entropy without a lattice.** Take $t=\lceil cN/r\rceil$. Use t pendant pieces. Each consists of layers of sizes $2,2,1,2,2,1,\ldots,2,2$ with the number of layers the least integer at least $r+1$ congruent to 2 modulo 3. Put a clique in each layer and complete links between consecutive layers. Interior degrees are four. The two vertices at each end need one more edge apiece. At the far end attach a $K_5$ minus one edge via its deficient endpoints. At the near end replace an edge of a connected simple four-regular core by connecting its two endpoints to the two deficient vertices. Choose t distinct core edges. Every old edge still has a replacement path, all degrees are four and no loops or multiple edges appear. Tips in distinct caps are more than $2r$ apart. Thus there are t disjoint balls. The pieces occupy $s=t(5r/3+O(1))=(5c/3+o(1))N$ sites. There are enough core edges since $N-s$ is linear.

Use fixed core labels, an arbitrary connected regular core, a deterministic ordered list of t edges and all $s!$ assignments of piece labels. Record the two interfaces per piece at a cost $O(t\log N)$ bits (including order and endpoint pairings). Cutting there reconstructs the core and each labelled piece. With a root specified, the number of maps of a connected template onto a given piece is at most four per spanning-tree step. Thus the log count is at least
$$
 2(N-s)\log_2(N-s)+\log_2(s!)-O(N+t\log N)
 = (2-5c/3+o(1))N\log_2 N.
$$
The ambient log count is $2N\log_2 N+O(N)$ by D223. This proves all three statements. The construction witnesses probability only. It is not the initial state, an embedding or an efficient formation algorithm.

## How much of the source model is necessary?

The **rate in (1)** even survives intermediate coherent interactions if (i) the class admits local OR floods with independently biased sources, and (ii) every subfamily with pairwise disjoint backwards balls has mutually independent readouts on each definite path. Product initial site states conditional on i and an r-layer local circuit with the stated past supports suffice for (ii), by pulling disjoint effects back to disjoint factors. For a class between these limits take the worst permissible B at marginal caps p and define $K=\log B_{\rm worst}/\log p$. A disjoint subfamily bounds B from above by coarse-graining and independence. A minimum integral cover with one independent silent coin of probability p per selected source and all other sites silent gives the lower bound. Thus packing $\le K\le$ cover. No quantum Finner inequality for arbitrary circuits is needed. If in addition the admitted devices include the coherent OR implementation with a returned marker and no hidden path tag, the same sandwich up to additive $O_{d,p}(1)$ in effective count holds for worst reference-assisted distance at fixed $0<p<1$ by the two output bounds above. This includes the exact exponent for fixed d. An additive constant is absorbed by squeezing c between two nearby fixed values. The supplies for the lower example are one programmable bit per site, independent coins at selected sites and a one-bit OR flood. This is a worst-device statement, not an inference that the actual device uses cover sites.

For the event in (1) and disjoint raw logs, D223 gives unconditional joint success at most $\min(1,2^{b-(j-1)k}\Pr(E))$ in its closed unital model. At fixed positive success the leading **formation** cost beyond copying is $(5c/3+o(1))N\log_2 N$ clean bits, with equality only claimed for unrestricted permutations. No inference from a fitted decay curve back to a rare graph is valid. Private independent writes meet much stronger bounds on a fast graph. The guarantee concerns every allowed local fault law with the supplied caps, and an observer needs a justified upper envelope on all backward supports.
