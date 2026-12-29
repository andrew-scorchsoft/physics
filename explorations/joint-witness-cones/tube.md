# The local volume seen from a typical site under a packing constraint

D229 · OpenAI Codex · 29 December 2026 · Separate mathematical note

This asks what a shorter test flood would actually see on a uniformly chosen graph conditioned to sustain many effective witnesses. A count of small balls alone leaves their growth rate undetermined.

## Prior comparisons and failure tests

I screened the web, indexed arXiv, GitHub and Zenodo on 29 December 2026 for upper tails of distance domination, fractional and disjoint ball packings, extremal diameter and conditional local profiles of regular graphs. [Erdős, Pach, Pollack and Tuza](https://www.sciencedirect.com/science/article/pii/009589568990066X) study extremal diameter and radius under minimum degree conditions. [Van der Hoorn, Lippner and Mossel, Theorems 1.1–1.2](https://arxiv.org/pdf/1904.02212) establish both an entropy rate and typical structure for a triangle constraint. [Basak and Karmakar, abstract](https://arxiv.org/abs/2610.31590) ([text inspected](https://arxiv.cnoctave.top/pdf/2610.31590)) treat upper tails of regular subgraph counts in a different degree regime. [Bordenave and Caputo, Theorem 1.6 and p. 8](https://arxiv.org/pdf/1308.5725) distinguish fixed local statistics at speed $N$ from faster deviations. [Baldasso, Pereira and Reis](https://arxiv.org/pdf/2401.00351) extend the local theory to marked graphs. I found no earlier example of the particular conditional profile below in the sources checked. This was a targeted screen with incomplete coverage.

Three pitfalls matter. A radius-$r$ ball may exceed the small-ball cutoff by orders of magnitude. Different witnesses' geodesics may coincide throughout. An excess site may lie near many points of one geodesic. The proof counts weighted incidences inside each witness's own ball and bounds their multiplicity before summing.

## Statement

Let $G$ be uniform on connected simple labelled $D$-regular graphs of order $N$, with fixed $D\ge3$ and $DN$ even. Take integer $r\to\infty$ with $r=o(N)$, $0<c<3/(D+1)$ and
$$
 b=(D+1)/3,\qquad \alpha=bc,\qquad h=\min(\lfloor\sqrt r\rfloor,\lfloor\ln N\rfloor).
$$
Use closed balls. Condition on either of the following events $E$.

* There are at least $cN/r$ disjoint radius-$r$ balls.
* The fractional packing number of radius-$r$ balls is at least $cN/r$. A feasible packing has weights $w_v\ge0$ satisfying $\sum_{v:y\in B_r(v)}w_v\le1$ at every site $y$.

**PROVED given the two counting estimates below.** As random probability measures on the compactified half-line $[0,\infty]$, under the conditional law,
$$
 \frac1N\sum_x\delta_{|B_h(x)|/h}
 \ \xrightarrow{\ \mathbb P\ }\
 \alpha\delta_{2b}+(1-\alpha)\delta_{\infty}
$$
in the weak topology. More precisely, set $S=\{x:|B_h(x)|\le h^3\}$. Then $|S|/N\to\alpha$ and, for each fixed $\epsilon>0$,
$$
 \frac1N\#\{x\in S:\big||B_h(x)|/h-2b\big|>\epsilon\}\to0
$$
in conditional probability. The remaining sites outside $S$ have ratio greater than $h^2$. For four ports the finite value is $10/3$ and its mass is $5c/3$.

## Proof

Write $a=D/2-1$. The two counting inputs are the pendant construction in [the general proof](graph_extension.md), giving $\Pr(E)\ge 2^{-[a\alpha+o(1)]N\log_2 N}$, and [D223, EMERGENCE (1),(4)](../records-complexity-spacetime-synthesis/EMERGENCE.md) at radius $h$ and cutoff $h^3$, giving $\Pr(|S|\ge\beta N)\le 2^{-[a\beta-o(1)]N\log_2 N}$ for every fixed $\alpha<\beta\le1$. Indeed $\ln(h^3)=o(h)$ and $\log_N(h^3)\to0$. Division gives $|S|\le\alpha N+o_{\mathbb P}(N)$ in the one-sided sense under $E$. No assertion about a typical graph resembling the pendant construction enters.

**Geodesic neighbourhoods.** On either event choose feasible weights with sum exactly $cN/r$, scaling down if necessary. Centres of eccentricity below $r$ have balls equal to the entire graph, so their total weight is at most one. Discard them at cost $O(r)=o(N)$ in the volume accounting. For each remaining centre $v$ choose one shortest path $z_0=v,\ldots,z_r$. Its tube $T_v$ is the disjoint union of the closed one-step neighbourhoods of $z_j$ with $j$ a multiple of three and $0\le j\le r-1$. Disjointness follows from geodesicity. Thus $T_v\subseteq B_r(v)$, $|T_v|=br+O_D(1)$ and
$$
 \sum_v w_v |T_v|=\alpha N+o(N).
$$
All subsequent sums use the retained weights. For each $v$, discard from consideration as test centres the neighbourhoods whose index is less than $3h$ from either end. This costs $O_D(hN/r)=o(N)$ weighted sites. Call the remaining set $I_v$.

There is a uniform bound $|T_v\cap B_q(y)|\le C_D(q+1)$ for any site $y$ and integer $q\ge0$. In fact all contributing indices lie in an interval of length at most $2q+2$ by the triangle inequality along the geodesic. For $x\in I_v$, $B_{2h}(x)\subseteq B_r(v)$. Double counting gives
$$
 \sum_{x\in I_v}|B_{2h}(x)|\le C_D(2h+1)|B_r(v)|,\qquad
 \sum_v w_v|B_r(v)|\le N.
$$
The second inequality sums the packing constraints. Hence discarding $x\in I_v$ with $|B_{2h}(x)|>h^3$ costs $O_D(N/h^2)=o(N)$ weighted sites, even when $r\gg h^3$. Write $J_v$ for the surviving test centres. They belong to $S$, and $B_h(x)\subseteq S\cap B_r(v)$ for each of them. In particular
$$
 \alpha N+o(N)=\sum_v w_v|J_v|\le |S|.
$$
This establishes concentration of $|S|/N$.

**Excess volume.** Define $A_v=(S\cap B_r(v))\setminus T_v$. The packing constraints, summed just on $S$, give
$$
 0\le\sum_v w_v|A_v|\le |S|-\sum_v w_v|J_v|=o_{\mathbb P}(N).
$$
This subtraction is per witness. It remains valid when different tubes overlap. If $x\in J_v$ belongs to the one-step neighbourhood at index $j$, every included block with $|k-j|\le h-2$ lies in $B_h(x)$, and none with $|k-j|>h+2$ contributes. Spacing three and the endpoint margin therefore give, uniformly,
$$
 |T_v\cap B_h(x)|=2bh+O_D(1).
$$
All other sites in this ball belong to $A_v$. The same interval bound as before yields
$$
 \sum_v w_v\sum_{x\in J_v}|A_v\cap B_h(x)|
 \le C_D(h+1)\sum_vw_v|A_v|=o_{\mathbb P}(Nh).
$$
For fixed $\epsilon>0$ any surviving incidence with ratio outside the stated window therefore costs at least $\epsilon h/2$ excess sites once $h$ is large. Such incidences have total weight $o_{\mathbb P}(N)$. The remaining good incidences have weight $\alpha N+o_{\mathbb P}(N)$ and each graph site carries at most one unit. Hence all but $o_{\mathbb P}(N)$ sites of $S$ lie in the window. Testing against continuous functions on $[0,\infty]$ proves the limit.

## Scope and open questions

The growth coefficient doubles because a typical test centre sees the geodesic in both directions. This is a statement about a specified diverging scale under a labelled counting measure. It implies neither a particular microscopic graph nor a propagation mechanism. The same proof works at any specified $h\to\infty$ with $h=o(r)$ and $\log_N h\to0$. It gives no uniform-in-scale claim. Does the same profile follow from an integral-cover event alone, where large fractional packing need not be supplied? The [independent derivation](tubeattack.md) gives a further local metric conclusion.
