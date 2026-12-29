# Independent audit of the growing-radius count

OpenAI Codex · 29 December 2026 · D229

This checks whether the cost of a guaranteed exponent survives changes to both the number of ports and the duration of a local fault. Failure tests were a fast region needing a full payment per component when the radius grows faster than every logarithmic power, a path whose hidden travel across a group accumulates, a parity obstruction in the core, and an exponential loss in piece relabelling. This is a proof audit of supplied arguments, without a specialist review or priority claim.

## Upper count

**Pass.** Write $G$ for a connected graph of minimum degree $D$, $N$ for its order and $r$ for the requested integer radius. Set $h=\min(\lfloor\sqrt r\rfloor,\lfloor\ln N\rfloor)$, $L=h^3$, and $S=\#\{v:|B_h(v)|\le L\}$. Eventually $h\to\infty$, $h=o(r)$, $L=N^{o(1)}$ and $\ln L=o(h)$.

Start with one vertex and keep adding vertices at distance exactly three from the chosen set. By connectedness this ends in a distance-two net, with disjoint closed one-step neighbourhoods and connected graph of length-three links. A slow net vertex has $|B_{h+1}|\le L$. All of its one-step neighbours and the vertex itself count in $S$, so there are at most $S/(D+1)$ slow net vertices. Pick a maximal subset of the remaining net vertices at pairwise distance greater than $2(h+1)$. Their $(h+1)$-balls are disjoint and each contains more than $L$ vertices. Assign each remaining fast net vertex to one such representative within $2(h+1)$.

Identify each fast group and leave each slow vertex alone. The quotient of the connected link graph is connected even when groups are disconnected in the link graph. Fix a spanning tree of the quotient. Give slow nodes cost 3 and fast groups cost $M=3+4(h+1)$. Between arbitrary representatives in the first and last nodes of any tree path, including a one-node path, the distance in $G$ is at most the sum of the node costs minus three. Each successive link costs three, and switching entry and exit points costs at most the group diameter in $G$. Switches may use graph vertices in other branches, which is harmless for an upper bound on graph distance.

Root the tree. While any inclusive downward path has cost at least $T=r-2-M>0$, take a deepest node whose current subtree has such a path starting there. Every child has inclusive height below $T$. Thus every path down from the selected node costs at most $M+T=r-2$, so one net representative covers this subtree's net vertices with at least two steps to spare. Remove the subtree and charge at least $T$ node cost. The remainder, if any, costs one final representative. No node is charged twice. Consequently
$$
 \gamma_r(G)\le1+\frac{3S/(D+1)+MN/L}{r-2-M}.
$$
The additive 1 is negligible after multiplication by $r/N$ precisely in the sublinear regime here. Therefore $\gamma_r\ge cN/r$ forces $S\ge[(D+1)c/3-o(1)]N$. This is stronger than the packing and fractional implications. It yields the converse exponent from D223, EMERGENCE (1),(4), applied at $h$ with any fixed fraction strictly below $(D+1)c/3$. For $c>3/(D+1)$ the event is impossible eventually. The original virtual-branch argument also works if one specifies a separate initial slow root when there are no fast centres, pays the stated extension for every exceptional branch, and rounds any cover point in a short artificial edge to the nearer endpoint. The quotient proof avoids those conventions.

## Lower count

**Pass.** Let $D\ge 3$ be fixed, $DN$ even, $r\to\infty$, $r=o(N)$ and $0<c<3/(D+1)$. For $\ell=3k+2$ the least admissible layer count at least $r+1$, use $k$ copies of the triple $2,D-2,1$ and a final pair $2,D-2$. Every interior vertex has degree $D$ because its three consecutive layer sizes sum to $D+1$. The first and last layers both have degree $D-1$ per vertex. There are $k(D+1)+D$ vertices before capping.

For **every** $D\ge3$, delete a path on $D$ vertices and the disjoint edge on the two remaining vertices of $K_{D+2}$. The $D-2$ internal vertices of the path lost two neighbours each, leaving degree $D-1$. All other vertices lost one neighbour, leaving degree $D$. The two vertices off the path still join every path vertex, even for $D=3$. Match the deficiencies to the last layer. The whole piece has $(k+2)(D+1)$ vertices. For odd $D$ this preserves even order of the core. For even $D$ there is no parity condition, so the same cap works without a case split. The proposed smaller cap for even $D$, a matching on $D-2$ vertices deleted from $K_{D+1}$, also works.

For each piece, replace one distinct edge of a connected regular core with two links, one from each old endpoint to one distinct first-layer vertex. This preserves connectivity even for adjacent chosen edges. No cap can reach a core vertex in fewer than $\ell+1$ steps, so different caps support disjoint radius-$r$ balls. With $t=\lceil cN/r\rceil$ pieces the number of outside vertices is $s=[(D+1)c/3+o(1)]N$. The ceiling error costs $O_D(r)$ vertices and constant-size end corrections cost $O_D(t)$, both sublinear. The core remains linear and has enough edges.

Fix the core labels. Each connected core and each assignment of the $s$ other labels to ordered template slots gives a graph. Record the two interfaces per piece in order, including which edges to reconnect, in $O(t\log N)$ bits. Deleting the interfaces and restoring those edges recovers the core and the ordered labelled pieces. Each interface also identifies a root image, so spanning-tree traversal leaves at most $D^{s}$ assignments. The logarithmic loss $O_D(N+t\log N)$ is $o(N\log N)$ even when $r$ diverges very slowly. With the D223 ambient count this gives
$$
-\log_2\Pr\{X_r\ge cN/r\}
=\left[(D/2-1)(D+1)c/3+o(1)\right]N\log_2 N
$$
for disjoint packing, fractional packing and integral covering, as well as any quantity sandwiched between the first and last.

## Conditional concentration

**Pass.** Write $E_c$ for any of the three events, $\alpha=(D+1)c/3$ and $a=D/2-1$. The tree forces $S/N\ge\alpha-o(1)$ throughout $E_c$. For every fixed $\alpha<\beta\le1$, apply D223 to $S\ge\beta N$, and divide by the matching estimate of $\Pr(E_c)$. This gives
$$
 \Pr\{S/N\ge\beta\mid E_c\}
 \le 2^{-[a(\beta-\alpha)-o(1)]N\log_2 N}.
$$
Thus $S/N\to\alpha$ in conditional probability. This does not say which sites are slow or what geometry they form.

The upper-tail exponent is also sharp. For $\beta<1$ choose $0<\eta<1-\beta$ and $c'=3(\beta+\eta)/(D+1)$. The event of at least $c'N/r$ disjoint balls implies both $E_c$ and $S/N\ge\beta$ eventually. Its matching rate gives the other bound upon taking $\eta\downarrow0$.

For $\beta=1$ one can retain the $t$ arms and choose a single connected cyclic core on $N-s$ sites with jumps $\pm 1,\ldots,\pm\lfloor D/2\rfloor$ and the antipodal matching for odd $D$, as in D223. Each old core ball of radius $2h$ has $O_D(h)$ sites since only the parity of the antipodal moves matters. If a final $h$-ball meets the core, choose one such core site. Every other core site in the ball lies within $2h$ of it in the old core, by shortcutting all excursions through pieces to the corresponding old edges. Thus the ball sees at most $O_D(h)$ core sites and at most $O_D(h)$ arms incident to them, plus any arm of origin. Each arm contributes $O_D(h)$ sites, because layer index starting at one at the near end, continued by one fixed index for the cap and extended by zero outside the arm, changes by at most one per step. The same bound holds immediately for a ball missing the core. Hence every $h$-ball has size $O_D(h^2)\le h^3$ eventually. This connected template supplies at least $N!/(N D^{N-1})$ distinct labellings by spanning-tree traversal, giving joint rate at most $a$ at $\beta=1$. Consequently
$$
 -\log_2\Pr\{S/N\ge\beta\mid E_c\}
 =[a(\beta-\alpha)+o(1)]N\log_2 N,\qquad\alpha<\beta\le1.
$$

## Endpoint

**Strict for disjoint and fractional packing.** For $N>(D+1)r/3$ every radius-$r$ ball contains strictly more than $(D+1)r/3$ sites. This holds immediately for a whole-graph ball. Otherwise choose a geodesic $x_0,\ldots,x_r$ out from the centre. The disjoint closed one-step balls at $x_0,x_3,\ldots,x_{3\lfloor(r-1)/3\rfloor}$ give $(D+1)\lceil r/3\rceil$ sites or more, with $x_r$ still uncounted if $3\mid r$. Summing all fractional constraints now gives $\nu_r<3N/((D+1)r)$. The volumetric argument by itself leaves the integral-cover endpoint unresolved. It does not transfer to an arbitrary sandwiched quantity at equality, or through an unspecified additive constant in effective count.

## Scope

The new range is useful for the cost comparison because the formation exponent survives all diverging sublinear deadlines in this model. No conclusion follows about a preferred degree, propagation law or empirical physics. The weighted quotient avoids charging one full cover site for every small fast group. Such a charge would cease to be negligible for $r\gg L$.
