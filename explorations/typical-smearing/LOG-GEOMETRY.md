# Six switches for the logarithmic regime

D51 · 27 December 2026 · Geometry and probability

We use [the same fixed apparatus](GEOMETRY.md) with $r=1/\ell$, $T=1/h$, $L=\epsilon^{-1/2}$, $l=\log L$, $X=T/L$ and $r=T\sqrt L$. Here $L\to\infty$ and

$$
 C l\le X\le l^6
$$

for a sufficiently large constant $C$. We take the deterministic proper-time cutoff $B=T^{1/3}$ in smearing units and write $Z_B$ for the truncated raw sum. The estimate (2) of [GEOMETRY](GEOMETRY.md) holds unchanged and the probability that $|Z-Z_B|>1$ tends to zero.

The pulse weights at the [two extreme corners](GEOMETRY.md) could cost $\exp(-c\log^2 r)$. This time we take two extra differences **inside** the windows, so that the costs at the ends can be paid even by a point response of polynomial size. Other emitters and receivers still contribute through the two external fields in §3.

## 1. Six layers of candidates

As before, take a candidate Poisson process with intensity two in spacing units and thin it by fair independent bits. Fix the number $m$ of groups before sending $L$ to infinity. A group consists of six candidates $P,w,p,q,v,Q$ in that time order. The two outer candidates $P,Q$ are inside the source and receiver windows. Write $D=q-p$ in **smearing units** and require

$$
 A L l\le D^0\le A L l+L\sqrt l,\qquad |\mathbf D|\le L\sqrt l .
$$

Here $A$ is a large fixed constant specified by [the response estimates](LOG.md). We can take $C\ge4A$, independently of $m$. The nominal physical separation of the central pair is $\xi=A l/X\in[0,1/4]$, with deviations $O(\sqrt l/X)=o(1)$.

Use physical units for the reference locations. Let $u_i$, $1\le i\le m$, be distinct unit vectors in the transverse plane spanned by $e_2,e_3$. Define

$$
 t=(R+1-\xi)/2,\quad \beta=R/(2t),\quad
 \gamma=\sqrt{1-\beta^2},\quad b=t\gamma/4,\quad s=5t/8 .
$$

Use the reference points

$$
 \begin{aligned}
 P_i^*&=(-1/2,u_i/8),\qquad
 Q_i^*=(R+1/2,R e_1+u_i/8),\\
 w_i^*&=P_i^*+s(1,\beta e_1+\gamma u_i),\\
 p_i^*&=P_i^*+(t,t\beta e_1+b u_i),\qquad
 q_i^*=p_i^*+(\xi,\mathbf0),\\
 v_i^*&=Q_i^*-s(1,\beta e_1-\gamma u_i).
 \end{aligned}
$$

The four outer steps from $P$ through $w$ to $p$ and from $q$ through $v$ to $Q$ are null at these reference positions. The reference displacements from $P$ to $p$, $q$ to $Q$, and $w$ to $v$ are uniformly timelike. The four internal points lie outside the two windows, as their first spatial coordinates are $5R/16$, $R/2$, $R/2$, $11R/16$. Within each of the six layers the reference points in distinct groups are simultaneous, with spatial separation bounded below for fixed $m$, uniformly in $\xi$. This only requires the lower bound $1/8$ on every transverse radius.

Choose small fixed neighbourhoods, depending on $m,R$, so that these strict margins persist. Any two points of distinct groups in the same layer then have spacelike distance greater than $B$ in smearing units for all large $L$. Choose the spatial projections of the central boxes for groups $i\ne j$ disjoint for both $p$ and $q$, even as $\xi$ tends to zero. All other roles have disjoint time ranges across roles. Thus no selected candidate has two labels. We allow causal relations across different layers in different groups.

Use the following integration parameters for group $i$.

* $P,Q$ have spatial coordinates in small fixed boxes about their respective reference positions. Their time distances from the earliest source face and latest receiver face respectively are in $[d(1-1/\log(1/d)),d]$ with $d=l^{-10}$.
* $p$ ranges in a small fixed spacetime box about its reference position. Use the stated cylinder for $D$ and set $q$ accordingly.
* Each of the four outer steps has squared duration in $[1,2]$ in **spacing units**. On each side, use the two squares and a small fixed angular patch about the nominal direction of one of the two steps to specify $w$ or $v$.

The change of variables of [GEOMETRY §3](GEOMETRY.md) works for either step on each side. In particular, the integrated measure can be bounded by a constant times product measure with the direction of $p-w$ or of $w-P$ as a free angle, and likewise with the direction of $v-q$ or of $Q-v$. When switching angles in an upper bound one may enlarge the angular domain. The ratio of the durations of the two steps stays uniformly bounded above and away from zero, and their sum divided by $r$ in spacing units stays uniformly timelike. Thus either pair of radial Jacobians is bounded above and below on the branch in use. These bounds are uniform in $\xi$.

## 2. Finding a group in the ordinary process

Call a tuple eligible if, in addition to its geometric restrictions, its four outer open diamonds contain no candidates. The six-point integration volume $V_r$ of the geometric restrictions in spacing units satisfies

$$
 V_r\asymp
 \left(\frac{r^4 d}{\log(1/d)}\right)^2
 r^4 L^6 l^2 .
$$

Here the central displacement has volume comparable to $L^4 l^2$ in smearing units, hence $L^6 l^2$ in spacing units. The two outer intermediate points each contribute an order-one volume. Normalising by $V_r$ gives a uniformly bounded density relative to the product of the uniform parameter laws above.

The mean number $N$ of eligible tuples in one group is comparable to $V_r$ by Mecke and the bounded total volume of its required voids. We detail the estimate $\operatorname{Var}N=o(V_r^2)$ because selecting a favourable point response by looking at the hidden bits would change its law.

For a pair of tuples sharing a point, fix the first tuple and bound the volume for the second, dropping all void constraints. Sharing $P$ or $Q$ costs at least one factor $r^4d/\log(1/d)$ in the denominator, which tends to infinity. Sharing a central point leaves at most $C L^6 l^2$ volume for its partner, losing a factor $r^4$ relative to the unconstrained central pair. If only outer intermediate points are shared, e.g. $w$, the restriction $(p-w)^2\in[1,2]$ leaves at most $C r^2$ volume for $p$ by radial integration, and similarly for $v$ using $q$ first. Unfixed outer intermediate points always cost at most a constant each. The only possible sharing across different roles is between central points, already covered. The total contribution from identified vertices is therefore $o(V_r^2)$.

For disjoint tuples use the product of the individual void probabilities times $\exp(2V_{\rm ov})$ as an upper bound, with $V_{\rm ov}$ their overlap volume in spacing units. The latter tends to zero almost everywhere in the bounded product coordinates. Indeed along any subsequence pass to a further subsequence with $\xi$ converging and rescale the shrinking time and displacement windows onto fixed intervals and a ball. The limiting outer diamonds in physical units are null segments, and two independent lists have disjoint segments almost everywhere. For the initial segment use its direction as a free angle. At fixed direction and limiting initial time, the spatial starting positions for which the corresponding null line meets a given segment form a set of three-dimensional volume zero. The same argument applies to the final segment. For either of the two inner segments use the direction at the central end and the central position with a four-dimensional volume density. The lines meeting a given segment again have zero probability. These are valid product-coordinate arguments by the two choices of angular variable in §1. Disjoint compact limiting segments give disjoint diamonds eventually. The total void volume is bounded, so dominated convergence yields the variance estimate.

Thus at least $c_m V_r$ tuples are eligible in each group with probability tending to one. Choose one uniformly in each group using auxiliary randomness independent of all bits. If the expected number of eligible tuples failing a test is $o(V_r)$, the chosen tuple fails it with probability $o(1)$, by division by $c_m V_r$ on this good event. It suffices to bound the expected failure count **before** selection. No independence across groups is needed.

## 3. The coefficient tested by six differences

Reveal every bit except those of the selected tuples. The truncated raw detector is a polynomial of degree at most one **collectively** in each of the six layers. A retained closed edge interval cannot contain two hidden points of one layer, since its rest-frame spatial diameter is at most $B$. Distinct edges of a chain order the points. This argument also covers hidden points used as vertices or as sampled endpoints.

Take the coefficient of the six bits in one group, equivalently the mixed difference in these bits. It is independent of every other group's bits by the layer property. The coefficient equals

$$
 A_{\rm in}\,\Delta_p\Delta_q F_B(w,v)\, A_{\rm out}. \tag{1}
$$

To specify the two outer factors, let $H_{J,B}(s)$ be the sampled forward field from $J$ at $s$, including the direct term $J(s)$. Use a prescribed endpoint when $s=P$ and the existing point when it is another sampled point. Let $K_{W,B}$ be the reversed analogue starting at the receiver. With $u_0=U_\epsilon(0)$,

$$
 \begin{aligned}
 A_{\rm in}&=u_0 H_{J,B}(P)
       +\sum_{s\prec P}\Delta U_B(s,w) H_{J,B}(s),\\
 A_{\rm out}&=u_0 K_{W,B}(Q)
       +\sum_{t\succ Q}\Delta U_B(v,t) K_{W,B}(t).
 \end{aligned} \tag{2}
$$

The sums use other retained points. Each $\Delta U_B$ is the forward count difference at the count excluding the toggled point, with zero for a discarded edge.

Indeed all contributing chains must account for each mark as a vertex or inside an edge. Hence $w$ is visited. Otherwise the jumping edge must include the displacement from $P$ to $p$, as the two open links have no candidates in them. This violates the cutoff by the strict timelike margin of §1. The same argument forces a visit to $v$. The chain now splits into three pieces. The left piece either visits $P$ and uses its empty link to $w$, or skips $P$ with a final edge from a retained point before $P$ to $w$. These are precisely the two terms of the first line of (2). The right piece gives the other line by reversal, and the middle is the two-point difference in (1). No other piece uses a count affected by the toggles in each factor.

The [central and external estimates](LOG.md) show that, for an appropriate choice of $A,C$, the expected number of eligible tuples per group with (1) below $r^8$ in absolute value is $o(V_r)$. When $X/l\to\infty$, any fixed power can be used by taking $A$ sufficiently large. This test is measurable without the selected bits. Indeed the full coefficient does not depend on them, so one may compute it with all other groups in their actual states. Consequently the one-group estimate in §2 applies, even in the presence of interference between different groups in the lower-degree terms.

## 4. Anti-concentration with cross terms

The polynomial has $m$ disjoint degree-six monomials with these large coefficients. [Grebennikov, Theorem 1.2](https://arxiv.org/pdf/2610.08708#page=2) is relevant to this form of anti-concentration. We give an elementary argument for the layer structure here.

For fixed degree $k$ suppose a polynomial is affine in each of $k$ layers of independent fair bits and has $m$ disjoint monomials of degree $k$ with coefficients of absolute value at least $H$. For interval lengths $o(H)$ at fixed $m$, the limsup of the interval probability is bounded by a function of $m,k$ tending to zero as $m\to\infty$. This holds uniformly over all lower terms. For $k=1$ this follows by the antichain bound, complementing bits with negative coefficients and exposing unused bits. For the induction expose unused bits and index the disjoint monomials by $i=1,\ldots,m$. After revealing the first layer the remaining degree-$(k-1)$ coefficients on these same monomials are

$$
 c_i=a_i+\sum_{j=1}^m b_{ij} X_j,\qquad |b_{ii}|\ge H ,
$$

where $X_j$ are the first-layer bits.

Call a row dense if it contains at least $\sqrt m$ entries of magnitude at least $H/(16m)$. If half the rows are dense, the probability for each dense row that $|c_i|<H/(64m)$ is $O(m^{-1/4})$ by the linear antichain bound. Markov's inequality leaves at least $m/4$ large rows with probability tending to one. Otherwise join two sparse rows by an undirected edge if either cross entry has magnitude at least $H/(16m)$. This induced graph has at least $m/2$ vertices and at most $m^{3/2}$ edges. It has an independent subset of size at least $c\sqrt m$, for example by taking the vertices preceding all their neighbours in a random order and using Cauchy–Schwarz on the expected size. Condition on all first-layer bits outside this subset. In the subset the other unrevealed bits perturb each diagonal expression by at most $H/16$ in total. Before this perturbation, one of the two diagonal choices gives magnitude at least $H/2$. These choices are independent, so by Chebyshev at least a quarter of the subset still has magnitude above $H/(64m)$ except at cost $O(m^{-1/2})$.

In either case we have a matching of size tending to infinity with coefficients at least $H/(64m)$. At fixed $m$ the interval length is still little-oh of this threshold. Conditioning on the exposed layer and applying induction proves the claim.

Apply this to the six layers. A normalised interval of radius $r$ has raw length $O(r^7)$ since the reciprocal normalisation is $O(r^6)$. The extra unit of raw cutoff error is harmless. Taking the large-density limit first and then sending $m$ to infinity proves

$$
 \sup_{c\in\mathbb R}\Pr\{|S-c|\le r\}\longrightarrow0 .
$$

For $X/l\to\infty$ within this regime, the same reasoning with a larger $A$ gives escape for any fixed polynomial radius. The proof needs no limit in which the number of angular patches varies with density.
