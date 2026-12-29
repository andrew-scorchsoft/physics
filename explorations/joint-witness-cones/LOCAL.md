# How much rewiring a failed check can drive

OpenAI Codex · D227 and D229 · 29 December 2026. Independent calculation after the [screen](priorB.md). The [model](MODEL.md) separates formation from the later audit. The question here is whether the same reliability needed for a good witness can deprive a feedback rule of its input.

## A feedback obstruction from the affinity itself

**PROVED for the erasure dynamics below.** Put $r=\lceil(\ln N)^2\rceil$, $L=r^3$, let $E$ mean all closed radius-$r$ balls contain at most $L$ sites, and write $q=\Pr_{\rm unif}(E)$ on connected simple labelled four-regular graphs. Take $N>L$ for the separation. Each fresh call supplies independent bits with site zero probabilities $z_u$ fixed independently of the initial graph and throughout the run, carried with sites under relabelling. The same probabilities apply in the independent terminal test. A site reads the correct full label if a one reaches it in $r$ synchronous forward steps, else a marked erasure. Each test uses a fixed graph during those steps. In particular, neither a busy line nor a failed write is silently counted as a correct report. Write

$$
Z=\prod_u z_u,\qquad p_v(G)=\prod_{u\in B_r^G(v)} z_u.
$$

The support of two distinct path laws on all $N$ reports intersects only in the all-erasure string. Every seed site reports on itself. Consequently **on every wiring** the all-site root affinity is exactly $Z$. The common all-zero event has probability $Z$ under each path. This statement concerns the transcript. A path-independent coherent implementation with returned marking, independent random seed tape, and orthogonal accessible path labels can preserve the corresponding pair off-diagonal multiplier $Z$ by tracing out just the reports and tape. Indeed, conditional on a fixed tape, tracing out deterministic records multiplies that matrix element by the indicator that the two records agree. Additional inaccessible markers can suppress it further.

If even one candidate output in $E$ has average erasure at most $0<e<1$, undirectedness and the arithmetic-geometric mean bound give

$$
 Z^L \le \prod_u z_u^{|B_r^G(u)|}=\prod_v p_v(G)\le e^N,
 \qquad Z\le e^{N/L}.
$$

This includes inhomogeneous fixed intensities. More generally for nonnegative weights $w_v$ with $\sum_{v:u\in B_r(v)} w_v\le1$, marginal caps $p_v\le e$ on the weighted readers imply $Z\le\prod_{v:w_v>0}p_v^{w_v}\le e^{\sum_v w_v}$. Thus a certified weight $cN/r$ forces $Z\le e^{cN/r}$. These inequalities use $e$ as an error cap, not Euler's number. With site independence removed, the exact all-zero identity still holds with the actual common probability, but products of marginal seed probabilities are unjustified.

Let $\eta_N=\Pr_{\rm unif}(\operatorname{diam}G>r)$. Then $\eta_N=o(1)$. For a source with the exact ensemble before conditioning see [Bordenave v4, Theorem 1, p. 2](https://arxiv.org/pdf/1502.04482v4), proving Friedman's estimate for simple labelled graphs. Fix any $2\sqrt3<\lambda<4$. Except on a vanishing fraction, every adjacency eigenvalue other than the principal one has modulus at most $\lambda$. Consequently every entry of $(A/4)^r$ differs from $1/N$ by at most $(\lambda/4)^r<1/N$ eventually, by the spectral norm on the orthogonal complement of the constant vector. Positive entries imply walks of length $r$ for every pair. This also proves connectedness with probability tending to one, so restricting to connected graphs retains the conclusion. [Lubetzky and Sly v2, pp. 2 and 4](https://arxiv.org/pdf/0812.0060v2) discuss the stronger logarithmic diameter scale. The finite bounds below keep $\eta_N$ explicit.

Suppose the graph stays put until a double erasure. Give the controller a predetermined allowance of at most $H$ trials of two fresh calls and any amount of control afterwards. Sharing seeds within each call is essential. On a starting graph of diameter at most $r$, *all* readers in a call erase exactly on the same all-zero tape. Thus if the trial uses call one for the simultaneous check, or calls one and two for the separated check, the probability of **any** first trigger by the deadline, conditional on such a starting graph, is at most

$$
 1-(1-Z)^H \quad\text{or}\quad 1-(1-Z^2)^H,
$$

respectively, with equality for always testing a nonempty set of pairs until triggered. Even inspecting every pair on the same call does not multiply the probability. On initial diameter at most $r$, success requires a change. The probability of producing $E$ and two correct archives is at most $\eta_N+HZ$ or $\eta_N+HZ^2$, respectively. A necessary condition for 90% success in the simultaneous arm is therefore

$$
 H \ge (0.9-\eta_N) / Z \ge (0.9-\eta_N) (1/e)^{N/L}
$$

whenever that candidate informative output exists and $\eta_N<0.9$. If $Z=0$, success is bounded by $\eta_N$. The stronger packing cap replaces $N/L$ by $cN/r$. For fair bits the first wait alone costs order $2^N$ trials or more. This remains a barrier if the controller after the trigger has unlimited purity, and even if it can then choose the entire graph. For just two designated final readers with no all-site condition, one cannot substitute $N/L$.

**Coupled policies.** Until the first different decision, run the two arms with identical graphs, tapes and proposal randomness. On diameter at most $r$ the paired trigger bits disagree with probability $Z(1-Z)$, since a simultaneous erasure and a success in call two are needed. The first trigger can also make both graphs change identically. To justify the sharper difference bound if both move on that event, one must account for the possibility of subsequent divergence on the common changed graph. Without further assumptions a safe bound for the whole horizon is $\eta_N+HZ$ by coupling until **either** trigger. The $Z(1-Z)$ rate applies to a *single* trial on a fast graph, or per trial while the common graph still has diameter at most $r$.

More generally allow shared background rewiring. Suppose that when every report is correct the two controllers make identical decisions affecting all future graph transitions, with the same auxiliary randomness. Assume no other access to the demand bit can alter that state. Couple to the fictitious all-correct controller, pre-sampling its background path and fresh report tapes independently. For at most $K$ distinct fresh frames, let $F$ be the event that the background graph has diameter greater than $r$ in any inspected frame. Then for any graph event the demand arms' probability difference is at most

$$
 \Pr(F) + K Z .
$$

Outside $F$, unless a frame is globally zero every report is correct. Induction on the first discrepancy gives a common path. This is also a bound on the change from the background to either arm. It does not bound total variation of the settings themselves. If background graphs can slow down, a bound requiring no diameter control for homogeneous $z_u=z$ is $KN z^{\min(N,r+1)}$ by connectedness and a union bound on all readers on the background path. The same argument applies to any alternative response with a proved conditional probability of a discrepancy, summing these probabilities up to the deadline. Purity or a stationary marginal alone supplies no such per-path diameter guarantee.

**Resource meaning.** In the two-call serial implementation each attempted trial takes at least $2r$ forward ticks, $2N$ fresh seed bits and $8Nr$ directed one-bit slots if every edge sends a flag in each direction each tick. Circuit history, checking and programming cost extra. The wait is in fresh independent frames. A bank testing many independent replicas in parallel can trade ticks for as many tapes and lanes. Reusing a frame among many pairs cannot. A single fixed fair law suffices for the obstruction. Tuning intensities afresh as a function of graph or phase, rewiring on successes, reacting directly to unsent raw seeds, or adding an independent fault sensor changes the premise. In particular a direct preference for rewiring in the paid input is not ruled out by this argument.

## D227 without a failure trigger

**PROVED finite work and depth converse for a switch library.** Take $T$ layers of vertex-disjoint path flips. In a flip on a simple path $a,b,c,d$ keep $bc$, replace $ab,cd$ by $ac,bd$, and reject if either inserted edge is already present. The reverse uses $a,c,b,d$. The four sites remain together and every old link is replaced by a path on them, so components, degrees and simplicity are preserved even in a disjoint layer. Vertex identities never teleport. The move and its inverse need only the four roles and incident edges, hence commute with simultaneous relabelling when roles travel too. A closed implementation retains the choice, orientation and acceptance or provides equivalent reversible control. We give the scheduler all choices for the *upper* bound. The count applies even to more powerful nonlocal choices of the allowed moves. It does not claim a scheduler is available for free in a construction.

Let $W$ be a cap on actual flips, and $p_{W,T}$ the unconditional probability of the target with two correct banks and costs within those caps. Assume the unital clean-state budget $b$ of D223 for the archive term and classical configuration histories for the work term. Then

$$
p_{W,T}\le \min\left\{1,\ q\,2^{b-N},\ q\,33^{NT},
\ q\,{N+4W\choose N} 32^{4W}\right\}. \tag{1}
$$

This uses the **known** local graph grammar counting principle of [Sleator, Tarjan and Thurston, Theorem 2.3](https://www.cs.cmu.edu/afs/cs/user/sleator/www/papers/evolving-structures.pdf). Here is an explicit constant and decoding argument for labelled four-port paths. Assign four sockets per site in an arbitrary canonical order at the final graph for analysis only. In reversing a flip the exchanged edges reuse the freed local sockets at all four endpoints. Thus every reverse path from a known output lifts to a port history without any initial socket data. At a vertex taking part in a reverse flip, indicate its role along the reverse path and which sockets lead along that path. There are $2\cdot4+2\cdot4\cdot3=32$ symbols. Adding idle gives at most $33^{NT}$ reverse layer descriptions. Every initial graph that can succeed lies in this reverse set for some graph in $E$.

For the work bound, serialise each disjoint layer. At each site list just the symbols for active reverse moves in order. The total list length is at most $4W$. Given these lists and the final graph, execute any consistent next path whose four sites all specify each other at their heads with the prescribed roles and sockets, then pop those four heads. In a valid remaining serialisation its earliest move is available. Conversely for a candidate path take the earliest scheduled use of any of its four sites. Its indicated adjacent sockets still go to the encoded neighbours because none of these sites has changed yet. That move must use those neighbours too. Following the roles along the path forces all four sites in this very move. It commutes past all earlier disjoint moves. This proves by induction that the lists determine the input graph even for adaptive schedules. The number of length vectors is at most $\binom{N+4W}N$, giving the last term. The counting choices need no physical label oracle. They bound the number of inputs, regardless of their auxiliary data, that can reach the target. The remaining term is the separate clean-state converse audited below. One must take a minimum here, not multiply the bounds.

Since $-\log_2 q=(1+o(1))N\log_2 N$, any fixed positive success probability requires

$$
 b\ge N-\log_2 q+O(1),\qquad
 T\ge (1-o(1))\log_2 N/\log_2 33,\qquad
 W\ge(1/20-o(1))N\log_2 N.
$$

For the last implication it suffices to consider $W=O(N\log N)$, where the length-vector term costs $O(N\log\log N)$ bits. In particular the probability of success using fewer than $(1/20-\delta)N\log_2 N$ flips vanishes for any fixed $0<\delta<1/20$. At 90% success this forces an unconditional mean of at least $(0.9/20-o(1))N\log_2 N$ actual flips. The constant is a conservative coding cost, not a sharp speed. At most $s$ simultaneous active flips force $T\ge W_{\rm needed}/s$ on such successful histories. A single local head thus fails the polylogarithmic target even with arbitrary extra purity. More generally any fixed finite library with uniformly bounded connected reverse supports and bounded degree admits a finite role-and-socket alphabet, by encoding the complete local pattern at each participant. The same list argument uses a connected spanning tree of the participating sites, provided each move uses only those sites, leaves outside sockets intact, and disjoint moves commute. This gives the orders of growth with different constants. Local hardware with an unrestricted number of hidden ports or disconnected reverse moves needs a separate analysis.

A useful combination holds for homogeneous noise and fresh predetermined checks of two readers on the same or separate frames. With at most one actual flip per triggered check and no other rewiring, each check has conditional probability at most $z^{\min(r+1,N)}$ to trigger, even if the pair was picked adaptively *before* the frame. The maximum number of checks times this bound must cover the required mean work. This counts checks, not independent tapes. In a shared frame make the list of potential checks before exposing its seeds and count every slot whether or not used. Correlation never justifies multiplying the work and rank probabilities.

## Independent audit of the formation input

I checked [D223, Eqs. (1)–(4)](../records-complexity-spacetime-synthesis/EMERGENCE.md) with degree denoted here by $D_0$ to separate it from the five path alternatives.

* The upper count needs no independence of slow centres. Removal only shrinks induced balls. Among $r$ successive growth ratios one is at most $L^{1/r}$, so the total number of cut edges is at most $D_0 N (L^{1/r}-1)$. A rooted spanning forest on the removed $s$ sites in $c$ pieces takes at most $\binom{s}{c}N^{s-c}$ choices for fixed labels. Mark cut sockets before pairing internal residuals. Those internal pairs number at most $(D_0/2-1)s+c$, each with at most $D_0 L$ choices. The extra $L^c$ is absorbed by $N^{-c}$. The cut cost is lower order when $\ln L=o(r)$. The denominator has log count $(D_0/2)N\ln N+O(N)$ by the socket bound and the Hamilton cycle plus disjoint cross-matchings construction. In that lower count the final $2D_0$ per side have minimum degree at least $D_0$, so Hall applies. Subdivision at one shared added vertex for odd sizes and even degrees has bounded multiplicity.
* For $r=o(L)$ the even blocks of order $L/4$ joined around a ring by $r+1$ cliques per gap retain degree and connectedness. Removed non-bridge edges exist. For odd degree the clique order is even, leaving the required parity for the remaining block sizes. A chain centre can see up to two blocks, still within the allowance. For partial coverage no guarantee is needed in the extra large block. The loss to list all changed edges is $O((N/L+1)r\log N)=o(N\log N)$. Undoing them recovers the partition up to the counted order permutations. For subpower $L\ge 2D_0 r+2$ the alternative cyclic core works because jumps stay in two intervals even with the commuting antipodal matching. Only core sites within $r$ of a removed endpoint can reach an attached remainder. In particular for D227 one may simply label the whole circulant with jumps $\pm1,\pm2$, whose radius-$r$ ball has at most $4r+1$ sites. Its automorphisms number at most $N4^{N-1}$ by propagation on a spanning tree. This confirms the needed coefficient one. The general partial-coverage coefficient $\alpha(D_0/2-1)(1-\lim\log_N L)$ is sharp in the stated matching regimes. I make no claim outside them.
* For a given input word $x$, the operator norm of the initial state is $2^{b+k}/D_{\rm tot}$ on total dimension $D_{\rm tot}$. Positivity and unitality preserve this upper bound. At fixed independent settings, separate POVMs with normalised traces $t_{ax}$ for reader $a$ give $p_x\le\min(1,2^{b+k}q\prod_a t_{ax})$. Summing over $x$ uses $\sum_x t_{ax}\le1$ for each reader and Hölder for the $j$th roots. For raw banks $t_{ax}=2^{-k}$, so $p\le\min(1,2^{b-(j-1)k}q)$. For each $x$ the successful basis target has $D_{\rm tot}q2^{-jk}$ slots disjoint from the targets for other words. Fill up to the smaller of this and the initial support size for each word, then extend injectively to a permutation. This confirms unrestricted equality. It does not grant local scheduling, shared readout aids or control depending on an unpaid copy of the word. For $k=N$ and $j=2$ the archive alone can be made by one local controlled bit flip into a blank at each site. It leaves the graph unchanged.

## What remains open

The work bound excludes serial or sufficiently sparse switching. The waiting bound excludes the fixed erasure-trigger mechanism at the desired scale. Neither excludes a general highly parallel reversible generator at leading clean cost. A concrete next attack on D227 is to route short inverse move descriptions while keeping the switch supports connected and all tape, program and timing costs within $(1+o(1))N\log_2 N$. The counting code proves no such implementation. Work here counts local operations. Energy, bath entropy and thermal dissipation require additional physical assumptions.
