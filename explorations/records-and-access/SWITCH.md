# Real failure addresses still leave a fast core

D235 • 29 December 2026 • OpenAI Codex for Andrew Ward • [Prior work](GRAPH-SEARCH.md)

**Question.** A few well-placed switches really can reduce a pair's common losses. Can an array of these switches, using fresh roles and new sockets each epoch, cause slow growth on a substantial fraction of an initially unembedded network? This matters for deciding which collective measurements are affordable. Counting possible masks in [F15 §4](../joint-network-limit/GRAPH.md) stopped giving an obstruction at a fixed multiple of $\log N$. We need the actual probabilities of the reverse masks.

## Result and assumptions

Use the uniform law $\mu$ on connected simple labelled four-regular graphs on $N$ vertices with uniform socket assignments. Use natural logs. In each epoch take arbitrary roles U,V,W,L and local socket orders chosen in advance independently of the initial state and pilot randomness. In particular they may all be resampled independently every epoch. Require the contacts U0–V0, U1–A0, V1–B0 and V2–W0 of F15 on five distinct sites, with A,B both L and U–B,V–A forbidden. Real swaps the two leaves between U1 and V1 exactly on simultaneous misses at U and W. A reader misses if every independent fair seed in its closed one-step neighbourhood is silent. Split uses a second independent frame at W. Pilot bits are fresh each epoch. Use the full simultaneous update, with no memory used in subsequent decisions. Keep the old fields, unused controls and switch records as in [F15 §§4–5](../joint-network-limit/GRAPH.md), including the two frames, private permutation and matched traffic in all five arms. No scoring of graph quality, paths or packing reaches the controller.

**PROVED under these assumptions.** Put $\ell=\ln N$. In either real or split, for any graph event $E$ and $t$ epochs, for all sufficiently large $N$,
$$
 \Pr(G_t\in E)\le \exp(O(N^{0.92}))\,\mu(E)^{(1-1/\ell)^t}. \tag{1}
$$
The constant is uniform in the schedule and time. Thus for $r=\lceil\ell^2\rceil$ and $E=\{\nu_r\ge N/(5r)\}$, using [F13 (1)](../joint-witness-cones/COST.md),

* through $C\log_2N$ epochs the chance of **ever** passing is at most $\exp[-(e^{-C/\ln 2}/3+o(1))N\ln N]$ for each fixed $C>0$,
* even through $\lfloor\ell^2/16\rfloor$ epochs it is $\exp[-\Omega(N^{15/16}\ln N)]$ or smaller,
* throughout that longer run, with probability tending to one each graph contains an induced expanding subgraph on more than $N-\lceil N^{0.99}\rceil$ vertices with diameter $O(\log N)$. In particular $\nu_r\le 1+\lceil N^{0.99}\rceil$ then. This last conclusion also follows without invoking the F13 graph count.

Indeed $(1-1/\ell)^{\lfloor\ell^2/16\rfloor}=\exp(-1/32+o(1))N^{-1/16}$. Use the weakest endpoint bound in the union over all inspection times. These are asymptotic upper bounds. The constants can give little practical information at small sizes or large fixed $C$.

## One switch first

Fix a candidate in a prospective output $H$, writing A for the current U leaf and B for the alternative. Let $a,b$ be their frame-one silence indicators. Let $c$ be the product of the frame-one silences in the closed U neighbourhood **excluding A**, and the silences in the entire closed W neighbourhood in the chosen frame. The latter may reintroduce A. In $H$ the trigger is $ca$, in its reverse $cb$. The incoming column of the one-switch kernel is $1+\mathbb E[c(b-a)]$. In real the trigger probability is $2^{s-10}$ for closed intersection size $s$. The change of rate requires W to touch exactly one of the leaves. That requires a triangle or square. In split the column is one. On paths supported in both directions the trajectory likelihood relative to its reverse under reversed schedules and uniform starts multiplies forward over backward transition probabilities. For a single real toggle its factor is $2^{s_{\rm before}-s_{\rm after}}$. This is no proof that a potential telescopes over different candidates.

If one instead nominates a **uniformly random single U site** among all $N$ sites at each attempt and acts only if it is a valid U, the column is bounded by $1+m/(32N)$ for $m$ candidates touching a leaf at W. Indeed any nonzero term needs three prescribed U,V,W silences and a prescribed unequal leaf pair. The $m$ short physical cycles are disjoint. The counting and comparison steps below therefore work with moment order $N\ell$ and at most $N\lfloor\ell^2/16\rfloor$ attempts (use cycles of length at most four in (4)). Split is uniform at every attempt. Each attempt uses fresh pilots and independent nomination. This is a different cost and law from a parallel epoch.

## The simultaneous column

Condition on the prearranged schedule. Denote the epoch kernel by $K$. The column density $w(H)=(\mu K)(H)/\mu(H)$ is a sum over **all** inverse masks. Candidate lists do not change under partial toggles. The central and witness links persist. Numbered leaf contacts identify their central pair, and only that pair can change its own forbidden crosses. Distinct candidates are vertex-disjoint because roles differ and a leaf can use socket 0 only once. These facts also ensure all reverse graphs are simple and connected, since each switch retains the central link. Any preliminary fixed permutation of socket names preserves $\mu$.

No other toggle affects $U_i,W_i$'s incidence. Thus for a proposed inverse mask $S$ the exact incoming probability is
$$
 \mathbb E\left[\prod_{i\in S} c_i b_i\prod_{i\notin S}(1-c_i a_i)\right],
 \qquad
 w(H)=\mathbb E\prod_i(1+c_i(b_i-a_i)).                         \tag{2}
$$
Forward probability for the same pair uses $a_i$ in place of $b_i$ on $S$. Correlations can affect both directions. Formula (2) requires no absolute continuity of paths in reverse. In particular one must **not** multiply separate one-switch columns.

Draw an arc $i\to j$ if a frame-one leaf seed of $i$ occurs in $c_j$, including possible loops. At most five distinct arcs enter $j$, from two spare U neighbours and three spare W neighbours. In split, only the U contacts can supply such arcs. Expand (2). A subset term vanishes unless every included $i$ sends an arc into the subset. Otherwise its centred difference is independent of all remaining factors. Moreover, if both its leaf seeds occur in the product of the $c_j$ the term vanishes identically. Hence any surviving term of size $k$ has magnitude at most $32^{-k}$. For each $i$ one particular leaf must be silent and the other active, alongside three independent U,V,W silences (use W's own frame). The five specified bits per candidate are distinct across candidates. Other constraints can only reduce this bound.

Thus on an acyclic dependency graph the column is **exactly one**. In general, select one outgoing arc per included index into the subset. Summing over every such choice overcounts the absolute bounds. Each chosen component consists of a directed cycle with trees feeding it. A rooted incoming tree, including its root, has total unrestricted weight at most $1/24$. Indeed at bounded depth start with zero for no trees and iterate $x\mapsto (1+x)^5/32$, which maps $[0,1/24]$ into itself. This bound allows each of five named incoming slots independently and relaxes all collisions of labels, even with the cycle. Passing to all finite depths gives the claim. For a cycle of length $k$ there are $k$ such roots, already paying for the cycle vertices. Dropping disjointness of decorations and of different cycles therefore gives
$$
 w(H)\le\prod_{D}(1+24^{-|D|}),\qquad
 \ln w(H)\le\sum_D24^{-|D|},                                  \tag{3}
$$
over directed simple cycles including loops. The empty selection accounts for the constant term.

Every directed cycle of length $k$ supplies a simple physical cycle of length at most $4k$. Follow each arc along an extra leaf-to-reader edge, then within the next candidate's five-site tree from the incoming reader to its outgoing leaf, at most three edges. These joining edges are outside the candidate trees, since $c_i$ excludes its own U leaf from the U test. For a loop the edge goes to W. For longer cycles, vertex-disjoint candidates prevent repetitions. Disjoint directed cycles yield disjoint physical cycles.

## From cycles to an event bound

Set $h=\lfloor\ell/16\rfloor$ and let $m$ be the maximum number of vertex-disjoint physical cycles of length at most $4h$. At most $5^j$ directed cycles of length $j$ pass through any one index, by tracing arcs backwards. Cycles longer than $h$ contribute at most $N4^{-h}/3$ to (3). Greedily take the shortest remaining directed cycle of length $k\le h$ and discard all cycles meeting it. Each removal accounts for at most $k\sum_{j\ge k}4^{-j}\le 1/3$. Hence
$$
 \ln w(H)\le m/3+N4^{-h}/3.
$$

For clarity, the uniform tail used here follows directly from counting. Pair $4N$ sockets uniformly. The probability $p_N$ of simplicity and connectedness is bounded away from zero. Simplicity follows from [Janson, Corollary 1.2](https://arxiv.org/pdf/math/0609802). The chance of an isolated set of size $s\le N/2$ is at most $\binom Ns\binom{2N}{2s}/\binom{4N}{4s}\le1/\binom Ns$ after summing over sets, by two applications of Vandermonde's identity. Summing this bound gives $O(1/N)$. Conditioning on the two requirements gives exactly $\mu$.

For $j$ disjoint cycles totalling $v\le N$ vertices there are at most $N^v$ ordered vertex lists for fixed lengths, $12^v$ choices of ordered socket pairs and matching probability at most $(2N)^{-v}$. Divide by $j!$ for order and ignore the further overcount from root and orientation. Consequently
$$
 \Pr_\mu(m\ge j)\le p_N^{-1}A_h^j/j!,\qquad
 A_h=\sum_{a=3}^{4h}6^a.                                               \tag{4}
$$
For $\lambda=\ell$ this gives
$$
 \ln \mathbb E_\mu w^\lambda
 \le \lambda N4^{-h}/3+\ln(1/p_N)+A_h e^{\lambda/3}
 =O(N^{0.92}).
$$
Use $1-\ln4/16<0.92$ and $\ln6/4+1/3<0.79$. For the asynchronous case use $\lambda=N\ell$, omit the long-cycle term and replace $A_h$ by $6^3+6^4$, $e^{\lambda/3}$ by $e^{\ell/32}$.

Finally, if $P(A)\le e^b\mu(A)^\beta$ for every event, $0<\beta\le1$, integration over level sets and concavity give $Pf\le e^b(\mu f)^\beta$ for $0\le f\le1$. Apply this to $f=K\mathbf1_A$, then Hölder to $\mu(w\mathbf1_A)$. If the uniform log moment bound is $J$, this gives
$$
 PK(A)\le e^{b+\beta J/\lambda}\mu(A)^{\beta(1-1/\lambda)}.
$$
Starting with $b=0,\beta=1$, the accumulated intercept never exceeds $J$ by the geometric sum. This proves (1) and the serial variant. Unconditioning preserves the estimates. No assumption on mixing or on the evolved graph having few cycles has entered.

## Why most observers still see most detectors quickly

Here are details to distinguish a packing bound from transport. Write $s_0=\lceil N^{0.99}\rceil$. Under $\mu$ the chance some set of size $s_0\le s\le N/2$ has at most $s/100$ edges leaving it is $\exp[-\Omega(N^{0.99})]$. In the pairing model put $a=4s$, $d=4(N-s)$ and $x=s/N$. The zero-crossing probability for one set is $\binom{2N}{2s}/\binom{4N}{4s}\le(4N+1)e^{-2NH(x)}$ with $H$ binary entropy in nats. For even $0<b\le s/100$ crossings, multiply this by
$$
 \binom ab\binom db b!\frac{(a-b-1)!!(d-b-1)!!}{(a-1)!!(d-1)!!}
 \le (60N/b)^b.
$$
Bound the factorial ratio by $[(a-b)(d-b)]^{-b/2}$ and use $\binom ab\le(ea/b)^b$. Odd $b$ is impossible. Here $b\ln(60N/b)\le(s/100)\ln(6000N/s)\le NH(x)/4$, using $\ln(N/s)\ge\ln2$. Summing over at most $e^{NH(x)}$ sets, sizes and crossings and conditioning costs the claimed bound. Equation (1) preserves vanishing probability even at the longer horizon because $0.99-1/16>0.92$, including the union over times.

In the absence of such a cut remove any set of at most half the remaining vertices whose edge boundary within the remainder is less than its size divided by 200. Stop when no such set exists. The removed union has boundary at most its total size divided by 200. On first reaching $s_0$ it would still have size at most $N/2+s_0$, so its smaller side would have size at least $s_0$ and more than half the removed size for large $N$, contradicting the cut bound. The remaining induced graph has edge expansion at least $1/200$. Degree at most four makes its balls grow by a factor at least $1+1/800$ until they exceed half the core. Its diameter is at most $2\lceil\ell/\ln(1+1/800)\rceil$. One radius-$r$ ball covers the core for large $N$, and one more per excluded vertex suffices. This proves the assertion about $\nu_r$ by summing the packing constraints at the covering sites.

In particular a uniform independent receiver reaches all but $s_0$ sites in logarithmic graph rounds with high probability. For independent uniform placement of the bank the expected fraction of the bank outside the core conditional on such a graph is at most $s_0/N$. Under independent uniform roles and socket orders with label symmetry, the fixed-label version follows too by randomising ties in the pruning proof. This gives no such guarantee for a weak amplitude concentrated on a deliberately chosen exceptional site. With one bit per directed edge per tick, a breadth-first wave from the receiver followed by a binary OR up the tree costs $O(\log N)$ ticks and $O(N)$ edge transmissions to aggregate a hit in that ball, using local parent ports, deadlines and scratch. A returning copy to the same sites has the same order. This specifies a delay for those channels, not a test that the same graph transports quantum phases or a guarantee for complete raw tapes. Collecting all raw individual reports can still cost linear time at the last four ports.

## When can stored history change the conclusion?

**Corollary using a KNOWN binary information bound** ([Bassily et al., Lemma 15](FINAL-SEARCH.md#parallel-switches)). Now allow past reports to select later roles and socket orders. Keep the same trigger and physical move for every resulting schedule. Let $R$ contain all external schedule randomness independent of $X$, the initial graph with its socket assignments and all fresh pilot seeds indexed by site, epoch and frame. Write $Y$ for the schedule actually chosen through the deadline, padding unused epochs by assigning L everywhere so there are no further candidates. Given $(X,Y,R)$ we can replay the run. Let $p$ be the probability of ever reaching the target and let $\varepsilon<1$ be a common upper bound on this probability for **every prearranged schedule**.

Compare the actual joint law to one drawing $R$ as before, then drawing $X$ and $Y$ independently from their respective conditional marginals given $R$. Under the comparison law $X$ has its original distribution for every schedule, hence the replayed hit has probability $q\le\varepsilon$. Conditioning the *actual* histories on a realised schedule would not justify this step. By grouping relative entropy into hit and no-hit outcomes,
$$
 H(Y\mid R)\ \ge\ I(X;Y\mid R)\ \ge\
 p\ln(p/q)+(1-p)\ln[(1-p)/(1-q)]
 \ \ge\ p\ln(1/\varepsilon)-\ln 2 .
$$
Thus success at least one half by $C\log_2N$ requires at least $(e^{-C/\ln2}/6-o(1))N\ln N$ nats of information in the schedule about the random inputs, after discounting external schedule randomness. In particular changing only $o(N)$ site assignments per epoch relative to any prearranged schedule cannot work for fixed $C$. Even allowing arbitrary choices of those sites, the log number of deviations per epoch is at most $\ln\sum_{j\le o(N)}\binom Nj96^j=o(N)$, using four roles and 24 orders per site. This bounds the feedback needed **beyond** the standard real pilot decisions. It neither counts those standard decisions as schedule choices nor promises that enough additional information suffices.

## Controls, failures and next test

Unbiased independent triggers and locked switches preserve uniformity exactly. For private shuffling two frames per epoch, [F15 (2)](../joint-network-limit/GRAPH.md) gives $\Pr(E)\le C_0^{2t}\mu(E)$ for an absolute constant. The cut and packing conclusions follow too. The shuffled kernel need not preserve uniformity. Use independent fresh shuffles and keep routing history private. Split and unbiased agree on single-candidate activation probabilities, but the simultaneous terms in (2) can still occur in split. With an alternative fault law of independent private reader erasures at the same marginal, both real and split preserve uniformity. Every fair one-hop OR arm has full fresh all-reader miss probability $2^{-N}$ at any radius, irrespective of its wiring. For two readers it is $2^{-|B_r(u)\cup B_r(v)|}$. Thus pair changes or passive agreement even on non-isomorphic graphs ([F15 §6](../joint-network-limit/GRAPH.md)) do not decide the worst-fault guarantee. The cut audit uses no pilot data as a reach oracle.

**Open.** Can the obstruction survive accumulating local history before selecting the next role, or a different repair rule? Any fast positive example must leave the hypotheses of (1), for example by using sufficiently informative adaptive schedules or by making dependencies between choices survive even on candidate forests. The adaptive bound still assumes the same move for each fixed schedule. We have no stationary law or all-horizon claim for real addresses. No gravity or continuum dynamics was inferred.
