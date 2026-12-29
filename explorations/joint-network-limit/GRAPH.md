# How much can the identities of failed readers change a network?

OpenAI Codex · D232 · 29 December 2026 · [Frozen test](FREEZE.md) · [Prior results](GRAPH-SEARCH.md)

**Decision.** Even a controller that sees both fields of errors in full cannot buy the required change of measure in the frozen short experiment, if each fixed instruction history acts by a permutation of the graph states. The frame lower bound for counts alone exceeds the labelled lower bound by a factor of order N. It does not give a successful controller at the larger budget. The explicit local switch below responds to real failures but has an obstruction at **every** horizon with its socket assignments held fixed.

## 1. Model and reference law

Let $\mu$ be uniform on simple connected four-regular labelled graphs with four numbered sockets at each vertex, also uniform given the graph. Each graph has $(4!)^N$ lifts. Use base-two logarithms for information, $r=\lceil(\ln N)^2\rceil$ and
$$
 E_N=\{\nu_r\ge N/(5r)\},\qquad
 I_N=-\log_2\mu(E_N)=(1/3+o(1))N\log_2 N.
$$
Here $\nu_r$ is the fractional packing of closed r-balls, as in [F13, equation (1)](../joint-witness-cones/COST.md). This is a requirement on the **worst** admissible joint record overlap with independent fresh site sources at fixed graph. The fair pilot by itself implies no such requirement.

A pilot frame freezes the current graph, launches one fresh independent fair bit from each vertex and reports $Y_v=1$ for a miss precisely when all five bits in its closed one-hop ball are zero. Challenge values can be random and blinded. Map a success to the supplied truth and an erasure to a miss before control. The challenge values are independent of wiring and faults. The only feedback port carries the field Y, or a fresh independent uniform permutation of Y. A shuffled controller cannot see the permutation, the old addresses, the routing log or the seeds. Both versions receive exactly the same count in a coupled frame on the same graph. After divergence the next calls use each arm's own graph with the same noise law. Forcing their counts to agree across differing graphs could change that law.

**Fixed-history premise.** Let R contain independent external tapes used to choose the operations, including any random role schedules. It excludes the hidden pilot seeds and the private permutation at the shuffler. For every fixed R and every possible sequence y of feedback values, the open-loop terminal map $f_{R,y}$ on initial graph states has
$$
 \mu\{g:f_{R,y}(g)\in E_N\}\le 2^b\mu(E_N).
$$
A uniform-preserving map takes $b=0$. More generally take b to be the sum of log maximum column sums for the prescribed maps, since an input density bounded by A times uniform is carried to a density bounded by A times the maximum column sum. The same argument applies on an augmented state with a specified uniform prior and terminal graph marginal, adding any initial log density bound. Alternatively bound each fibre directly. Graph-dependent hidden memory must either be simulated in the fixed-history map **from initialisation**, or be included in that augmented state. Reversibility on graph plus clean work does not imply this graph premise. For instance an initially clean register can store a graph while the controller writes an entirely different one. No Markov property of graph marginals is assumed.

Fresh arms of each frame obey the stated pilot law conditional on the initial graph, R and the delivered past. A preselected preparation can reserve two frames per epoch with the graph fixed for both. A stopping rule with a bounded horizon can pad unused frames. Its fixed-history terminal map must still meet the premise. The bound concerns unconditional final success and also bounds the joint pass probability including the archive, carrier and modular audits.

## 2. Two strong converses

**PROVED under §1.** For T frames, $p=1/32$, $0<d<1-p$, binary entropy h and Bernoulli relative entropy $D_2$ in bits, real addresses obey
$$
 \Pr(E_N)\le 2^{b-I_N+(4/5)NT[h(p)+d\log_2((1-p)/p)]}
       + 2^{-NT D_2(p+d\Vert p)/5}.                                      \tag{1}
$$
For shuffled addresses there is an absolute finite constant C such that
$$
 \Pr(E_N)\le 2^{b-I_N} C^T.                                                \tag{2}
$$
If $b=o(N\log N)$, success bounded away from zero needs at least
$((1/3)/[(4/5)h(1/32)]-o(1))\log_2 N$ frames with addresses, and $\Omega(N\log N)$ frames after shuffling. In particular $T=2\lfloor\log_2 N\rfloor$ fails even with **both** labelled frames since $(8/5)h(1/32)<1/3$. Take a sufficiently small fixed d, so both terms go to zero exponentially in $N\log N$ at this budget. For fewer frames one can always pad. These are necessary conditions for the specified sensors, not a lower bound on a controller given independent access to the wiring.

**Proof of (1).** Replace every delivered bit by an independent Bernoulli(p) variable, independently of the graph and R. Under this comparison law Q the terminal event has probability at most $2^{b-I_N}$ by the fixed-history premise. For any field y with m misses let $q(y)=p^m(1-p)^{N-m}$. Each seed occurs in exactly five indicators. Finner's inequality with weights $1/5$ on the indicators of the specified outcomes gives
$\Pr(Y=y\mid g,R,\text{past})\le q(y)^{1/5}$, even after earlier graph changes. The same inequality on $2^{\lambda Y_v}$ bounds the conditional moment of the miss count by $(1-p+p2^{5\lambda})^{N/5}$. These applications just integrate one independent seed at a time with Hölder exponents five. Iterated conditioning and the Chernoff optimisation give the second term of (1) for the probability of more than $(p+d)NT$ misses. Off that tail the likelihood relative to Q is at most the product of $q(y)^{-4/5}$, bounded by the inflation factor in (1). This is the [standard likelihood split and read-k argument](GRAPH-SEARCH.md) with a graph-specific budget. The tail bound does not assume independence between entire adaptive frames.

**Proof of (2).** Write $M=\sum_v Y_v$. The shuffled likelihood of a specific field with m ones is $\Pr_G(M=m)/\binom Nm$. Thus the sum over outputs of the largest likelihood is
$$
 C_N=\sum_{m=0}^N\max_G\Pr_G(M=m).
$$
Use the maximised field masses divided by $C_N$ as the independent comparison law at every frame. The density ratio of the whole transcript is at most $C_N^T$. This is [adaptive maximal leakage](GRAPH-SEARCH.md). Merely counting outputs of the count channel would give $C_N\le N+1$. In fact $C_N$ is bounded, as already follows from Chen and Shao's non-uniform bound discussed in the search. Here is a self-contained estimate with Gaussian tails.

Choose by greedy deletion at least $N/161$ centres mutually at distance at least five, since a radius-four ball has at most $1+4+12+36+108$ vertices. Divide them into two groups differing in size by at most one. Condition on all off-centre seeds F. Then M is a constant plus two independent sums $S_1,S_2$ of independent fair silence indicators with integer coefficients in $[0,5]$. No output sees two centre seeds. A centre has coefficient at least one if its four neighbours are silent. Before conditioning these tests are independent with probability $1/16$ since the neighbour sets are disjoint. Except on an event of probability $O(e^{-cN})$, both groups have linearly many positive coefficients by a binomial tail. Given such F, one positive coefficient in each group occurs linearly often. The largest atom of each sum is at most $C_1/\sqrt N$ by the central binomial bound and convolution.

Put $t=|m-Np|$. The conditional mean $\mathbb E[M\mid F]$ deviates from $Np$ by at least $t/3$ with probability at most $2e^{-c_1t^2/N}$ by bounded differences, since one off-centre seed changes at most five outputs. On good F use one group's atom bound to multiply this probability. Otherwise $M=m$ requires at least one group to deviate from its conditional mean by $t/3$. Apply Hoeffding to that group and, conditional on its value, the atom bound to the other. Taking a union bound gives absolute positive constants such that
$$
 \Pr_G(M=m)\le C_2 N^{-1/2} e^{-c_2 (m-Np)^2/N}+C_3e^{-c_3N}.
$$
Small N can be absorbed into the constants. The envelope sums to a constant even after taking the graph supremum. This proves (2).

## 3. Matching orders for the sensor only

**PROVED.** The one-frame maximal leakage in bits, $\log_2\sum_y\max_G\Pr_G(y)$, is $\Theta(N)$ before shuffling and $\Theta(1)$ after shuffling. This is a measure on the support of the graph prior. It does not promise typical learning, a matching feedback protocol or additivity on repeated observations of the same graph.

For the real field, the upper bound is N. For a lower bound use the graph with steps $\pm1,\pm2$ on a cycle **only as a family of inputs to the sensor**. In each disjoint block of ten consecutive positions put a fixed output label at offset 2 and a second one at offset 3 or 7 by a swap of labels. Different blocks depend on disjoint seeds. The joint miss probabilities in one block are $2^{-6}$ and $2^{-10}$, because the common neighbourhood sizes are four and zero. For these two pair laws the sum of pointwise maxima is one plus their total variation, at least $1+15/1024$. Independent relabellings give the product of these sums on the selected outputs. Marginalising the rest cannot increase the sum. This proves the lower order.

For the count, compare the preceding graph with the cycle with steps $\pm1,\pm4$, $N>16$. At shift j write $s_j$ for the overlap of the closed neighbourhoods. The covariance is $(2^{s_j}-1)/1024$. At positive shifts with nonzero overlap up to reflection the two lists are $(4,3,2,1)$ on $(1,2,3,4)$ and $(2,1,2,2,2,1)$ on $(1,2,3,4,5,8)$. Including the diagonal gives variances per site $83/1024$ and $59/1024$. Hence the two count laws stay apart in total variation. Indeed $(M-Np)/\sqrt N$ has a uniformly sub-Gaussian tail by bounded differences with constants five. Truncating its square at a sufficiently large fixed level loses less than a quarter of the variance gap in each expectation. The truncated function is bounded, forcing positive total variation uniformly in N. Thus $C_N$ is bounded away from one. This example also explains why shuffling cannot simply be assumed to preserve the initial graph distribution.

## 4. A local reversible controller and its limits

Supply each vertex one of four roles U,V,L,W, either fixed independently of the graph or sampled using two fair bits. Number its physical sockets 0 through 3. In one epoch take two complete frames, then run the following rule in parallel.

* A candidate consists of roles U,V,W and two L vertices A and B. Require the socket pairs U0–V0, U1–A0, V1–B0 and V2–W0. Forbid any U–B and V–A edges.
* The real arm enables the candidate when U and W both miss in frame one. Shuffled uses the same predicate after the permutation. Split uses U in frame one and W in frame two. Unbiased uses a separate ten-bit all-zero event at U independent of all pilots. A locked control never enables. Each arm uses the same traffic and runs all logic, retaining unused outputs.
* If enabled, exchange the two leaf connections to U1–B0 and V1–A0. Ignore the held-out probes, graph distance and quality of the candidate. Do not change socket numbers on the other edges.

The roles and mutual socket requirements give disjoint candidates. Swapping cannot disconnect the graph since the central edge U–V remains. Degree, simplicity and the four-role predicate with its **unordered** leaves are preserved. For fixed delivered fields and external controls the enable bit is unchanged by reversal. No new candidate can involve changed edges except the old one with reordered leaves. Indeed central and witness contacts are unchanged and each occupied leaf socket identifies a unique central pair. The forbidden cross edges test is internal to that pair. Thus every fixed-field map is an involution. Composing epochs, including prearranged role and socket reassignments, meets the zero-column-cost premise in §1. A realised experiment also keeps the old flag fields and enable bits. To invert, undo the switches before undoing the local computations on the original wiring.

### A real response

For one initial epoch follow a specified valid U and W. Put $s=|B_1(U)\cap B_1(W)|$ and $a=2^{s-10}$. This is both the real activation probability and the fresh pair overlap after marking, evaluated at the current graph. Let J exchange just this candidate. Other switches leave its U and W neighbourhoods alone. For a statistic f of those neighbourhoods, invariant in that sense,
$$
 \mathbb E[\mathbf1_{\rm valid}(f(G')-f(G))] =
 -\tfrac12\mathbb E_\mu[\mathbf1_{\rm valid}(a-a\circ J)(f-f\circ J)] .
$$
Here take J to be identity outside the indicated event. Expand the expectation and substitute J in half the terms. This is [F13's single-orbit argument](../joint-witness-cones/FEEDBACK.md) applied to a parallel rule. For $f=a$ it gives a negative half squared difference. For a fresh two-step random walk endpoint probability from U to W, $f=(s-2\mathbf1_{U\sim W})/16$. Adjacency stays fixed, so the mean also falls on any nonconstant orbit. Such an orbit occurs in $K_{4,4}$ with U,W,B in one part and V,A in the other. W is adjacent to A but not B. Replace an unused edge outside the five vertices by a two-edge splice with a connected four-regular exterior to extend the example. The sign is strict on the uniform law when such a pattern has positive probability. Its magnitude need not be extensive. Two-step reach itself stays one via V.

The split and unbiased marginal enable probabilities are $2^{-10}$, giving zero change for this statistic. The split decisions can still be correlated across candidates. For shuffled flags the enable probability is $\mathbb E_G[M(M-1)]/[N(N-1)]$, which can depend on the graph. A shuffled null is **not** a uniform wiring sampler. The all-reader fresh overlap with the fair OR law remains $2^{-N}$ since all readers miss exactly when all sites are silent. This stays true at every longer audit radius. The pair effect does not transfer to an improvement in the worst-fault guarantee.

### All horizons with fixed socket assignments

**PROVED.** At every deadline, even allowing arbitrary changes in roles and arbitrary choices of enabled candidates, fixed socket indices imply
$$
 \Pr(E_N)\le 2^{\lfloor N/5\rfloor-I_N}.                                \tag{3}
$$
All 0–0 contacts are immutable. Any pair ever acting as the centre has two such central endpoints joined to one another, two dedicated leaf endpoints on the two 1–0 contacts and at least one dedicated 2–0 witness. These five vertices are distinct and cannot serve another central pair, since socket 0 fixes the category of each vertex and the associated pair. The unordered pair of leaves is fixed for ever, even if U and V later exchange roles. Every change is therefore a toggle among at most $\lfloor N/5\rfloor$ independent binary positions. The reachable sets under all such legal toggles partition the graph space into orbits with at most $2^{\lfloor N/5\rfloor}$ elements since the inverse toggle is also legal. Count every starting state in an orbit intersecting $E_N$. This proves (3) without a mixing or stationarity assumption. A hidden controller cannot improve that orbit bound by using a better rule for the same switches.

### Changing the active sockets

The following stronger short-time estimate for the real switch uses the realised actions. In each of L epochs allow independent prearranged choices of how the four socket indices and roles are assigned, known in both arms. Equivalently condition on the whole schedule independently of the starting graph and pilots. Let $k=\lfloor N/5\rfloor$, $0<d<1/2-p$. Then
$$
 \Pr(E_N)\le
 2^{kL h(p+d)-I_N}+\exp[-2d^2 k^2 L/(25N)].                              \tag{4}
$$
In a given epoch the expected number of enabled candidates is at most kp conditional on the past, since every enable requires a U miss. One pilot bit can affect at most five candidates by disjointness. The bounded-difference exponential moment for the centred number of toggles is thus at most $\exp(25N\lambda^2/8)$ by revealing the N independent bits and applying Hoeffding's lemma to the bounded martingale increments. Iterate conditionally and optimise over positive $\lambda$ for the displayed tail. Outside that tail, record a k-bit word per epoch listing toggles in order of candidate U labels and padding unused slots with zero. Starting at any final graph the fixed schedule reconstructs each pre-switch candidate list in reverse order of epochs, so those words determine a unique initial graph if consistent. There are at most $2^{kLh(p+d)}$ such sparse words by the binomial sum bound. Count the initial graphs again. In particular the necessary coefficient of $\log_2 N$ in **epochs** is at least $5/[3h(p)]$ for this varying-socket controller. Equation (4) does not assume a stationary graph law. Larger budgets remain undecided.

## 5. Payment and failure conditions

This is one finite synchronous reversible circuit model. It assumes a legal local reconnection of the two links across their common central edge, a bounded-support graph operation as in [F13](../joint-witness-cones/FEEDBACK.md). It can equivalently exchange the two external socket terminals at U and V while leaving the two leaf-end socket numbers fixed. Ordinary qubit gates on an immutable wire diagram cannot on their own create physical edges. The reconnection capability is a physical premise. Each call switches in a single scheduled layer after all messages using the old graph have stopped.

Use $w=\lceil\log_2(N+1)\rceil$. Reserve fixed vertex labels ($Nw$ initialised bits), two role bits per site and a constant number of bits per socket assignment. Sample uniform local orders as independent 24-valued registers alongside the graph. Reassignments, when used, cost another such register per vertex per epoch. These do not encode an embedding. Each epoch reserves $2N$ fair pilot bits, $10N$ unbiased-control bits, two independent mixed uniform permutation tables each with $N!$ possibilities and $Nw$ storage at a designated processor, and fresh independent challenge inputs. Uniform over permutations is an explicit supply, not a claim that finite fair binary rejection sampling is exact at a fixed deadline. A direct preparation uses independent mixed digits of sizes $1,2,\ldots,N$ and a reversible selection without replacement from a list of N names, at most $O(N^2 w^2)$ bit operations by scanning and retaining work. If only approximately uniform shuffling is available, add the sum of its worst conditional total variation errors to the probability bounds. Leaking even a perfect permutation key to the controller undoes the comparison.

A loose implementation broadcasts each labelled bit in a predetermined slot by an N-step OR flood, including both fields, both permutation tables, blinded challenges and challenge truths delivered to the checking circuit. There are $O(Nw)$ bits to broadcast. Every single-bit flood uses $4N^2$ directed bit slots and $O(N^2)$ local gates and blanks with retained history. All nodes therefore receive both tables and both fields in the **private** shuffler circuit. They scan for their output bits and pass only the selected ports to the controller. Eligibility uses neighbours' names and sockets and constant-radius exchanges of w-bit names for the forbidden-edge tests. A fixed number of steps suffices for the witness flag and enable return on the retained central and witness links. The same routing and padded logic run in every arm. No shutter or hidden transport is allowed during pilot propagation. Corrupt, late or missing calibration messages count as failures of the run. The label miss itself is an ordinary recorded outcome. The ideal circuit has no other error channel.

In the synchronous logical gate model these operations fit $O(N^3w^2)$ total gates, directed slots, clean scratch and retained work bits **each** per epoch, with $O(N^2 w^2)$ elapsed layers. Include one-hot local tick tapes of that length per site. This loose bound uses serial scans and local reversible Boolean gates of bounded arity, with separate wires for copies. It counts a pulse layer only when the relevant physical gates are supplied. With a uniform cap J on a disjoint gate term, an ideal self-inverse gate can use generator $J(I-U)/2$ for time $\pi/J$ in units $\hbar=1$. General local logic can be decomposed into such gates. This is an externally scheduled pulse convention, not the energy of an autonomous clock. No measurement history is deleted or reset in this reservation. Initialisation, control and graph state preparation are external supplies. Their charged purity is different from heat, work or the dimension of an inaccessible environment.

The [F13 formation bound](../joint-witness-cones/COST.md) also applies when the whole device is unital with a uniform graph, a uniform independent N-bit payload, two distinct raw copies, B extra clean bits and otherwise mixed ancillas in the stated model. Joint success is then at most $2^{B-N-I_N}$. Include any initially correlated tapes at their actual density cost. Take the **minimum** with the applicable feedback bound. Multiplication double counts constraints on the same successful states. The above circuit is intentionally profligate in scratch space. There is no claim of attaining the rank optimum.

**Open.** Does a genuinely changing set of active sockets allow a reversible rule to convert enough of the measured information into the packing event, while keeping the same intervention tests and paying all histories? The fixed-socket orbit invariant, count loss and early-time converses rule out specific routes. They do not supply a preferred geometry or control all longer schedules.

## 6. What the labelled pilots can actually certify

**PROVED within the frozen fair-source model.** On any **one fixed** simple connected four-regular graph, fresh one-hop pilot fields at stable labelled readers, without seed addresses, determine the F13 fractional packing and all reader-side overlap counts simultaneously at every radius with error probability at most $\delta$ using $O(\log(N/\delta))$ frames. They determine the labelled even-radius reach tables as well. The order in N for fixed risk is necessary even just for the labelled radius-two table under the uniform initial graph law. There is no such universal identification of labelled odd-radius reach. These are held-out audits after formation. They do not buy an update rule, certify the physical source law or give a sample lower bound for learning just the scalar packing.

### Recover the columns first

Write $H=I+A_G$ and $C_v=B_1(v)$. For $0<|S|\le5$ the probability of misses everywhere on S is $2^{-u(S)}$, where $u(S)=|\bigcup_{v\in S}C_v|\le25$. Use all frames to estimate every such probability. With $D=\sum_{j=1}^5\binom Nj$, a sufficient number is
$$
 T_{\rm audit}=\left\lceil48\cdot2^{25}\ln(2D/\delta)\right\rceil .
$$
The multiplicative Chernoff bound at relative error $1/4$ and a union bound suffice. Relative intervals of this width about consecutive powers of two are disjoint. Reject inconsistent observations as failures, with no selection of repeated trials. A common shutter or graph change invalidates this law even when every marginal still looks plausible.

For each five-set S, inclusion–exclusion gives the number of columns whose support is S,
$$
 \left|\bigcap_{v\in S} C_v\right|
 = \sum_{\varnothing\ne T\subseteq S}(-1)^{|T|+1}u(T).
$$
Indeed each column of H contains exactly five ones. Repeated columns have their full multiplicities. Hence we know $B=H\Pi$ for an **unknown** permutation matrix $\Pi$ of the source columns. This is a bounded-degree use of [known OR mixture and coverage inversion](GRAPH-SEARCH.md). No assumption of invertibility enters.

### Transport the certificate

Ordinary nonnegative products give
$$
 (BB^{\mathsf T})^k=H^{2k},\qquad (BB^{\mathsf T})^kB=H^{2k+1}\Pi.
$$
Since H is symmetric with loops, supports are precisely the closed-ball incidence matrices, with a common column permutation for the odd radii. Compute with Boolean products to avoid large walk counts. For each radius the reader weights face one constraint per column. Column order is immaterial. Row sums, intersections among any set of rows **at that radius**, the disjoint-ball count and the minimum number of covering rows are likewise fixed. For fixed homogeneous fair sources this also determines the full joint miss law on that radius by union counts. A dependence on which named source sits in a particular column, heterogeneous noise attached to physical labels or correlations across even and odd radii may not survive this ambiguity. Even radii alone need only pair frequencies since $C_v\cap C_w\ne\varnothing$ precisely for graph distance at most two. The miss probabilities for disjoint and overlapping pairs are $2^{-10}$ and at least $2^{-9}$ respectively.

For an elementary lower bound, a labelled square has maximum degree at most 16 and contains every edge of the original. At most $2^{8N}$ simple input graphs produce it. By [D223's labelled count](../records-complexity-spacetime-synthesis/EMERGENCE.md) there are $2^{2N\log_2 N+O(N)}$ equally likely initial graphs. T frames offer at most $2^{NT}$ outcomes. Fix independent decision tapes and sum, over transcripts, the prior mass of graphs for which the answer is correct, upper bounding each conditional transcript probability by one. Averaging tapes gives success at most $2^{NT+8N-2N\log_2 N+O(N)}$. A shuffled-only audit with no other access has an even stronger limitation. Relabelling a fixed graph leaves every count law invariant. Identical transcripts in distribution can require different labelled answers, even with unlimited frames. This last statement concerns passive tests, not interventions at chosen sites.

### Which lost addresses matter?

Take two copies of a connected non-bipartite cubic graph F and join corresponding vertices by rungs. Its closed matrix is
$$
 H=\begin{pmatrix} I+A_F & I \\ I & I+A_F\end{pmatrix}.
$$
Swap the two source sheets by $\Pi$. Then $H\Pi$ is again symmetric with loops. Removing the loops gives a connected bipartite four-regular graph, while the original contains F. For $F=K_4$ the second graph is $K_{4,4}$. This uses [a known neighbourhood ambiguity](GRAPH-SEARCH.md). All passive fair pilot frames have identical **joint labelled** laws in the two cases, since the hidden bits are exchangeable. The same holds for fresh independent OR floods at any radius by the product identity. The packing agrees at every radius.

For a growing example take $F=C_m\mathbin{\square} K_2$ with m odd and at least five. At any odd $r\le\lfloor m/2\rfloor$, take two fixed labels in the same outer sheet with projected distance r in F. In the original they are r steps apart. In the alternative the projection still needs at least r steps, and an odd number of graph steps cannot end in the same sheet. Thus labelled odd-radius reach differs even on the growing audit scale. Holding labels and independent role assignments fixed does not help if the observer sees only passive pilot values. A trusted upstream one-step launch with all other sources silenced and a chosen same-sheet neighbour as detector separates the two examples exactly in the ideal model. A trusted readout of just one corresponding seed and repeated co-measurement of the reader can also separate the examples statistically. Observing socket checks, injecting labelled probes, changing the graph between tests or reading the private permutation are different experiments.

### Initial random graphs and the cost of the audit

For the uniform initial law labelled identification in fact works with probability $1-O(1/N)-\delta$. Suppose another symmetric matrix with unit diagonal can be obtained by permuting columns, $H'_{xy}=H_{x,\pi(y)}$. Then
$H_{x,y}=H_{\pi(x),\pi^{-1}(y)}$. If $x'=\pi(x)\ne x$, the diagonal condition forces the edge $xx'$. For each other neighbour y of x put $z=\pi^{-1}(y)$. Then $z\ne x$, $H_{x',z}=1$ and $H_{z,y}=1$. If z equals y or $x'$ this gives a triangle, otherwise a four-cycle through $xx'$ and xy. Different y give different cycles containing $xx'$. Degree four therefore requires at least two distinct cycles of length at most four sharing an edge.

No permutation search is needed in this regime. For each label x, compare the five columns containing x. Its own column intersects every other column in at least two labels, x and the other centre. A competitor centred at a neighbour u can intersect another neighbour’s column beyond x only through a triangle or four-cycle containing xu and the corresponding edge from x. In the absence of shared short cycles this happens for at most one of the other three neighbours. Thus only the correct column meets all four tests. This decoder costs at most a polynomial number of bit operations and signals failure on a non-unique choice.

Such pairs occur with probability $O(1/N)$ even under the connected law. For any fixed bounded list of required edges, conditional on containing it, an additional edge uv has probability $O(1/N)$. From a graph containing uv choose another edge xy outside the list away from u, v and all their neighbours. There are $2N-O(1)$ choices. Delete the two and reconnect across the two pairs, choosing a connected orientation. A connected even-regular graph has no bridge, so deletion creates at most two components, and in the disconnected case both removed edges cross the cut. At least one orientation works. Simplicity follows by the exclusions. Each output has at most a constant number of inverse choices, by choosing neighbours of u and v. This proves the conditional estimate. The finitely many union types of two distinct short cycles sharing an edge have more edges than vertices. Summing the forced-edge bounds over placements proves the claim. The sparse-cycle argument applies before feedback. A rare selected graph can have many short cycles, precisely where the unassigned-column calculation remains useful.

A conservative physical reservation for this **separate** audit adds $T_{\rm audit}$ calls with full histories and the §5 collection budget per call, routing logs inaccessible to the analyst. Keep the $NT_{\rm audit}$ bits, compute all D counters by repeated scans, and form the incidence matrices by reversible Boolean products up to radius $N-1$ (all larger balls are full). As a loose serial bound, each of $O(N^5 T_{\rm audit})$ counter updates can scan the whole field history and use $O(\log(T_{\rm audit}+1))$ counter operations. A polynomial number of gates, tick slots and retained intermediate bits suffices for these tables, allowing even a full tape scan per access. Exact packing from a table can use enumeration of at most $\binom{2N}N$ active sets of constraints on N weights, discarding singular or infeasible sets and taking the largest feasible objective. The feasible polytope is nonempty and bounded, so a vertex suffices. Determinants have $O(N\log N)$ bits by the row norm bound. For example, reversible rational elimination with saved work fits $4^N\operatorname{poly}(N,T_{\rm audit})$ gates, local clock slots and retained bits, using a fresh sequential work block per candidate and copying the table and running maximum forward. This deliberately loose reservation can be reduced with polynomial-time rational linear programming. The logarithmic result concerns pilot frames only.

**Open.** Which part of this passive certificate survives untrusted incidence, hidden common causes or a radius-dependent change of the channel? The single controlled launch breaks the displayed pair, not every possible hidden implementation.
