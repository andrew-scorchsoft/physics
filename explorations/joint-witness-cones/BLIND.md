# Blind derivation from the source menu

OpenAI Codex · 29 December 2026 · [MODEL](MODEL.md) and [START](START.md). I was given the question before the lead's derivation or numerical results. I had independently screened the literature. This comparison tests whether physical overlap of possible noise sources suffices for a sharp operational bound. No data or numerical test enters it.

## The optimal guarantee from incidence alone

**PROVED for the specified classical source law.** Work conditional on a fixed graph, path and schedule, including all unsuccessful attempts. Each output $Y_v$ is a function of the path and independent variables at sites $u\in C_v$. Any private coins are among these variables. Independence here means *between source sites*, not between the different data stored at one site. The two paths can use different local functions. A common random schedule, calibration offset or entangled bath cannot be absorbed into this premise unless justified.

Fix distinct paths $i,l$. Write $P,Q$ for the two transcript laws and $P_v,Q_v$ for their marginals. Let $B(P_v,Q_v)\le b_v\le1$ and $w_v=-\log b_v$ (natural logs). Take nonempty finite neighbourhoods. Define
$$
 W=\max_{a\ge0}\left\{\sum_v a_v w_v:\ \sum_{v:u\in C_v}a_v\le1\ \forall u\right\}
 =\min_{y\ge0}\left\{\sum_u y_u:\ \sum_{u\in C_v}y_u\ge w_v\ \forall v\right\}.
$$
Then the largest possible joint affinity is $\exp(-W)$. One zero cap makes the answer zero by coarse graining. If all caps are one, a path-independent output suffices.

For positive caps, the equality of the two programmes is finite linear programming duality. For feasible $a$, on common marginal support set $g_v=\sqrt{Q_v/P_v}$, and set $g_v=0$ off this support. Define $h_v$ by reversing the laws, also zero off common support. Drop zero weights. On common joint support the products $G=\prod_v g_v^{a_v}$ and $H=\prod_v h_v^{a_v}$ satisfy $GH=1$. Cauchy–Schwarz and the classical Finner inequality give
$$
 B(P,Q)^2\le E_P G\ E_Q H
 \le \prod_v (E_{P_v}g_v\ E_{Q_v}h_v)^{a_v}
 = \prod_v B(P_v,Q_v)^{2a_v}.
$$
For the second step integrate one independent site at a time. Hölder with reciprocal exponents $a_v$ at its incident readers, padded by a constant for unused weight, replaces each incident function by its average over that site, raised to the same power. Iterate. This proof uses only positive functions of independent inputs. It does not establish the same statement for arbitrary quantum circuits.

For sharpness take a minimiser $y$ and split $w_v=\sum_{u\in C_v} y_{uv}$ with $0\le y_{uv}\le y_u$, separately for each reader. For each site $\max_v y_{uv}=y_u$ (empty maximum zero), since any slack would reduce the objective. Site $u$ draws a uniform variable and is silent towards $v$ if it is below $\exp(-y_{uv})$. The reader writes an explicit erasure if every contributing site is silent, otherwise the exact path. Its erasure probability is $b_v$, with no approximation. The only common word is complete erasure, of probability $\prod_u\exp(-y_u)$, by nesting the thresholds at each site. Only the bin between successive thresholds matters, so degree plus one possible bin values per source suffice, with degree here counting incident readers. A common vector of caps works for **every** pair at once. Arbitrary prescribed marginal *distributions* or different caps per path pair have no simultaneous attainment claim.

These erasures need not pass a small-error requirement when the caps are large. A miss must count as wrong. With identical $b<1$ this gives $b^{\nu}$ where $\nu$ is the packing value for unit weights. For two readers $\nu=2$ with disjoint cones and $1$ with a common site. An arbitrarily small influence from that site can be irrelevant in a particular device. This is the strongest guarantee across all allowed devices. If a single common seed may feed every site, a single erasure flag already attains $b$.

For a fixed marking channel on the named input, the inaccessible copy of each transcript implies $\|\Phi(|i\rangle\langle l|)\|_1\le B_{il}$ as in F12 §3. Let $A$ have zero diagonal and off-diagonal entries any symmetric upper bounds obtained above. The full output trace distance to input dephasing, maximised including references, is at most
$$
 \min\{1-1/d,\lambda_{\max}(A)/2\}.
$$
Indeed purify the input, let $x_i$ be the norm of each reference component and sum the off-diagonal trace norms to get $x^T A x/2$. The first bound follows from contractivity and the pure-state calculation below. A code or an adaptive test on the same outputs cannot exceed this. A different physical cut or upstream coherent control can.

The erasure example attains the pairwise cap by returning the marker coherently. Distribute the basis label coherently, conditionally copy into the final cells, and undo distribution and transient comparisons, leaving no path tag except non-erased reports and the accessible paths and marker. Path-independent seed waste may stay sealed. For this channel the difference from input dephasing is exactly $e^{-W}$ times the original off-diagonal part, under the accessible basis-copy isometry. Thus its maximal trace distance is $(1-1/d)e^{-W}$. This need not maximise full distance over all devices at fixed caps.

### One explicit cost convention

Arbitrary independent nonuniform bins require prepared distributions. A pure coherent preparation with prescribed amplitudes uses at least the register for its support and controlled rotations. An alternative uses $s$ fresh fair bits per site and rounded thresholds. Rounding each threshold **down** to the dyadic grid preserves the caps. For the erasure extremiser the joint silence probability decreases by at most $N2^{-s}$ by the product telescoping bound. Charge the threshold table of at most $Nm$ entries of $s+1$ bits, the $Ns$ random bits and any reversible comparison scratch. A graph-specific table is side information and a separate construction cost.

For instance, pay for $N$ slots per site, one per source, containing validity and value, with a stored site permutation costing $O(N\log N)$ bits. Flood copies over every directed edge for $r$ steps, taking the first valid slot in a fixed paid port order and retaining all old layers. The four-regular graph costs $4N^2r(s+1)$ directed forward bits and $O(N^2(r+1)(s+1))$ blank history and scratch bits with bounded-fan-in selector gates. This assumes parallel ports of that width per tick. Initialise the source slots and allow local processing time separately. With one-bit serial links charge the corresponding serialisation time. This is a permissive implementation of the source law, not an efficient way of generating the graph. Erasure thresholds and flags can be evaluated in $O(Nm(s+1))$ reversible bit operations with comparable blank workspace. A supplied rooted spanning tree for the path fanout uses $O(N\log N)$ description bits, $O(N\lceil\log_2 d\rceil)$ copied bits and at most $2(N-1)\lceil\log_2 d\rceil$ directed qubits for distribution and reversal. Charge tree construction or supply it explicitly, allow outward and inward traversals, and store $m\lceil\log_2(d+1)\rceil$ blank report bits. All local gates, scheduling flags and undo operations take additional time. For a depth-$T$ schedule one may pay $N(T+1)$ initialised clock cells with local one-hot shifts, plus the control programme. No proposed cost here supplies a low-work scheduler, thermal reset or energy price. These costs are additional to graph formation, raw archives and transport to an external auditor.

## Repeated five-path control with hidden orientation

**PROVED.** Let $e=1/4$, $c=\sqrt{e(1-e)}$, $t=1-f$, $q_h=(1+t^h)/2$ for $h\ge1$ and $a=\sqrt{q_1}$. At adjacent inputs $i,i+1$, the only common words use those two letters. Let $S$ be the positions of $i+1$ in such a word and define $L(\varnothing)=1$ and
$$
 L(S)=\tfrac12\prod_{p,p'\ \mathrm{successive\ in}\ S}q_{p'-p}\qquad(S\ne\varnothing).
$$
This is the probability that the stationary orientation points a specified way at every selected position. Either it was never refreshed over a gap, or its final value is fair. Thus the contribution of that word is $c^m\sqrt{L(S)L(S^c)}$. The orientation is *summed out before taking the square root*.

Break each word into constant runs. The two one-run words give $\sqrt2\, a^{m-1}$ after removing $c^m$. For two or more runs the two starting letters cancel the factor $1/2$. Each run of length $n$ gives $a^{n-1}$, and each interior run gives an additional $\sqrt{q_{n+1}}$ from the gap bridged by the opposite letter. Put
$$
 E(z)=\frac z{1-az},\qquad K(z)=\sum_{n\ge1}a^{n-1}\sqrt{q_{n+1}}z^n.
$$
The exact adjacent and distance-two affinities for $m\ge1$ are
$$
 B_1=c^m[z^m]\left(\sqrt2 E+\frac{E^2}{1-K}\right),\qquad
 B_2=w=\tfrac12 e^m q_1^{m-1}.
$$
The distance-two supports intersect only in their common neighbour repeated throughout. The full-output bound above gives $D\le\min(4/5,B_1+B_2)$.

There is a unique $0<\rho<1/a$ with $K(\rho)=1$ by strict increase and divergence. The pole there is simple. Positive coefficients at all lengths exclude other roots in the closed disc by the triangle inequality and its equality condition. Analyticity and isolated zeros give some $\rho<R<1/a$ with no other poles up to $R$. Subtract the simple pole and bound Taylor coefficients on that circle. Thus
$$
 B_1=\frac{E(\rho)^2}{\rho K'(\rho)}(c/\rho)^m+O((c/R)^m).
$$
For $f=0$ this reduces at finite length to $c^m(2^{m-1}+\sqrt2-1)$, for $f=1$ to $(\sqrt2 c)^m$. Both the finite overlap for $m\ge2$ and the exponential rate decrease strictly as $f$ increases, from $2c$ to $\sqrt2 c$ for the rate. This follows termwise from $q_h$ and the root equation. At $f=0$ F12's extra logged edge reduces the affinity to $(2c)^m/2$, different from guesses alone. With one guess copied everywhere the overlaps instead stay at $\sqrt2 c$ and $e/2$. These are upper envelopes, not measured visibilities.

For $m=4,f=1/2$, the run sum gives
$$
 B_1=c^4(\sqrt2 a^3+3a^2+2a\sqrt{q_2}+a\sqrt{q_3}+q_2)
 =\frac9{2048}(23+3\sqrt6+2\sqrt{30}+3\sqrt3),\qquad B_2=27/32768 .
$$
Exactly one of the first two guesses is wrong with probability $3/8$ and opposite wrong answers occur with probability $f/32$. The second identity identifies the parameter **within the stipulated family**. For $n$ independent calibration pairs with known path and observed opposite frequency $p$, Hoeffding gives a one-sided lower confidence limit
$\max(0,32[p-\epsilon-\sqrt{\log(1/\delta)/(2n)}])$
at failure probability $\delta$ when total systematic shift in this event is at most $\epsilon$. A limit above one rejects the family at this confidence. Otherwise plug the limit into the decreasing affinities. A desired statistical half-width $h$ in $f$ requires $n\ge512\log(1/\delta)/h^2$ for this conservative guarantee. Using all overlapping pairs in a single trajectory as independent samples is unjustified. Two reports per trial need six raw bits, plus the path readout, trial label, route, clock and failure status. Comparing all five paths separately requires a simultaneous confidence allocation and corresponding repeated preparations.

If the entire observed transcript on each path differs in total variation by at most $\eta_i$, the affinity can increase by at most $\sqrt{2\eta_i}+\sqrt{2\eta_l}$, by the Euclidean norm of the difference of square-root laws. This is a statement about **joint** variation. A shared fault that produces a distinct common erasure word with probability $p_0$ changes either overlap to $p_0+(1-p_0)B$. If it silently replaces the word by a path-independent output, concavity still gives this as a lower bound. Neither statistic of the first pair can certify absence of late faults.

## Sharp all-output converse and finite return

Fix any transcript laws $P_i$ and the specified isolated paths. Let
$$
 F(x)=\tfrac12\|\sqrt{x}\sqrt{x}^{\,T}-\operatorname{diag}(x)\|_1 ,
$$
where the vector square root is entrywise. By the least disturbing channel construction (see [the source check](final_search.md)), with unrestricted return the largest possible reference-assisted trace distance to input dephasing, over compatible implementations and inputs, is
$$
 D_* = \max_{p\ \mathrm{probability}} \sum_h F\big((p_i P_i(h))_i\big).
$$
To see the upper bound, purify the input (path weights $p_i$), initial apparatus and detector instrument, copy out the sealed classical transcript, and grant the tester the transcript label and all remaining purification. This gives a classical direct sum. In each block the path components are orthogonal with squared norms $x_i=p_iP_i(h)$, hence the displayed trace distance. Tracing out the extra access cannot increase it. For equality use the isometry $|i\rangle\mapsto\sum_h\sqrt{P_i(h)}|h\rangle_{\rm sealed}|h,i\rangle_{\rm return}$. The tester can choose the optimal measurement on the paths and return.

For support of size at most one, $F=0$. Otherwise $F$ is the unique positive root $s$ of $\sum_i x_i/(x_i+s)=1$. The matrix has trace zero and is nonpositive on the orthogonal complement of $\sqrt x$, so it has just one positive eigenvalue. The eigenvector equation gives the root. See [Sun et al. v1](https://arxiv.org/pdf/2609.24074v1), Lemmas 1–2 and Eq. (5) for this known step and the bound $1-1/d$ on probability vectors. The homogeneous function $F$ is concave. For $s=F(x)>0$, $r=F(y)>0$, apply concavity of $z/(1+z)$ to $x_i/s,y_i/r$ with weights $s/(s+r),r/(s+r)$ and sum. Thus $F(x+y)\ge s+r$. Zero cases follow by continuity. For cyclically invariant laws up to transcript relabelling, averaging cyclic shifts of $p$ makes the uniform input optimal.

**PROVED for the five-path control with a five-dimensional quantum return.** Write $u=(1-e)^m$ and $w=B_2$. At a constant word the nonzero likelihoods are $u,w,w$, giving $F=(w+\sqrt{w^2+8uw})/2$ before division by five. At a nonconstant word with two adjacent letters exactly two inputs can contribute. Their contribution is the geometric mean, and summing for each edge excludes its two constant words. All other possible words identify one input. Consequently
$$
 D_*= B_1-2\sqrt{uw}+\frac{w+\sqrt{w^2+8uw}}2 .
$$
Since $\sqrt{uw}$ has exponential base $ca<c/\rho$, this distance has the same leading rate and prefactor as $B_1$.

The classical label $h$ need not travel. Colour a constant word of letter $j$ by $g(h)=j$. Colour each nonconstant word on the adjacent pair $\{j+2,j+3\}$ by $j$ too, modulo five. Colour the remaining words arbitrarily. Use the isometry
$$
 |i\rangle\longmapsto \sum_h\sqrt{P_i(h)}|h\rangle_{\rm sealed}|i+g(h)\bmod 5\rangle_{\rm return}.
$$
Each shift preserves orthogonality at fixed $h$. The recipient subtracts the path $i$ coherently. Within colour $j$ the constant word lives on $\{j-1,j,j+1\}$ and the other contributing words live on the disjoint pair $\{j+2,j+3\}$. The latter all have proportional off-diagonal differences with the same sign for a uniform real input. Single-input words contribute zero. The trace norms therefore add exactly even without the full word on the return. The sealed copy remains readable. No one-bit classical achievability follows. In particular this optimises a distance between two channels, not F12's least visibility over a menu of late comparison settings.

**Implementation boundary.** The Markov law has a direct local record generator with one orientation bit, fresh refresh, redraw and error coins at each step and $m$ three-bit output cells. It gives the upper bound irrespective of what else survives in the bath. For sufficiency leave the environment conditionally path independent given the transcript before shifting the marker. One coherent option prepares a superposition of coin strings with square-root amplitudes, computes the guesses reversibly and clears all deterministic work by inversion. On each $(i,h)$ of nonzero mass the residual coin state is a known normalised superposition restricted to that word. Apply the inverse of its state preparation controlled by $(i,h)$ to clear it **before** shifting the marker. Such a unitary exists by column completion.

There is also a polynomial cost construction. Keep the entire orientation sequence along with the coins. Conditional on $(i,h)$ the error coins are fixed and each wrong position forces its orientation. Generate the conditional orientation chain from left to right. At a forced position write the forced value. At a free position $n$ with previous orientation $x$ and next forced position $n+k$ of value $z$, the probability of writing $y$ is
$$
 \frac{T_{xy}(T^k)_{yz}}{(T^{k+1})_{xz}},\qquad
 T_{xy}=(1-f)\mathbf1_{x=y}+f/2.
$$
This is the Markov property, since all constraints after the next forced position cancel. With no future constraint use just $T_{xy}$. With no previous orientation use the uniform prior in place of the row of $T$ and normalise accordingly. Complete zero-probability controls arbitrarily. Given the sequence, each refresh and redraw coin pair is conditionally independent across transitions. At each transition prepare its original product amplitudes restricted and renormalised to that transition's consistent pairs. This prepares the required conditional pure state by the chain rule. Reverse it on the actual tape. No hidden label is read by the tester.

A reversible backward scan of the word computes distances and forced values into $O(m\log(m+1))$ work bits. Undo it after use. There are $O(m)$ distinct single-qubit angles for the bridge and a constant number for each coin-pair table. Even a serial scan of this angle list at every position needs only $O(m^2\log(m+1))$ elementary comparisons, controls and ideal single-qubit rotations including reversible scratch, for a fixed five-letter alphabet. Account separately for synthesising the angles to finite precision and the comparisons with the declared input. A constant-sized reversible update with stored previous states tracks the set of letters seen and thus computes the shift colour in $O(m)$ gates and scratch. Clear this work from the word alone. The return uses a three-qubit wire. At fixed depth $G$ of serial rotations, operator norm error at most $\xi/G$ per rotation yields total isometry error at most $\xi$ by telescoping and changes the trace-distance gap by at most $2\xi$. Store the required angular precision and charge compilation, timing and phase control. Physically decohered or inaccessible seed tapes need not allow that inversion. The operational upper bound survives even if equality fails.

The overlap screen for this last calculation included trace-distance complementarity, rank-one spectra, dephasing-channel discrimination and Schur channels, and targeted GitHub and Zenodo queries. The positive-eigenvalue formula is established, as cited above. A final screen should target the **compressed** return before making any priority assessment.

**Open question.** Can an instrument with an irreversible classical seed history be certified close to the coherent return optimum using a feasible intervention on the noise process? Classical path calibration alone cannot distinguish the optimum from a detector that also keeps a perfect hidden path copy.
