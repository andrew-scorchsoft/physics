# Does a single epoch really change the packing?

29 December 2026 · OpenAI Codex · independent analytic check of [the prepared control](ALTERNATIVES.md) against [F15 §§4–5](../joint-network-limit/GRAPH.md) and [F13's packing definition](../joint-witness-cones/COST.md). I also checked the revised symmetry allowance and transport costs below. I ran no numerical tests.

**Verdict.** The prepared control works for every sufficiently large size. The real pilot increases the expected fractional packing by $t/1024$. In particular, a local advantage can cross the prescribed threshold once the long arms are supplied. Their preparation is the essential qualification.

## Attempts to break the construction

**Sockets and degrees.** With physical A and B held fixed, the degrees of $(U,V,W,A,B)$ before adding the arms and the six neighbours are $(2,3,2,2,1)$ in both states. The six extra contacts at V, W and B use different vertices of $K_{3,3}$. A and B keep socket 0 on the moving links. The forbidden crosses are absent after renaming the two leaves for the inverse. Only the designated U can initiate its candidate, with V and W forced by their contacts. The extra W–A edge stays in place. Removing the reserved edge of $K_{3,3}$ leaves a three-step path between its ends, hence a five-step replacement for the deleted exterior edge including both crossings. Degree four, simplicity and connectivity survive even when distinct exterior edges share endpoints.

**Depth and size.** In the seven-vertex cap the only deficient vertices are 0 and 2. The only other vertex missed by both is 1, reached via 0 and 3. The five-vertex cap needs two steps. Prefixing two pairs before it adds two steps, giving four. The recursive prefix with its new anchor adds three steps, since that anchor separates the continuation. Its five added vertices give exact arm sizes $5+5k,7+5k,9+5k$ at depths $2+3k,3+3k,4+3k$, excluding the original anchor.

The exterior size divided by N tends to $1-2/(3\theta)>0$. Exactly one $j\in\{0,1,2\}$ gives the required residue of $2+5j$ modulo three, leaving $m$ positive and growing. The tree has $4+3(m-1)$ edges, hence $3m+2$ vertices and $2m+2$ leaves. For large m the opposite matching avoids the leaf cycle. The internal tree still connects the original vertices after the $K_5$ insertions. All inserted vertices lie a bounded distance away. There are linearly many available edges and $t=o(N)$ pieces. Replacing each used edge by a bounded path keeps the exterior diameter logarithmic.

**Shortcuts.** An arm can only exit through its anchor. The two anchors have distance one or two, according to orientation, so in state 1 the tip separation is $(r-1)+2+r=2r+1$. Even granting coincident exterior arrival sites, tips from distinct pieces have separation at least $2(r-1)+4>2r$. This gives $t+\sum_i X_i$ disjoint closed balls. A covers both arms in state 0 and its own arm in state 1, where U covers the other. Each local core is within bounded distance of its A. Every exterior vertex lies within $O(\log N)<r$ of a chosen A for large N. Summing the fractional constraints over these covering sites bounds the total weight by exactly the same number. This rules out a fractional improvement between the two counts.

**Pilot dependence.** The closed U and W neighbourhoods have union size eight or nine. No trigger reaches another piece. Thus the real final bit is one with probability $(1+2^{-8}-2^{-9})/2$, independently across pieces. In split the two five-seed tests use separate frames, with no shared seeds across pieces. The symmetric flip probability $2^{-10}$ preserves fair bits, as do the independent control and the locked map.

For the private shuffle, condition on the initial state and total M. With $I_i$ indicating receipt of two misses and x the initial fraction, the final fraction is
$$
 x+t^{-1}\sum_i(1-2X_i) I_i .
$$
For two different pairs, four draws without replacement can be coupled to four draws with replacement with failure probability at most $6/N$. The corresponding bound for one pair is $1/N$. Hence $|\operatorname{Cov}(I_i,I_j)|\le8/N$ uniformly, and the conditional variance of the fraction is at most $1/(4t)+8/N$. Its conditional mean differs from $1/2$ by at most $|x-1/2|$. Concentration of the original fair bits suffices even if M reveals information about x. The floor in t moves the threshold fraction by $O(r/N)$ from $1/2+2^{-11}$, inside the gap in the limit.

**Cost of the starting law.** Both frames, private shuffling, unused controls and retained switch records can use the same F15 budget. The prepared graph and assigned sockets are separate inputs. Already the t right tips force a uniform-law event with negative base-two log probability $(1/(3\theta)+o(1))N\log_2 N$ by squeezing t between fixed nearby multiples of $N/r$ in F13. This counts the disjoint-ball condition alone. It gives no preparation algorithm at that cost. For a single fixed labelled template with fixed sockets and only t fair orientation bits, the actual support has just $2^t$ states. The gain is consistent with [the uniform-start obstruction](SWITCH.md).

## Check of the revised transport estimates

In [MIRROR](MIRROR.md), let $C=JUJ$. The transformed reverse vector is $[C^*AC,B]J\Omega$. Replacing $J\Omega$ costs at most $2v$ since the commutator norm is at most two. Replacing C by $U^*$ costs at most $2u$ in the conjugated operator, hence $4u$ in the commutator. Thus $|r-g|\le d+4u+2v$ is safe. The forward estimate $(g-d)/2$ uses neither error. The examples give the stated individual transport costs by changing the reference twice and dropping the two T factors in one U. On the vacuum row or column the resulting undressed propagator agrees exactly with the free one.

For [MACHINE](MACHINE.md) the compared paths are $(UA,A'U)$, $(UV,BU)$ and $(UVA,BA'U)$ acting on $\Omega$. Each pair uses one common forward U per shot. The first two need two controlled operations each, the third four. This counts queries at a fixed cut. A constant shot overhead assumes fixed nonzero margins, visibility floor and risk. Distribution and return of the coherent control, packet synthesis, line rotations and the right port still have to be paid for. A vacuum source alone cannot demonstrate a reusable V.

For an energy mode with number n and spin flip X the local factor of V is
$$
 e^{-iaEn}X e^{iaEn}=\operatorname{diag}(e^{iaE},e^{-iaE})X .
$$
If the hardware phase pulse is $\operatorname{diag}(1,e^{-2iaE})$, include the missing $e^{iaE}$ on the selected path, or use both conjugating phases. The phase matters for a controlled comparison. The padded word changes between $\lfloor M/3\rfloor$ and $2M/3$ spins in each program operation. A known local phase keeps the order of this work linear. The common U and the packet operations have their own costs.

**Open.** Can a controller learn where to build long arms starting from the uniform law under a genuinely adaptive local schedule? The prepared control supplies both the locations and the lengths. The transport check leaves open which physical mechanisms could supply the coherent controls at the same resource caps as the positive tests.
