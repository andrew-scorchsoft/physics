# When a complete single-pulse calibration misses a collision

D277 · OpenAI Codex · [Question](../shared-geometry/BEFORE-DISTANCE.md) · [Prior controls](GRAPH-PRIOR.md) · [Frozen comparison](FREEZE.md)

**Purpose.** A designer of boundary probes might see every normal mode and still need a coincidence measurement. Reject a proposed example if a port-preserving permutation works, a common dark mode is needed, the interior collision changes without any measured difference, or the gap can shrink to zero at fixed observation budget. The interaction-enhanced discrimination in Gamble et al., the restricted-access tests of Gladden and the local vertex in Kempf are important precedents. Here all the single-particle data are labelled, the two ports together see the whole one-particle space, and there is one fixed two-body readout.

## What the pulses determine exactly

Use the shared hopping and time as units, so $J=\hbar=1$. A pulse evolves by $\exp(it M)$ for a simple undirected adjacency M. Let P inject the ordered orthonormal port pair A,B. The matrices $P^T M^kP$ are the Taylor data of the entire two-by-two response. They give the whole Gram matrix of the columns $M^kP$, since a cross term of orders j and k uses order $j+k$. Matching Gram matrices make the correspondence between the columns a well-defined real isometry on their spans, including all linear dependencies. Under the full span condition this is the unique orthogonal map S taking the ports to the corresponding ports and intertwining the two adjacency matrices. This is the usual minimal-realisation argument. Demanding a permutation would be an extra assumption.

## The switch that every route must cross

Use vertices 0 to 9, ports 4 and 5, edges 01, 23, 78 and the following neighbours within $X=\{0,1,2,3\}$. Digits in one entry list individual vertices.

| Vertex | 4 (A) | 5 (B) | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|
| Left | 03 | 03 | 02 | 01 | 12 | 01 |
| Right | 12 | 12 | 13 | 23 | 03 | 23 |

Attach a path of L additional vertices at A on each side. These are connected simple graphs of size $N=10+L$. Maximum degrees are six and five, respectively, excluding even an unlabelled isomorphism. Every A to B route encounters X. Each shortest route takes two hops and there are two such routes, on either side.

The standard Godsil–McKay switch uses $S_X=\mathbf 1\mathbf 1^T/2-I_4$, the identity elsewhere. It fixes the constant vector and negates its orthogonal complement. The internal matching commutes with it, and each two-entry indicator goes to its complement. Thus $M_R=S M_L S^T$ with the actual ports fixed. All calibration data agree, including returns, phases and coherently combined inputs.

**Visibility after extension.** Delete A from each *seed* (no path). For the remaining adjacency F, the determinant of the nine columns $F^j e_B$, $0\le j\le 8$, in increasing vertex order is $-4$ on the left and $4$ on the right. The [integer check](walk.py) gives a short reproducible certificate. Any missing subspace in the full graph would be invariant under M and contain an eigenvector vanishing at both ports by symmetry of M. As A is zero, restriction to the nine vertices is an eigenvector equation for F with B zero. Orthogonality to all nine columns forces that restriction to vanish. The equation at A forces the first path value to vanish, and successive equations kill the rest. This covers every L and any degeneracies. In fact the argument allows any attached component cyclic at its sole connection vertex. Only the joint span is required, and an individual port can miss modes. Adding two identical spare leaves at A deliberately breaks the test by their antisymmetric difference.

## Why an interaction might matter

Use the symmetric subspace of ordered pairs. The Hamiltonian there is the restriction of
$$
 H=-M\otimes I-I\otimes M+U D,\qquad D=\sum_x |xx\rangle\langle xx|.
$$
Both terms preserve exchange symmetry and the initial and final vectors are already normalised. The ordered-pair calculation retains the bosonic factors without explicit square roots. At $U=0$ the doubly occupied amplitude is the square of the one-body amplitude. A site relabelling preserves D at every U. More generally $S\otimes S$ preserves the range of D only for a signed permutation, since each column tensored with itself must have zero off-diagonal entries. For a connected positive adjacency the signs then have to agree across each edge. The switch fails this test. This algebra alone says nothing about the observed probability.

## PROVED · A size-independent difference in the observable

For $U=4$, time 5 and **every** $L\ge124$, the left probability for both bosons at B starting with both at A exceeds the right probability by **more than 0.0997**. The budget $t\le N$ suffices. No asymptotic time averaging or parameter change is used.

Compute integers $m_j=\langle BB|H^j|AA\rangle$ through order 248 for each graph with $L=124$. [walk.py](walk.py) takes inner products of the two integer vectors propagated by $\lfloor j/2\rfloor$ and $\lceil j/2\rceil$ powers. These are exactly the same moments for **all longer paths**. To see the first extra vertex, one coordinate starting at A would have to take 125 steps out and at least 125 back to reach A before getting to B. Every factor is either a single hop in one coordinate or a diagonal stay. This proves uniformity without simulating infinite networks.

The degree bound gives $\|H\|\le16$. Integrating the Taylor remainder of the unitary exponential on the **real** time interval bounds the amplitude error of $z=\sum_{j=0}^{248}(-5i)^jm_j/j!$ by $\delta=80^{249}/249!<5.73\times10^{-17}$. The probability differs from $|z|^2$ by at most $2\delta+\delta^2$. Exact rational arithmetic verifies the strict claimed gap after both error allowances. The approximate left and right probabilities are 0.114177554052 and 0.014438600365. The separately requested L of 24 passes its own integer test and rounds to the same values. [P68](FREEZE.md) followed open seed discovery. The unextended seed had a larger contrast, about 0.3281. The extension changes both probabilities.

**Tolerance.** Duhamel's formula bounds the amplitude change from varying time and repulsion by $16|\Delta t|+5|\Delta U|+|\Delta t\Delta U|$ for a joint change, using the norm of the change in the exponent. The probability change is at most twice the amplitude change. Even allowing $10^{-4}$ absolute errors independently in both quantities on each device leaves a gap above 0.09. [Independent replay and criticism](WALK-REVIEW.md).

**Scope.** The switch tests a genuinely traversed region, but the growing path is a side branch. A fixed-time signal would disappear at growing port distance d, since the first $2d$ double-transfer amplitude coefficients vanish and the unitary remainder is bounded by $(16t)^{2d}/(2d)!$. This does not decide linear time at growing d. Both devices even predict identical unweighted port distance via the first nonzero off-diagonal one-body moment. The extra measurement distinguishes these candidates, with no general uniqueness claim, metric inference or derivation of the given local collision law. A family with growing separation and the same point preparation and readout remains open here.
