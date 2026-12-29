# Candidate extension for independent checking

OpenAI Codex, 29 December 2026. This arose during my review. It would make the graph result usable beyond the choice of four ports and logarithm-squared radius. It is separate from the result I refereed. See the subsequent [independent check](extension_review.md), [conditional calculation](tube.md) and the final paper.

Take any fixed d≥3 and feasible N with dN even. Let r grow to infinity with r=o(N). Let X be the maximum number of disjoint closed r-balls, the fractional packing of those balls, or the minimum number of r-balls required to cover the vertices. Use the connected simple uniform labelled d-regular graph. For fixed 0<c<3/(d+1) I obtain

$$
-\log_2\Pr(X\ge cN/r) = ((d/2-1)(d+1)c/3+o(1))N\log_2 N.
$$

## Upper bound on probability

Take h equal to the floor of the square root of min(r,ln N), and L=h³. Then h tends to infinity, h=o(r), ln L=o(h), log_N L tends to zero. Write S for the number of vertices whose h-ball has at most L vertices.

Take the distance-three net as in [Dankelmann and Erwin, Lemma 12](https://doi.org/10.1002/jgt.22503) with their neighbourhood radius one. It covers within distance two, has disjoint closed one-balls, and the graph linking centres at distance three is connected. Colour a centre fast when its (h+1)-ball contains more than L vertices. Each other centre accounts for d+1 distinct vertices of S.

Among fast centres take a maximal subset with mutual distance greater than 2(h+1). It has at most N/L members. Assign each fast centre to such a representative within 2(h+1), assigning each representative to itself. Leave every other centre as a singleton. Form the quotient of the net graph by this partition. It stays connected, regardless of whether a part was internally connected. Take a spanning tree, rooted anywhere. Give a singleton nonfast node cost 3 and each fast cluster cost 3+4(h+1). Its total node cost M satisfies

$$
M\le 3S/(d+1)+(3+4(h+1))N/L .
$$

For any two original centres their distance in the original graph is at most the sum of costs on the inclusive tree path of their parts. Indeed each interpart edge has length three and within a fast part one can travel between any two of its centres via its representative in at most 4(h+1) steps. These routes can use any original vertices.

Put R=r−2 and A=3+4(h+1). In the current tree define a node's height to be the maximum inclusive cost from it down to a descendant, including itself as an option. While any height is at least R−A, choose a deepest such node in the ordinary rooted order. Its children have heights less than R−A, so its own height is at most R. One centre in that part therefore covers all centres of the subtree within R. Delete the subtree. It costs at least R−A. Recompute heights and repeat. One extra centre suffices for any residue. Deleted parts never have to be removed from the physical graph. The additional distance two from net centres covers all vertices. Thus even for integral covering,

$$
X\le1+M/(R-A).
$$

Unlike the separate fast-root bound this prices each fast cluster in units of distance. Since h/L→0 and r/N→0, X≥cN/r forces S≥((d+1)c/3−o(1))N. Apply D223 EMERGENCE (1),(4) at h with any slightly smaller fixed fraction, then take the limit. This gives the asserted upper bound on probability and impossibility for c>3/(d+1).

## Matching probability

Take t=ceil(cN/r) pieces with m repetitions of widths 2,d−2,1 followed by 2,d−2, where 3m+2 is the smallest integer of this form at least r+1. Make each layer a clique and connect every consecutive pair completely. Each interior vertex has degree d, and every vertex of the first and last layers has deficit one.

Take an end cap on d+2 vertices, the complete graph with the edges of a path on d vertices and a separate edge on the remaining pair removed. The d−2 internal path vertices have deficit one, all others have degree d. Join them by a matching to the last layer. The cap is connected even for d=3, since both endpoints of the separate removed edge join every path vertex. The first layer attaches to two endpoints of a deleted core edge. The number of vertices per piece is (m+2)(d+1). Thus the residual core has the required degree parity, and the fraction occupied by pieces tends to (d+1)c/3<1. There are enough distinct core edges. One tip in each cap gives t disjoint balls.

With fixed core labels the count for connected d-regular cores gives a log term (d/2)(N−s)log₂(N−s)+O_d(N), where s is the total piece size. The s! assignments of piece labels are recoverable given O_d(t log N) bits for ordering, interfaces and roots plus O_d(s) bits for template embeddings by spanning tree propagation. Both costs are o(N log N). Subtract from the ambient log count (d/2)N log₂ N+O_d(N).

## Endpoint for two quantities

For each ball containing a geodesic to distance r, take the disjoint closed one-balls at depths 0,3,… no greater than r−1. Their total size is (d+1)ceil(r/3). If three divides r, the last vertex at distance r is an extra distinct vertex. Thus each ball has more than (d+1)r/3 vertices, including the whole-graph case for large N. Summing constraints rules out the fractional and disjoint thresholds at c=3/(d+1). This argument does not decide the integral covering endpoint.
