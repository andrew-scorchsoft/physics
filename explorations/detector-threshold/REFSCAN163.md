# D163 review of the two scans and five original poses

28 December 2026 · OpenAI Codex · [Shared scan §§1–2](SHARED163.md) · [Five poses](FIVE163.md)

The distinction matters for a designer deciding whether to reuse the same sample. I tried to break the common box, to find two different pair lists with the same scalar data, and to distinguish the alternatives by cross-correlating the five original poses.

## A false intermediate bound and its repair

**FALSE** in the initial §1. The whole causal hull need not have axial extent at most $5/2$ from the midpoint. Write $q$ for the local axial coordinate and put the other two spatial coordinates at zero. The path through
$$
 (s,q)=(-2.49,-1.51),\quad(2,2.9),\quad(2.49,2.49)
$$
has two strictly timelike steps and endpoints inside the windows.

The proposed box still works. Every intermediate point satisfies $s-1\le q\le s+1$ from the receiver and source constraints respectively. If $|s|\le3/2$, then $|q|\le5/2$ and the transverse bounds from [FINITE134 §2](FINITE134.md) give $|z|\le(5/2)(1+b)/\sqrt{1+b^2}<3$. If $|s|>3/2$, the nearer endpoint in time is less than one time unit away. Thus the local transverse coordinates have magnitudes below $3/2$ while $|q|\le7/2$. Now $|z|\le3/2+7b/2\le2.2$ and $|x-2|\le0.041+7/2+3b/2<4$. The windows also fit. For single-pose reversal restrict the process to that pose's invariant hull, since the full lab box need not be invariant about its shifted centre.

## Can one hide a different pair list?

I found no obstruction to §2 under the stated good event. I checked the pulse against [FIXED §1](../finite-detectors/FIXED.md) and the reading against [PROOF §1](../smearing-limit/PROOF.md). Moving the windows changes the two endpoint weights. All points of a given open diamond remain available for the chain and its edge counts, even if another point changes its role as an endpoint. The common positive normalisation may be irrational. Only the matrix after factoring it out must belong to a countable set.

* At the first right boundary, the ratio of ending factors for slopes $c_1,c_2$ has leading power $-2\log(c_1/c_2)$ in distance to the boundary. The remaining factor in the ratio tends to a finite nonzero constant. An analytic germ quotient has integer order, so the two groups cannot cancel unless both analytic multipliers vanish identically. Within either group, dividing out the common factor leaves distinct shorter products. This also handles competing lists which share many of their factors.
* For fixed discrete data, the difference depends smoothly on at most $2\cdot200\cdot3$ parameters in a neighbourhood of any admissible pair of lists. For each multiplicity pattern, using the derivative one order below the multiplicity makes the sample-coordinate Jacobian invertible, even for repeated samples. The local graph covers collisions of that pattern only, which suffices because the patterns are countable. Projection to the 1,201 shifts therefore removes a null set uniformly over the lists. The compact exhaustion gives a measurable list even when multiple parameter vectors represent it.
* The sign of the known slope in (1) recovers each intercept from the factor centre, even when zero lies outside the interval of positivity. Taking the two means cancels the axial offsets. Distinct pairs sharing one endpoint still have different projected midpoints almost surely. For a matched pair, two candidate separation maps with different linear parts agree only on a proper affine subset. The only common linear parts are $I,-I$, and the latter has distinct offsets. Conditioning on any finite Poisson count gives absolute continuity, so these exclusions cost zero probability, even if causality and the chain sum further restrict which pairs are kept.

## Can correlations defeat the five-pose bound?

The $y$ pose turns about the same midpoint as the $x$ pose, as specified in [TURN103](TURN103.md). Keeping $z$ fixed and reversing $s,x-2,y$ swaps the ends of **each** labelled pair at any of the stated displacements. The map also preserves the union of the transformed pulse boxes. The homogeneous process outside that union can be restricted to the remaining hulls and reversed with it. In particular the joint reading law is unchanged by one common sign flip within a draw.

For a check on the tightest single-box bound, the $p=37$ moment ratios are $m_2/m_0=3/153$ and $m_4/m_0=15/(153\cdot155)$ from the beta integral. In the turned pose at $d^2=41/50$ they give $Q\simeq1.148943$, below 1.149. The squared norm on the union is bounded by the sum even with overlaps. With $A=5\cdot1.149$, independent group signs give a second moment at most $\exp(Na^4 A^2/2)$ against the homogeneous process. Summing the two total variation bounds gives $\sqrt{\exp(Na^4 A^2/2)-1}$. The duration gap $1/51-3/205>0.004$ forces this to be at least 0.9, recovering the stated lower bound.

This review covers the scan decoder and lower bounds only. It does not certify a nonzero difference in a particular decoded statistic, robustness to finite precision or an attainable rate for the original five poses.
