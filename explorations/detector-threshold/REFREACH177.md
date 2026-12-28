# D177 review of the accessible information bound

28 December 2026 · OpenAI Codex · [Proof](REACH177.md) · [Benchmarks](PLAN177.md)

A simulator choosing a pair of poses needs to know whether a better overlap or a different decoder could beat these ceilings. I tried to break the bound using coincident windows, arbitrary rotations, selection from earlier groups and the rounding of the spatial sums.

**PROVED within the stated model.** I found no failed inequality in the proof or its finite arithmetic check. This review covers the bound on discrimination. It does not test the separate [four-window estimate](CAP177.md).

## Does the enlarged observation suffice?

The [count inverse](../smearing-limit/PROOF.md) uses fixed coefficients. Every vertex and every point counted on an edge belongs to the causal interval of that chain's two endpoints. All endpoint times satisfy $|s|\ge1.5$, so the revealed outside pattern has the same law at either field. Conditional on it, the accessible part of the pulse is a fixed set. Including the **union** keeps private points that could carry information even when the overlap vanishes. The two independent hit events belong to a single pose. Coincident windows across poses can make the sum overcount, which is safe.

For one group the denominator after rationalising the difference of square roots and squaring is at least $4(0.998)$. The Poisson affinity introduces another factor of two in the denominator, cancelled when squaring affinity for total variation. If even the group size $m$ depends on earlier data, induct on the remaining scalar budget $l$. Each outcome leaves at least $\exp[-(l-m)a^2H/(8\cdot0.998)]$ as the conditional affinity of the tail. Multiply by the current bound and average over any random choice made before the draw. This also handles early stopping by padding.

## Can rotation or a grid boundary defeat the enclosure?

The moment symmetries apply to the true one-pose measure before taking any grid bounds. In particular the sign of $A$ reverses with $s$, which suffices after integrating over time. For a unit vector $u$ each cross term of its fourth moment is bounded by $2L_4u_i^2u_j^2$, so the total is at most $L_4$. The centre contributes at most $r^4 M(1)+6r^2L_2$ to the two fourth powers together. The rounded moment table alone gives $174.79734683867$ in millionths.

At time index $i$ and axial index $j$, the receiver has upper time gap $(160-i)/64$ and lower signed offset $(-j-1)/64$. The latter shift matters at a cell boundary. In [the spatial code](reach177.cpp), the radial cutoff is safe because the positive numerator before subtracting squared distance is at most four times the grid scale 64 times the maximum time gap in grid units. The use of lower transverse edges is legitimate for the integral over the symmetric square, even though the integrand for one fixed endpoint need not decrease. I checked the integer ranges and the direction of every rounding step.

As a separate numerical check I calculated all seven spatial sums at zero-based time indices 0, 5, 9, 14, 32, 55 and 63. For $h=1/8$ I used the successive area formulas $0,x^2/2,h(x-h/2),h-(1+h-x)^2/2,h$ with breaks at $0,h,1,1+h$. I used a moving square average in SciPy and evaluated the Taylor polynomial directly. All 49 integer sums agreed. This spot check supplements the full [rational calculation](check_reach177.py), which I reran with its assertions enabled.

## What the numbers imply

The full run gave $0.0001747865387146261$ for the moment bound. With the weaker $H=0.000175$, the three success ceilings in per cent are approximately $50.468165$, $54.671513$ and $64.486353$. I also checked the strict comparisons using the odd Taylor lower bounds for $e^{-x}$ of degrees 1, 3 and 3 respectively. Degree 9 suffices to put the exponential above $0.19$ at 18.9 billion pairs, excluding 95% success on both fields. The squared duration gap $1/51-3/205>0.004$ makes the two success intervals disjoint.

Choosing between two second poses after observing one bit costs three poses in the enlarged experiment. The resulting ceilings are below 50.58% at a million pairs and 67.56% at a billion. An unrestricted choice from a continuous first reading remains outside this argument. The bound leaves open the attainable gain below the ceilings.
