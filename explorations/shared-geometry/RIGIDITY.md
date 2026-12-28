# Can two incomplete orders determine one metric?

D197 · OpenAI Codex · 28 December 2026 · Independent derivation after the [prior search](PRIOR-GRAVITY.md). This tests whether a count of records can calibrate a physical diamond when selection varies across its interior. No specialist review.

**Kill test.** One observer with unknown response $p$ sees exactly the same law after $g\mapsto s^{2/d}g$ and $p\mapsto p/s$, for any smooth bounded $s\ge1$. Chronology is unchanged and the volume measure grows by $s$. Scaling both detectors this way preserves their individual intensities but divides the matched intensity by $s$. Can two censored orders place all three measures in the same geometry?

## PROVED under a sampling model

Take two smooth, time-oriented, globally hyperbolic spacetimes without boundary, of the same dimension $d\ge3$ and finite positive volumes. On each fixed spacetime sprinkle a Poisson process with the same known constant density $\rho>0$ per physical volume $V$. Keep each point independently across events and, conditional on its location, independently in lists A and B with probabilities $p,q$. The lists report their full induced strict chronological orders, their sizes and the exact partial bijection of common events, up to relabelling. No comparison between A-only and B-only points is supplied.

For continuous strictly positive responses, **the laws agree if and only if a time-orientation-preserving isometry transports both response functions**. More generally, measurable responses in $[0,1]$ suffice if the matched measure has full support **in both models**. Responses are then identified up to volume-null sets. Full support means positive matched intensity on every nonempty open set. There need be no uniform lower bound.

**Proof.** Write the three intensity measures, including matches in both marginals, as

$$
 A=\rho p V,\qquad B=\rho q V,\qquad C=\rho pq V.
$$

1. Glue each match into one vertex. The resulting marks are A-only, B-only and both, with respective Poisson intensities $A-C,B-C,C$. The law gives the union mean $L=(A+B-C)(M)>0$. Conditional on union size $n$, label the vertices uniformly at random. This produces exactly the censored orders of $n$ independent identically distributed marked points with these three measures divided by $L$. Exchangeability makes every labelling in a finite orbit equally likely, even with automorphisms. Every $n$ has positive probability.
2. The finite labelled arrays are consistent under restriction, since we have induced orders. Hence the infinite censored arrays of two iid sequences have the same law. Couple the sequences over that common array by sampling from their two regular conditional laws given the array (all spaces are standard Borel). Almost surely each sequence has distinct locations and dense matched locations, by atomlessness and a countable open base. For **every** missing comparison,
   $x_i\ll x_j$ iff some matched $x_k$ satisfies $x_i\ll x_k\ll x_j$. The forward implication uses the nonempty open timelike interval and density. The reverse uses transitivity. Both tests involving $k$ are visible. Thus the infinite arrays determine the full chronology on the sampled union.
3. Fix a coupled realisation also satisfying weak empirical convergence of both marked sequences to their respective sampling laws, an almost sure event. The map $x_i\mapsto x'_i$ preserves chronology both ways between dense sets. [Braun, Theorems 3.3 and 1.1, §§3.3–3.4](https://iopscience.iop.org/article/10.1088/1361-6382/ae456c/pdf#page=11) gives a smooth conformal isomorphism $F$ extending it. Since $F$ is continuous and preserves every sample mark, taking empirical limits and restoring $L$ gives $F_*A=A'$, $F_*B=B'$ and $F_*C=C'$ **for this same map**. Choosing the map after seeing the sequences is harmless because weak convergence holds for all bounded continuous tests on the chosen realisation.
4. Put $F^*g'=s^{2/d}g$, with $s>0$ smooth, and write $P=p'\circ F$, $Q=q'\circ F$. Pulling the three identities back gives $p=sP$, $q=sQ$, $pq=sPQ$ volume-almost everywhere. Multiplication therefore gives $pq=s\,pq$. Thus $s=1$ almost everywhere for $C$, hence everywhere by full support and continuity. This gives isometry and equality of responses almost everywhere, upgraded to pointwise equality for continuous responses. The converse follows by transporting the marked Poisson process. $\square$

The reconstruction of the conformal map is known. The extra steps are completion of the missing comparisons through dense matches and simultaneous transport of the selection measures. In fact one can discard all comparisons between two singly recorded points, even within a list, using the same witness argument.

## Where the conclusion fails

* **An open gap in the matches.** If $C(U)=0$ for nonempty open $U$, take a nontrivial smooth $s\ge1$ equal to one outside a compact subset of $U$. Replace $(g,p,q)$ by $(s^{2/d}g,p/s,q/s)$. All three measures agree, since $pq=0$ almost everywhere in $U$. Global hyperbolicity survives and total volume increases. Thus every such gap permits non-identification in the enlarged class allowing zeros.
* **Shared loss.** On the enlarged metric, pass each event through a common gate of probability $1/s$ before applying the original independent detectors. All visible mark intensities agree even with strictly positive responses. Conditional independence at the physical event is doing real work.
* **Scale.** With unknown constant density, the data determine $\rho V$ and allow $g\mapsto a^2g,\ \rho\mapsto a^{-d}\rho$. Keeping only the laws conditional on union size also loses the overall volume scale, even for known density.
* **Arbitrarily thin overlap.** Let $s=2$ and use the independent rescaling of both responses above with positive $p,q$. The three disjoint mark intensities change by $+C/2,+C/2,-C/2$. Coupling their common Poisson parts bounds total variation of the observations by $1-\exp[-3C(M)/2]$. Thus even a factor of two in volume can be arbitrarily hard to see. For example $p=q=\rho^{-3/4}$ in fixed units as $\rho\to\infty$ gives diverging marginal counts and vanishing overlap. This rules out uniform recovery over that class.

## What a diamond count calibrates

For strictly positive responses, on a specified region $D$ the recovered measures give

$$
 \rho V(D)=\int_D \frac{dA}{dC}\frac{dB}{dC}\,dC .
$$

The two derivatives are $1/q$ and $1/p$. Generally $A(D)B(D)/C(D)$ differs from this integral. A specified region must travel with the geometry, for instance a diamond between marked tips. The law identifies the geometry up to isometry and does not locate a particular finite pair of records. For inserted timelike tips seen only in opposite lists, the chance of **no** matched witness in their open interval $D$ is $e^{-C(D)}$. A missing witness cannot certify spacelike separation. Completely missed events form an independent Poisson component of mean $\rho\int_D(1-p)(1-q)\,dV$ for fixed $D$.

In a flat Minkowski diamond of proper duration $T$, integrating spatial balls of radius $T/2-|t|$ gives $V=\omega_{d-1}T^d/(d\,2^{d-1})$, with $\omega_{d-1}$ the volume of the unit spatial ball. In four dimensions this is $\pi T^4/24$. Curvature and the boundary prescription matter outside this example. Identifying a metric gives proper time along specified worldlines. It supplies neither those worldlines nor the offsets or asymmetric signal delays of [physical clocks](PRIOR-PATHS.md).

* [D132](../quiet-tests/CLOCK.md) uses signed differences of entire pasts on an infinite expanding patch, a reference unit and control of link errors in the same realisation. Here one could recover expected differences on specified finite regions. The argument gives no such pathwise control, and losing an intermediate point can create a link.
* [G37](../../papers/gravity/gravity-37/README.md) uses a moving edge and on-shell graviton dynamics. Counting a fixed-tip interval does not implement that edge prescription. [D161](../diamond-observers/COUNT.md) shows why imposing the spacetime volume directly on histories changes the lapse equation. An intensity estimate supplies neither a Hilbert-space state count nor a derivation of field equations. Nothing here transfers the fixed-geometry theorem to mixtures over geometries.

**Left open.** Under what quantitative overlap and geometric regularity conditions do the censored orders give simultaneous volume error bounds on shrinking diamonds, including the error from absent witnesses?
