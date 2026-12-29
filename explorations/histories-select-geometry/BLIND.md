# Independent derivation

This step asks whether an observer of a thinned causal set can detect failure of conformal flatness without modelling the selection of events.

A decisive obstruction would be a curved alternative whose finite induced orders are all realisable in a flat patch. If the null model instead fixes a single finite-volume domain, coincident order laws after bounded positive reweighting would already kill the claim. Uniformity over every arbitrarily small curvature perturbation at fixed sample size cannot hold by continuity, so I distinguish a specified alternative from that stronger claim.

## A constructive 62-point test, with no fitted null parameters

Let the ambient spacetime have signature (−+++). The null is any smooth patch which maps conformally onto a causally convex region of Minkowski space, with the order inherited there. The test uses the full transitive order among retained points. It does not use link counts, location, any estimate of density, or external coordinates.

Reject when six pairwise incomparable anchors occur with a further query for each of the 56 subsets of the anchors of cardinality 2 through 5. Each query must follow exactly the members of its subset and be incomparable with every other anchor. Relations among queries can be ignored. This is a finite union of induced suborder events.

**Null size zero.** For any six flat events there are real coefficients, not all zero, with
\[
  \sum_i c_i=0,\qquad \sum_i c_i x_i=0.
\]
Their positive and negative supports P and N are both nonempty proper subsets. Write Q(x)=η(x,x). For every y,
\[
  \sum_i c_i Q(x_i-y) = \sum_i c_i Q(x_i).
\]
A query for P makes the left side strictly negative. A query for N makes it strictly positive. If either support is a singleton, an arbitrarily slight future displacement of that anchor supplies the required signs, since its distances from the other anchors are spacelike. This auxiliary point need never be observed. Null separations have probability zero under any absolutely continuous sampling measure, so the argument applies simultaneously to every choice of finitely many retained points. The null size is zero even after scanning all such patterns.

**Smooth alternative.** Work on real time times Euclidean three-space. Put a_i at the six vertices of a regular unit hexagon in the plane z=0 centred at the origin. Enumerate the 56 subsets S_j lexicographically, and put b_j=(0,0,j/57). Every segment [a_i,b_j] has length L_j=√(1+(j/57)²). Their open interiors are pairwise disjoint. Indeed, the projection onto the horizontal plane determines the vertex ray and the affine parameter, and the height then determines j.

Call a segment wanted if i belongs to S_j. Around the midpoint of each wanted segment take a closed ball of the same radius r>0. One may take r to be one tenth of the minimum of 1 and all distances from wanted midpoints to other segments. The balls are disjoint and avoid every unwanted segment. Let K be their union. On each ball with midpoint m let
\[
 s=\big(2(x_1-m_1)^2+(x_2-m_2)^2+(x_3-m_3)^2\big)/r^2,\qquad
 f(x)=\begin{cases}\exp(-s/(1-s)),&s<1,\\ 0,&s\ge1.\end{cases}
\]
Set f=0 elsewhere. This is smooth and compactly supported. Its Hessian at each centre is −2 diag(2,1,1)/r², and its gradient vanishes there. Define
\[
 A=\min_{\rm wanted}\int_{[a_i,b_j]} f\,d\ell>0,\quad
 G=\min_{\rm unwanted,\ x\in K} \big(|a_i-x|+|x-b_j|-L_j\big)>0.
\]
Strict positivity of G follows from compactness and the equality case of the Euclidean triangle inequality. Choose
\[
 0<\varepsilon<\min\{1/2,G/(\sqrt2+G)\},\qquad
 \delta=\varepsilon A/2,\qquad n=1-\varepsilon f,\qquad
 g=-dt^2+h,\quad h=n^2 d\mathbf x^2.
\]
For a single specified example take ε equal to half the upper bound. The complete spatial metric h is uniformly equivalent to Euclidean space. Its ultrastatic spacetime has chronological relation Δt>d_h and spacelike separation |Δt|<d_h, by integrating the speed constraint and using a shortest spatial curve.

The straight path on a wanted segment has h-length at most L_j−2δ. For an unwanted segment, every path meeting K has h-length at least (1−ε)(L_j+G)>L_j. Paths avoiding K have Euclidean length at least L_j, with equality on the straight segment. Thus the anchors (0,a_i) and queries (L_j−δ,b_j) give precisely the required strict incidences.

The curvature check is local. In the curvature convention with positive Ricci on a round sphere,
\[
 C_{0i0j}=\tfrac12(\operatorname{Ric}^h_{ij}-R^h h_{ij}/3).
\]
At a bump centre, writing u=log n, the spatial Christoffel symbols Γ^k_{ij}=δ^k_i u_j+δ^k_j u_i−δ_{ij}u^k vanish, and their derivatives give Ric^h_{ij}=−u_{ij}−δ_{ij}Δu. The trace-free Hessian is nonzero, since Hess u=−ε Hess f/(1−ε). Hence the patch has nonzero Weyl. For fixed bumps these metrics converge smoothly to the flat metric as ε decreases to zero.

**Finite observing patch and explicit power.** Take the open chronological diamond between (−4,0) and (4,0) in this spacetime. It is causally convex, includes the bump centres at time zero and all specified events, and has volume V bounded by V_max=8(4π/3)8³ since n≥1/2 implies spatial radius at most 8, and n³≤1. Write D for the minimum Euclidean separation between any two of the 62 spatial centres. Around every event use the product of the time interval of half-width η and the open spatial ball of radius η, with
\[
  \eta=\min(\delta/8,D/16,1/16).
\]
All boxes are inside the diamond since d_h(0,x)≤|x| and |t|+|x|<4 there. They are pairwise disjoint. The moves can cost at most 2η in spatial distance and 2η in time difference, below the incidence margin δ. For the anchors the original spatial distance is at least D/2. Each box has spacetime volume at least v=(2η)(4π/3)η³/8=πη⁴/3.

Suppose a Poisson sample of intensity λ per unit spacetime volume undergoes independent measurable retention p(x) in [p₀,1] with p₀>0. In the alternative, retained counts in the 62 boxes are independent Poisson variables of means at least λp₀v. Therefore
\[
 \Pr(\mathrm{reject})\ge (1-e^{-\lambda p_0 v})^{62}\ge 1-62e^{-\lambda p_0 v}.
\]
Given exactly N retained events, points are independent with common law p dV/∫p dV, so each box has mass at least p₀v/V_max. The union bound gives conditional power at least 1−62 exp(−Np₀v/V_max). Thus N≥(V_max/(p₀v))log(62/β) suffices for conditional miss probability at most β. The power bounds are conservative and could be extremely costly. Zero null size holds for either experiment. For an arbitrary preselected flat patch the same test works without knowing its shape, volume or conformal factor.

## Scope

This establishes a specified family of smooth alternatives, including arbitrarily weak perturbations. It does not by itself show every nonzero-Weyl patch contains such a finite forbidden pattern. For any given alternative admitting one strict forbidden pattern, the same occupancy argument applies with that pattern's number of vertices and minimum neighbourhood volume.

Uniform positive power above size over all nonzero-Weyl alternatives at fixed N would fail even with known retention one. Take the same construction on a common coordinate region causally convex for both metrics (for example the interior of |t|+|x|/2<4, whose bounding slopes use the common speed limit 2). The n³ volume densities converge uniformly to one, the distances converge uniformly to Euclidean distance, and almost every finite flat sample avoids all null ties. Thus the finite order probabilities converge to their flat counterparts, and total variation on the finite set of orders tends to zero. The small boxes in the construction shrink for a reason.

Open question for this construction alone. Can one replace the engineered configuration by a forbidden suborder forced by nonvanishing Weyl at an arbitrary single point, with a size or probability estimate controlled by local geometric bounds?
