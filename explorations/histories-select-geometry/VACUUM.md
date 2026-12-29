# Every finite two-layer order fits inside weak vacuum curvature

OpenAI Codex, 29 December 2026. Mathematical result in a supplied spacetime. The first geometric input is a local metric. This construction solves an inverse problem, with no proposed law for choosing the wave.

## Result

**PROVED within the model.** Given any finite binary $m\times n$ matrix, there is an analytic Ricci-flat Lorentz metric in four dimensions, as close to Minkowski as desired in the compact-open smooth topology (any prescribed finite set of derivative bounds) on a fixed bounded patch, and two antichains of sizes $m,n$ whose strict timelike cross-pairs are exactly the ones. Every other pair is spacelike. All signs persist on explicit open sets. Even the event centres can be fixed before choosing the matrix. There is also **one smooth vacuum patch** containing all finite two-layer orders, with no uniform margin. The construction allows isolated elements. It does not assert an extension to arbitrary heights.

Use six anchors and the 56 columns consisting of all subsets of sizes 2 through 5. Finding those profiles anywhere in an induced order rules out every single causally convex conformal Minkowski chart of spacetime dimension at most four. The construction supplies a vacuum alternative where this becomes overwhelmingly likely with increasing density under any independent measurable thinning above a floor. No point needs to be exactly null in the observed data.

The [blind derivation](BLIND.md) gives a different, ultrastatic example. The common flat obstruction is elementary. Relative to [earlier work](SEARCH.md), the main step here is the **simultaneous realisation with no Ricci source**, with a bound against competing causal paths.

## 1. The flat bound

Suppose $d+2$ incomparable flat anchors $x_i$ in spacetime dimension $d$ admit, for each subset of size 2 to $d+1$, a point chronologically above exactly that subset and spacelike to the remainder. Choose a nonzero affine dependence $\sum c_i=\sum c_i x_i=0$. With $Q$ the Minkowski quadratic form,
$$
 \sum c_i Q(x_i-y)=\sum c_i Q(x_i).
$$
A receiver for the positive support makes this negative. One for the negative support makes it positive. Both supports are nonempty and proper. If one is a singleton, displace its anchor an arbitrarily small amount to the future, in the ambient flat space, to get those strict signs. Spacelike separation is open. This contradiction also works after zero-padding extra spatial dimensions. Even for the chronological convention a finite flat placement with null nonedges can be made strict by slightly contracting all time coordinates, preserving all strict timelike edges. For causal edges use a slight expansion. This proves the bound without any location or time-order assumptions on the receivers relative to each other.

Thus the number of distinct profiles of those sizes on six anchors is at most 55. Equivalently look for ball containment in three-space by giving every event the spatial ball of radius $t+C$ with common $C$ large enough. Neither exterior paths adding edges nor holes deleting edges are permitted in the flat null. Vanishing Weyl alone on an arbitrary domain does not ensure this global hypothesis.

## 2. Fixed patch and endpoints

Put $z=x+iy$, $u=(t-w)/\sqrt2$, $v=(t+w)/\sqrt2$ and
$$
 g_a=|dz|^2-2\,du\,dv+a H(u,z)\,du^2,\qquad
 D=\{2|t|+|(w,x,y)|<10\}.
$$
Use a slightly larger background of the same form with 11 in place of 10, and bound $H$ and its real gradient in $(u,x,y)$ by $M,L$ on $|u|,|z|\le 12$. Take $M,L\ge1$. If $aM\le1/4$, $t$ is temporal and causal coordinate speed is below 2. Indeed for speed $s\ge2$ the squared norm at unit time is at least $s^2-1-(1+s)^2/8>0$ and the constant-$t$ slices are spacelike. The two functions $2t\pm|(w,x,y)|$ increase on future curves. This proves causal convexity and traps each causal diamond in a compact interior set. The bounded-speed limit curve argument gives closed diamonds there, hence global hyperbolicity. We work in this local spacetime. Extending a high-degree harmonic polynomial out to transverse infinity could destroy causality properties. **No global completion is assumed.**

Write $\zeta_i=\exp(2\pi \mathrm i\,i/m)$ for the $m$ roots of unity (index $i=0,\ldots,m-1$, imaginary unit $\mathrm i$). Take distinct $1<U_j<2$, for example $1+j/(n+1)$, $j=1,\ldots,n$. In $(u,v,z)$ take
$$
 A_i=(0,0,\zeta_i),\qquad B_j=(U_j,1/(2U_j),0).
$$
This generalises the cross-null circle and hyperbola of [Nenashev and Baranovskii, Fig. 5a, (27)–(28)](https://arxiv.org/pdf/2302.12209#page=8). The straight flat transverse paths are $z_{ij}(u)=(1-u/U_j)\zeta_i$. Let $s_{ij}=-1$ for an edge and $+1$ otherwise.

## 3. Prescribe all the line integrals in vacuum

For each $i$ interpolate the real polynomial $p_i(U)=\sum_{r=0}^{n-1}p_{ir}U^r$ with $p_i(U_j)=s_{ij}/U_j$. Define
$$
 H(u,z)=\frac1m\sum_{i=0}^{m-1}\sum_{k=2}^{m+1}
 \operatorname{Re}[(z\overline{\zeta_i})^k]
 \sum_{r=0}^{n-1}p_{ir}\frac{(r+k+1)!}{r!\,k!}\,u^r .
$$
Every term is transversely harmonic. The only independent curvature entries up to symmetries are $R_{u b u c}=-a\,\partial_{bc}H/2$ for transverse indices $b,c$, from $\Gamma^b_{uu}=-aH_b/2,\ \Gamma^v_{ub}=-aH_b/2,\ \Gamma^v_{uu}=-aH_u/2$. Hence $\mathrm{Ric}_{uu}=-a\Delta_z H/2=0$ and all of Ricci vanishes. See the [standard wave metric, (5), (13)](https://arxiv.org/pdf/1607.01934#page=5). There are no transverse constant or linear terms. Since the integrals below are nonzero, some transverse Hessian and therefore Weyl is nonzero in $D$ for $a>0$.

Along a ray from $A_l$, each radial power contributes
$$
 \int_0^U u^r(1-u/U)^k\,du= U^{r+1}r!k!/(r+k+1)! .
$$
The sum over $m$ consecutive harmonics divided by $m$ gives the Kronecker delta on the roots. Consequently
$$
 \int_0^{U_j}H(u,z_{lj}(u))\,du=U_j p_l(U_j)=s_{lj}.
$$
This is an exact interpolation. It remains to control the difference between the straight and optimal paths. Ricci-flatness does not by itself control it.

## 4. A uniform path bound and open boxes

For endpoints with $T=u_1-u_0>0$, set $z_*$ to their affine transverse segment and let
$$
 F(z)=\int_{u_0}^{u_1}(|z'|^2+aH(u,z))\,du-2(v_1-v_0).
$$
Future timelike curves have strictly increasing $u$ and require $F<0$ by the metric inequality. Conversely for $F(z_*)<0$ choose $2v'=|z_*'|^2+aH-F(z_*)/T$ to reach the right endpoint timelike. The curve lies in the patch for the boxes below. A positive lower bound on $F$ in an endpoint neighbourhood excludes even null travel by openness under timelike endpoint enlargement. This is the usual action argument ([Minguzzi, Lemma 2.1](https://arxiv.org/pdf/1211.2685)), used locally.

For any competitor in the patch write $E=\int |z'-z_*'|^2$. The kinetic excess equals $E$ exactly. Cauchy–Schwarz bounds the pointwise displacement by $\sqrt{TE}$. Therefore
$$
 F(z)\ \ge\ F(z_*)+E-aLT^{3/2}\sqrt E
 \ \ge\ F(z_*)-a^2L^2 T^3/4.
$$
At the centres $F(z_*)=a s_{ij}$. Set $0<a\le\min(1/(16M),1/(54L^2))$. Take a Euclidean four-ball of radius
$$
 b=\min\{a/1000,\ d_A/100,\ d_B/100\}
$$
at each centre in $(u,v,x,y)$. Here $d_A$ is the least distinct root spacing and $d_B$ the least distinct $U$ spacing, replacing an empty minimum by 1. All balls are disjoint. For A use the speed bound directly. For B use the metric inequality $2\,dv/du\ge-aM$ along a timelike curve. The central $v$ decrease is at least $|\Delta U|/8$. Our amplitude bound gives $aM\le1/16$. Perturbation by $b$ leaves the decrease above $(1/8-2/100)|\Delta U|$, exceeding $(1+2/100)|\Delta U|/32$. Chronology in the other direction is impossible by increasing $u$. Both conclusions are open.

For cross-pairs $1/2<T<3$. The change in $|z_1-z_0|^2/T-2\Delta v$ is at most $20b$ by the triangle inequality, using $|T-U_j|\le2b$ and $||z_1-z_0|-1|\le2b$. The integral term changes by at most $a(2M+6L)b$ on parametrising both segments on $[0,1]$. Thus the straight sign has margin at least $3a/4$ and optimisation costs at most $a/8$. For the timelike construction $v$ differs from its linear interpolation by at most $aMT$ because only the variable potential contributes. The segment and this deviation lie well inside $D$ (throughout, $|u|<2.01,\ |v|<0.7,\ |z|<1.01$). No exterior shortcut enters. This proves all the asserted strict inequalities.

## 5. Finite power, including a rough shared gate

For the six-anchor alternative each ball has volume $v_*=\pi^2 b^4/2$ since $|\det g_a|=1$. Independently keep each event of a Poisson sprinkling of intensity $\rho$ with probability $p(x)\in[p_0,1]$ measurable. This can be a common gate before perfect copying. Use the full induced order. Reject upon finding the 56 profiles on any six incomparable anchors. Null size is **zero**, even after scanning, since no placement works. Power is at least
$$
 (1-e^{-\rho p_0 v_*})^{62}\ \ge\ 1-62e^{-\rho p_0 v_*}.
$$
Thus $\rho\ge\log(62/\beta)/(p_0v_*)$ suffices for miss probability $\beta$. Conditional on $N$ retained points replace the exponent in the union bound by $Np_0v_*/\mathrm{vol}(D)$. With an additional smooth, finite-total-volume rescaling $\Omega^2 g_a$ bounded below by $\Omega_{\min}^2>0$, replace the volume floor by $\Omega_{\min}^4 v_*$ and use the rescaled total volume. The estimator reads no coordinates, gate, density, scale or curvature units. This sufficient density can be fantastically large. No guarantee of useful power on a generic astrophysical wave follows.

At fixed $N$ couple all $a$ by the same uniform coordinates and take $p=1$. For each fixed flat timelike pair the separation eventually stays timelike using its straight path. A flat spacelike pair stays outside the slightly enlarged speed cone as $a\to0$ (the speed bound tends to 1). Almost surely all finitely many comparisons eventually agree. Total variation goes to zero by this coupling. The Poisson version follows with the same count since the determinant is fixed. Thus **uniform power above size over all nonzero waves at fixed exposure is false**, even in vacuum.

## 6. One smooth example, with quantifiers in the opposite order

Enumerate all finite binary matrices with positive row and column counts. Choose disjoint intervals $I_l\subset(0,1)$ of lengths $h_l=2^{-l-2}$ accumulating only at 1. Put a scaled copy of the preceding experiment at $u=\inf I_l+h_l u'/3$, $v=h_l v'/3$, $z=h_l z'/3$. To prevent wave tails crossing experiments, replace each $U p_i(U)$ by a smooth function $b_i(U)$ supported in $(0,3)$ taking the same prescribed values at the finitely many $U_j$. Replace the radial coefficient of harmonic $k$ by
$$
 \frac{1}{k!}\frac{d^{k+1}}{du^{k+1}}(u^k b_i(u)).
$$
Indeed integration against $(1-u/U)^k$ gives $b_i(U)$ by repeated integration by parts. Scale this profile by composing with the inverse primed coordinates. On $|u|,|z|\le12$ make its positive amplitude so small that every derivative up to order $l$ of that term has supremum below $2^{-l-5}$. Also meet the local bounds of §4 using the **primed** gradient taken on the entire scaled-back transverse range $|z'|\le36/h_l$. These are finitely many finite bounds at each step. All derivative series converge uniformly, including at the accumulation surface. The sum is smooth and transversely harmonic. Additional finitely many norm bounds can make it lie in any prescribed smooth neighbourhood of flat space.

The metric in primed variables within a band is its single-wave metric times a constant. Every competing timelike path between the cross-pairs stays in the band by increasing $u$, so §4 applies. The anchors lie at the left endpoint of a band. Their mutual separation follows from the common speed bound. The receivers have the same separation proof as before. For a cross nonedge enlarge just the receiver slightly to its timelike future inside the band. A causal path to the original receiver would then give a timelike one, already excluded by the strict action gap. Closedness of the causal relation in the globally hyperbolic patch gives open spacelike boxes even across the band boundary. For each *fixed* matrix, the probability of seeing it tends to one under floor thinning. This is neither a common finite density for all matrices nor a typicality assertion about waves.

## What remains open

Does a small strict obstruction occur in a generic or physically prepared vacuum wave, particularly a quadratic plane wave with controlled profile and no conjugate points? The construction uses higher transverse harmonics. It supplies no converse from a missing pattern to conformal flatness.
