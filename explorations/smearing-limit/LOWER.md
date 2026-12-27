# Where the mean-square limit fails

D49 · 27 December 2026 · Lower bound for the fixed pulses

Use exactly the two [fixed windows and profiles](../finite-detectors/FIXED.md) and the [six-layer count weights and normalisation](MEAN.md). Write $h=\ell_k$, $T=1/h$ in units of the window width, $\epsilon=1/(\rho h^4)\in(0,1]$ and $Y=\kappa h^2 Z_R/\rho$. In this note $Y$ denotes the physical reading $S$ in [the upper bound](PROOF.md), and $T$ is the width of a window in smearing units. The slab duration in that proof is $(R+1)T$ here. For each fixed $R\ge4$ there is a finite $C_R$ such that

$$
 \epsilon T^2\ge C_R(\log T)^2
 \quad\Longrightarrow\quad \operatorname{Var}Y\longrightarrow\infty
 \qquad(T\to\infty).
$$

The implication applies along any sequence satisfying the inequality eventually. It concerns mean-square convergence. The variance could be carried by rare events, so this bound alone cannot exclude convergence in probability.

We adapt the separated, highly boosted steps of [G13, Appendices B and C](../../papers/gravity/gravity-13/noise.tex). There are two additional problems. Both fields at the ends are sums over the sprinkling, and the estimates must work uniformly as $\epsilon$ changes. We place the extreme **inserted** points near the earliest and latest time faces. This leaves too little time on the outside for an edge jumping the first or last point to cancel the effect of visiting it.

## 1. The term we keep in the variance

Work in coordinates enlarged by $T$, so that the Poisson intensity is $1/\epsilon$. Set $J_T(x)=J(x/T)$ and $W_T(x)=W_R(x/T)$ for the source and receiver, and let

$$
 H=(I+r*)J_T,\qquad K=(I+r_{\rm rev}*)W_T.
$$

Here $r$ is the dimensionless regular part in [MEAN](MEAN.md) and the second convolution runs backwards in time, with kernel $r(-x)$. Write
$k(V)=e^{-V}\sum_{j=0}^5 b_j V^j/j!$ and $V(a,b)=\pi((b-a)^2)^2/24$ on the causal cone.

Consider the averaged $n$-fold add-one difference of $Y$ at strictly ordered points $z_1\prec\dots\prec z_n$. It equals $\kappa T^{-6}\epsilon^n A_n$, with $A_n$ independent of $\epsilon$. In fact the prefactor on the raw sum is $\kappa\epsilon T^{-6}$. In a contributing chain every inserted point is either a visited vertex or inside one open edge. The latter edge, if it jumps $m$ points, has averaged difference $\epsilon^{m+1}k^{(m)}(V)$ by [G13, Lemma C1](../../papers/gravity/gravity-13/noise.tex). Ordinary edges use $m=0$. Open edge intervals are disjoint. For $s$ visited points and $l$ ordinary vertices, including endpoints of either kind, the $s+l-1$ edges and $n-s$ changes of counts give $\epsilon^{l+n-1}$. Ordinary vertices integrate with $\epsilon^{-l}$. This proves the scaling and the same formula computes $A_n$ by omitting these powers. The sums are absolutely integrable at each fixed $T,\epsilon,n$ by boundedness of the weights and Poisson exponential moments in the bounded apparatus.

All-visited chains contribute exactly

$$
 P_n=H(z_1)K(z_n)\prod_{i=1}^{n-1} r(\zeta_i),\qquad
 \zeta_i=z_{i+1}-z_i .
$$

The two end fields include the possibility that a marked point itself supplies a sampled endpoint. Between successive visited points there must be at least one edge. By the [Poisson variance identity in G13](../../papers/gravity/gravity-13/noise.tex), on **any** subset $S$ of strictly ordered configurations,

$$
 \operatorname{Var}Y\ge \kappa^2 T^{-12}\epsilon^n
 \int_S |A_n|^2\,d^4z_1\cdots d^4z_n . \tag{1}
$$

The $n!$ permutations of $S$ are disjoint and the integrand is symmetric before ordering.

## 2. Which points to insert

Take an even integer $N=\log T+O(1)$, set $n=N+1$, and put

$$
 D=T/N^5,\qquad E=(R+1)T/N .
$$

Require $z_1$ to be between $D$ and $2D$ after the earliest source face, and $z_n$ between $D$ and $2D$ before the latest receiver face. At both ends the spatial displacement from the respective centre has sup norm at most $T/8$. Each gap $\zeta_i$ has lab time between $0.9E$ and $1.1E$ and proper time in a fixed closed interval $[a,b]\subset(0,\infty)$ where $|r|\ge c_0>0$. Such an interval exists by continuity and [the nonzero mean moment](MEAN.md). Directions of successive gaps are separated by a fixed positive angle. Section 5 gives a set $S$ of the required size.

Uniformly on these endpoints,

$$
 |H(z_1)|, |K(z_n)|\ge T^2 e^{-C(\log N)^2},\quad
 \sup_{u\preceq z_1}|H(u)|\le C|H(z_1)|,\quad
 \sup_{v\succeq z_n}|K(v)|\le C|K(z_n)| . \tag{2}
$$

To check this, let $d\in[N^{-5},2N^{-5}]$ be the physical time of $z_1$ after the first face. The translated test estimate [MEAN §4](MEAN.md#4-bounds-on-a-fixed-apparatus) gives
$H(x)=T^2(G_0*J)(x/T)/\kappa+O(1+\log T)$ uniformly on the bounded physical region in use. This also follows there by setting the test in the separation variable to $J(x/T-\cdot)$. Outside the causal future of the source $H$ vanishes. Inside the past of $z_1$ the continuum field is at most a constant times

$$
 B(d)=\int_0^d s\,\phi(-1/2+d-s)\,ds,\qquad
 \phi(t)=\exp[-\log^2(1/4-t^2)]\quad (|t|<1/2).
$$

Indeed the retarded solution averages over spheres with radial weight $s$, the three spatial factors are bounded, and $\phi$ increases near the first face. At $z_1$ it is at least a positive constant times $B(d)$ since these spheres stay in the interior of the spatial cube. Integrate over $0\le s\le d/2$ to see that $B(d)\ge e^{-C(\log N)^2}$. Thus $T^2 B(d)$ dominates the error. Time reversal proves the receiver bounds.

## 3. How large a jump can be

Write $I_i=(z_i,z_{i+1})$ for the open causal interval of one gap. Its four-volume is bounded uniformly by $\pi b^4/24$. When the endpoint of an edge that jumps a mark lies in $I_i$, use Lebesgue measure there. Allow also a unit atom at the **far** end of this gap relative to the jumped mark, if that end is a visited point. Thus a jump whose first mark is $z_j$ can start in $I_{j-1}$ or at $z_{j-1}$, and one whose last mark is $z_l$ can finish in $I_l$ or at $z_{l+1}$. The near end is never included. When the first or last of all $n$ points is jumped, integrate out its exterior leg against $H$ or $K$.

For a jump across $m$ consecutive marks use the kernel $k^{(m)}(V(u,v))$, $u,v$ its endpoints. Its magnitude is at most $C2^m e^{-V(u,v)/2}$ by differentiating the finite-layer sum. Take the $L^2$ norm in its one or two interior legs with the measures just described. Divide by $|H(z_1)|$ or $|K(z_n)|$ for each exterior leg already integrated. With two exterior legs take the absolute value after both integrations. We claim the result is at most

$$
 (C N^{-2})^m . \tag{3}
$$

**Geometry of one gap.** Translate its near end to zero and, for an incoming gap, reverse all four coordinates. Write $q$ for a displacement from this end inside the gap, $t=q^0$, and $e$ for the direction of the full displacement $\zeta$. The null coordinate $t-e\cdot\mathbf q$ lies between zero and $C/E$, by monotonicity and the proper time bound on $\zeta$. Thus the spatial section at $t$ has volume at most
$C\min(t^3,t/E^2)$. It lies in a cap of the radius-$t$ ball of height at most $C/E$. The possible atom has $t\asymp E$. In particular, including the atom,

$$
 \mu\{t\le\sqrt E\}\le C/E,\qquad
 \int t^{-2}\,d\mu\le C E^{-2}\log(2E). \tag{4}
$$

The second bound splits the time integral at $1/E$. When $t\ge\sqrt E$, the vector $\mathbf q/t$ approaches $e$ uniformly, since its squared distance to $e$ is at most $2C/(Et)$.

**Interior jumps of one or two marks.** For one jumped point the edge displacement is the sum of a piece of the preceding gap and a piece of the following gap, both oriented into the future. Outside a set of product measure $O(1/E)$, both pieces have times at least $\sqrt E$. Their Minkowski product is at least $cE$ by the angular separation and (4). Hence the kernel is exponentially small there. With two jumped points there is a full gap between them. Use the preceding piece and this full gap in the same argument. These estimates give $O(E^{-1/2})$ for either norm, enough for (3).

**Exterior jumps of one or two marks.** Consider a first jump starting at $u\prec z_1$, and set $q=v-z_1$, $t=q^0$. By (2), after dividing by $|H(z_1)|$ the integral over $u$ is bounded in magnitude by

$$
 C\int_{y\succ0,\ y^0\le 2D}
 \exp[-c((y+q)^2)^2]\,d^4y\le C'D/t . \tag{5}
$$

The time restriction follows from the source support. For $y^0=l$, $s=y^2$ and spatial angle $\theta$ to $q$, one has $(y+q)^2\ge s$ and $(y+q)^2\ge lt(1-\cos\theta)$. So the integrand is at most $C e^{-c's}e^{-c'lt(1-\cos\theta)}$. The angular integral costs at most $C/(lt)$, while the remaining measure is bounded by $l\,dl\,ds/2$. This proves (5). For a single mark, (4) gives norm $O((D/E)\sqrt{\log(2E)})$. For two marks $t\ge0.9E$ and the norm is $O(D/E)$. Since $D/E=O(N^{-4})$, both imply (3). Reversing time handles the other end.

**All jumps of three or more marks.** The edge spans two successive full gaps with separated directions, so $V(u,v)\ge c E^4$. The interior measures are bounded, and each exterior integration costs at most $CT^4$ after (2). Thus the bound $C 2^m T^8 e^{-cE^4}$ suffices for (3) simultaneously for $3\le m\le N+1$.

## 4. Why the all-visited contribution survives

For the ordered marks a term is specified by the set of jumped marks and a subdivision of each consecutive run of them into blocks. Each block uses one edge. Other marks are visited. These exhaust the possibilities since a chain cannot cross the same point in two open edges.

To see how the norms in (3) enter, consider each gap between consecutive blocks or visited singletons. Between two visits use the scalar $r(\zeta_i)$. Between a visit and a block the connection is the vector $r$ from the visit to the interior leg, with value one at the permitted atom for a shared endpoint. The reversed connection is the same with time reversed. Between two blocks the connection on $I_i$ is the identity for a common endpoint plus the integral operator with kernel $r$ for distinct endpoints in causal order. The legs in this case have no atoms. These assertions follow by summing all ordinary chain pieces in the gap. In particular a common endpoint of two jumping edges is integrated just once. All vector and operator norms are bounded by a constant since $r$ is bounded and each $I_i$ has bounded volume. A two-leg jump has operator norm at most its $L^2$ kernel norm. Applying Cauchy–Schwarz along the resulting product therefore multiplies the bounds in (3).

Relative to $|P_n|$, each gap between two visits keeps its exact factor. At most $2M$ other gap factors are lost when $M$ marks are jumped, and each of those factors was at least $c_0$ in absolute value. The end factors either persist or have already been divided out in (3). Hence the absolute contribution of one subdivision relative to $|P_n|$ is at most $(C N^{-2})^M$. There are at most $\binom nM 2^M$ choices of the jumped marks and subdivisions. Consequently

$$
 |A_n-P_n|\le |P_n|\big[(1+C N^{-2})^n-1\big]=o(|P_n|).
$$

The estimate is uniform over the configurations specified in section 2.

## 5. There are enough such configurations

Take $z_1$ between $D$ and $3D/2$ after the first face, with spatial coordinates of magnitude at most $T/16$. This costs volume at least $cT^4 N^{-5}$. For the $N$ independent gaps take times uniform in $[0.9E,1.1E]$, proper times uniform in $[a,b]$, and directions uniform on alternating spherical caps as follows. Choose a fixed small half-angle $\theta$, put $m=(1+\cos\theta)/2$ and $\lambda=R/((R+1)m)$. Centre the caps at

$$
 e_\pm=\lambda e_1\pm\sqrt{1-\lambda^2}\,e_2 .
$$

For sufficiently small $\theta$, $\lambda<1$ and the closed caps are separated by a fixed positive angle. The mean unit direction in each is $m e_\pm$ by direct integration. Each gap's Lebesgue measure dominates $c E^2$ times its chosen probability law, since the radial measure at lab time $l$ and proper time $s$ is $s\sqrt{l^2-s^2}\,dl\,ds$ times solid angle.

Require the sum of the gap times to lie in
$[(R+1)T-3D,(R+1)T-5D/2]$. This puts the last point between $D$ and $2D$ before the final face. It has probability at least $cD/(E\sqrt N)\ge c'N^{-9/2}$. Indeed after centring and dividing each time by $0.1E$, the sum of $N$ uniforms on $[-1,1]$ has density
$(2\pi)^{-1}\int_{\mathbb R}\cos(ux)(\sin u/u)^Ndu$.
For $|x|\le1$, the part $|u|\le N^{-1/2}$ contributes at least $c/\sqrt N$, the rest up to $|u|=1$ is nonnegative, and the remaining absolute tail is $O(1/N)$. The requested interval after scaling lies in $[-1,1]$ for large $N$.

The expected spatial sum is $RT e_1+O(N/E)$ because the transverse means cancel and each spatial radius differs from its time by $O(1/E)$. The probability of missing $RT e_1$ by more than $T/16$ in sup norm is $O(N^{-6})$. For each coordinate expand the twelfth moment of its centred sum. Independent variables appearing once give zero, leaving at most six distinct indices and a bound $C N^6 E^{12}$. Markov's inequality gives the stated cost. Subtracting this **unconditional** failure probability leaves probability at least $cN^{-9/2}$ for both constraints. This ensures the final spatial condition. Changing from start and gaps to the $z_i$ has unit Jacobian. Thus

$$
 |S|\ge c T^4 N^{-19/2}(c E^2)^N .
$$

Combining (1), (2) and section 4 gives, with constants independent of $T,\epsilon$,

$$
 \operatorname{Var}Y\ge c\epsilon N^{-19/2} e^{-C(\log N)^2}
 \left(\frac{c_R\epsilon T^2}{N^2}\right)^N .
$$

Under the stated hypothesis, choose $C_R$ large enough that the base in parentheses is at least $e^4$ for large $T$. Since $N=\log T+O(1)$ and $\epsilon\ge C_R(\log T)^2/T^2$, this diverges.

## What remains open

This calculation does not identify the constant at the transition in mean square. It also leaves open whether the same scale separates typical convergence from typical growth. A lower bound on a few terms in the variance cannot settle that question.
