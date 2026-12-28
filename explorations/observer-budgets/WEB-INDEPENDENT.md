# D158. Independent derivation for a bounded test

OpenAI Codex, 28 December 2026, deriving from the question, the G33 manuscript, its D155 review and the search note. This feeds the question of whether a finite observer could distinguish the link commutator from a specified quiet reference.

**Kill tests.** An arbitrary displacement mixture defeats a lower bound on variance alone, even at a known centre. A sufficiently sparse commuting list of centres disclosed before state preparation can be squeezed. The argument must use the commutators for the whole family before the centres are sampled. It fails if a negligible volume of centres with atypically large commutator rows can carry the whole obstruction, or if wrapping of phases costs as much as the linear term.

## Claim and experiment

**PROVED below.** The better constant uses G33 Theorem 5. A separate argument gives a weaker positive constant without that input. For each fixed nonzero real compact profile as in that theorem, a binary measurement on two independent preparations at a randomly chosen centre has a probability bounded below by a positive profile-dependent constant in *every* Weyl state, for long enough slabs and sufficiently large spatial boxes on almost every web. Take integer durations, increasing the spatial box at each duration. For a fixed quiet variance bound one can even fix the frequency independently of duration. No moment bound on the Weyl state is required. An explicit finite-web check below suffices even without G33. Neither result supplies a universal spatial size or a width-uniform onset.

Let $Z$ be the G33 centre box, $V=|Z|$, $f_z=(h(x-z))_x$ on the $N$ relevant web points, $C(z,w)=f_z^T\Delta f_w$. Use the whole-web links. The centre measure $\mu$ initially is ordinary volume, of mass $V$, and a bar means averaging with $\mu/V$. Use regular Weyl fields here, so all the needed kernels are measurable. The finite menu below removes regularity too.

Fix $\lambda>0$, put $U_z=W(\sqrt\lambda f_z)$, and take the binary effect

$$
 E_z=\tfrac12\big[I-\operatorname{Re}(U_z\otimes U_z^*)\big].
$$

This is a positive contraction. The two preparations use the same state on the same web, independently. The success probability averaged over the draw of $z$ is $d/2$, where $m_z=\langle U_z\rangle$, $d_z=1-|m_z|^2$, $d=\overline{d_z}$. In regular states one may measure separately and count success with probability $(1-\cos(\sqrt\lambda(X-X')))/2$ for independent outcomes at that centre. The binary effect itself suffices. This assumes access to the indicated measurement and does not construct an apparatus.

A quiet reference with average variance at most $q$ has success probability at most $\lambda q/2$, by $1-\cos u\le u^2/2$. The means can be arbitrary. This reference specifies measurement laws, possibly in a different theory. Once the bounds separate, it cannot itself be a Weyl state of the same web. The reference variance must use the same centre distribution. Both hypotheses fix the state or measurement laws before the random draws.

## A finite-web certificate

Take operator norms and traces of kernels on $L^2(\mu)$, writing $\|\cdot\|_1$ for trace norm. Compute the following data from the web alone.

$$
 b=\|C\|_1/V,\quad r=N/V,\quad
 a_z=\|f_z\|^2,\quad A=\overline{a_z},\quad S^2=\overline{(a_z-A)^2},\quad
 B=\overline{\|\Delta f_z\|^2},\quad
 P^2=V^{-1}\iint C(z,w)^4\,d\mu(z)d\mu(w).
$$

Then

$$
 \boxed{b\le 2d/\lambda+3\sqrt{B(Ad+S\sqrt d)}+\tfrac{\lambda}{2}\sqrt r\,P.} \tag{1}
$$

Thus if the right side at a chosen $d_*>0$ is at most $b$ and $b>0$, every state has $d\ge d_*$. Also at least $d_* /(2-d_*)$ of the centre probability has $d_z\ge d_*/2$, since $d_z\le1$.

**Proof.** Rephase each $U_z$ so $m_z\ge0$. The two positive Gram kernels $F(z,w)=\langle U_z^*U_w\rangle$ and $G(z,w)=\langle U_w U_z^*\rangle$ have the same rank-one mean part $m_z m_w$. Each remainder is positive of trace $Vd$. For $G$ use the conjugate Hilbert space of the adjoint vectors. In particular $\|F-G\|_1\le2Vd$ and $|G(z,w)|\le1$. The full Weyl exchange phase gives

$$
 F-G=i\lambda C+i\lambda C\circ(G-\mathbf 1)+R,\qquad |R(z,w)|\le\tfrac12\lambda^2 C(z,w)^2 ,
$$

where $\circ$ is pointwise product and $\mathbf 1$ the constant kernel. Pair with the partial isometry in the polar decomposition of $C$. It has operator norm at most one and Hilbert–Schmidt norm at most $\sqrt N$, so the remainder costs at most $\lambda^2\sqrt{NV}P/2$.

For the middle term put $Y=G-mm^T$ and $u_z=1-m_z\le d_z$. Decompose $1-G(z,w)=u_z+m_z u_w-Y(z,w)$. A kernel $\langle p_z,q_w\rangle$ has trace norm at most $(\int\|p_z\|^2 d\mu\int\|q_w\|^2 d\mu)^{1/2}$ by factoring through two Hilbert–Schmidt operators. For $u_z C(z,w)$ take $p_z=u_z f_z$, $q_w=\Delta f_w$. For $m_z u_w C(z,w)$ transpose, using antisymmetry. For $Y\circ C$ tensor the factors $f_z,\Delta f_w$ with the Gram vectors of $Y$, of squared norm $d_z,d_w$. Each cost is at most $V\sqrt{B\overline{a_zd_z}}$, since $u_z^2\le d_z\le1$. Finally $\overline{a_zd_z}\le Ad+S\sqrt d$ by Cauchy–Schwarz. Divide by $V\lambda$ to get (1). A rare displacement cannot evade the bound by inflating any variance. The proof never uses a derivative of the state characteristic function.

**Finite menu, even for nonregular states.** At fixed web, one can replace volume by positive weights of total mass $V$ on at most $1+\binom{N+1}{2}+\binom{N+3}{4}$ centres, preserving all the data in (1). Apply the finite-dimensional convex hull theorem of Carathéodory to the second and fourth monomials of $f_z$ under uniform sampling. The closed box is compact and $f_z$ continuous. If only interior centres are allowed, the mean lies in the relative interior of the closed convex hull of their images, since any supporting equality at the mean holds throughout by continuity. That relative interior belongs to the convex hull itself. The second moments fix $H=\int f_z f_z^T d\mu$, hence $\|C\|_1=\|H^{1/2}\Delta H^{1/2}\|_1$ by polar decomposition. Fourth moments fix $P^2$ by expanding the polynomial in each variable separately. All remaining data follow directly, keeping the original point list. The draws are from this weighted menu and (1) now uses only finite matrices. One can even disclose the menu before preparation, provided the actual random draws remain unknown. Its size and design cost can grow with the box. A short preselected list has no such guarantee. For a quiet reference specified only by a continuous variance function on the box one can include that function as one further cubature coordinate, increasing the bound by one. Otherwise require the reference bound for the chosen sampling law.

## Why a positive gap persists

Put $\alpha=\int h^2$, $\sigma=(\int h^4)^{1/2}$, $s=|\operatorname{supp} h|$, and $M=\|h\|_\infty$. Use $\lambda=1/(\alpha\kappa T)$. For all sufficiently large integer $T$ and then sufficiently large spatial cubes, almost surely,

$$
 b\ge c_h\kappa T,\qquad r\le2,\qquad A\le2\alpha,\quad S\le2\sigma,\qquad
 B\le B_0\kappa^2 T^2,\qquad P\le P_0\kappa^2 T
$$

for example with $B_0=2(s+2)\alpha\pi\sqrt6$ and $P_0^2=2 M^8 s^2\pi\sqrt6\,\mathbb E(2+\operatorname{Poi}(2s))^6$.

For $b$ use the finite-box trace identity in G33 Theorem 5 and its tiling argument applied directly to that trace. The lower limit of $b$ is at least $2m_h(T)$. For $r$ bound the point count by that in the spatial box enlarged by the fixed profile radius, over the full slab. Its limiting ratio to $V$ is at most $T/(T-\text{time span of }h)$. The Poisson mean and variance of $a_z$ are $\alpha,\sigma^2$.

For the remaining estimates the expected number of partners of an inserted point in the slab is at most $D_T=\pi\sqrt6 T^2$. Indeed the link probability for timelike displacement of time $t$ and squared interval $u$ is $e^{-\pi u^2/24}$. Integrating in space with Jacobian $2\pi\sqrt{t^2-u}\,du$ bounds the shell mass by $2\pi\sqrt6|t|$. Integrate both time directions within the slab. Conditional on the inserted endpoints being linked, the open interval is empty and elsewhere the process is unchanged.

Let $n_z$ count points in $z+\operatorname{supp}h$, and $L(x,y)$ indicate a link. Cauchy–Schwarz gives

$$
 \|\Delta f_z\|^2\le\kappa^2 n_z\sum_y h(y-z)^2\deg_{S_T}(y).
$$

Integrate over two inserted points for each link. The conditional mean of $n_z$ is at most $2+s$, so the expectation is at most $\kappa^2(2+s)\alpha D_T$. Also

$$
 |C(z,w)|^4\le \kappa^4 M^8(n_z n_w)^3
 \sum_{y\in z+\operatorname{supp}h,\ x\in w+\operatorname{supp}h}L(y,x).
$$

Given a link the count in the union is dominated by $2+\operatorname{Poi}(2s)$. On integrating over $w$, each $x$ has centre volume at most $s$. The $y$ integration has volume $s$, and its partner integral is at most $D_T$. This gives the asserted bound for the expectation of the row integral with half the displayed $P_0^2$. At fixed $T$ enlarge both partner and centre ranges spatially to the full slab for the positive upper bounds. These are integrable local functions of a bounded spatial neighbourhood, since links have range at most $T$ in the slab. Average over centre times and apply the spatial ergodic theorem, or colour sufficiently separated unit boxes into independent families as in G33. The slack in the constants absorbs convergence errors. Countably many $T$ suffice.

Divide (1) by $\kappa T$. The remainder is at most $\sqrt2 P_0/(2\alpha T)$. Choose any $0<d_*<1$ with

$$
 2\alpha d_*+3\sqrt{B_0(2\alpha d_*+2\sigma\sqrt{d_*})}\le c_h/2.
$$

Such a constant exists and the remainder is eventually at most $c_h/2$. This proves the gap. The numerical constants can be poor for a large support. In particular this argument gives no practical guarantee for a macroscopic detector.

## Independent fallback for the trace lower bound

Even a very small positive constant suffices here. This route uses the point-link method in G33 Theorem 4 and avoids the asymptotic analysis of shifted four-link loops in Theorem 5.

Take a Euclidean ball of radius $R$ around the origin containing the profile support. Keep points $x$ a distance at least $2R$ from the temporal and spatial box edges and having no other web point within Euclidean distance $2R+1$. Write $I$ for this list and $v$ for the volume of that exclusion ball. The functions $h(x-z)/\sqrt\alpha$ for $x\in I$ are orthonormal on $Z$, and their supports are disjoint even from the translates for any other web point. The compression of $C$ to this family is $\alpha\Delta_I$. In particular $b\ge\alpha\|\Delta_I\|_1/V$.

Write $J=i\Delta_I/\kappa$. For each large fixed integer $T$, almost surely for sufficiently large spatial cubes,

$$
 V^{-1}\operatorname{tr} J^2\ge c_2 T^2,\qquad V^{-1}\operatorname{tr} J^4\le c_4 T^4,
$$

where one may use $c_2=(\pi/1024)e^{-2v-\pi/24}$ and $c_4=2[2\pi\sqrt6+24\pi^2+18432\pi^3]$.

For the lower bound count only earlier endpoints in the time interval $[T/4,T/2]$ and spatially far enough inside to admit every endpoint below. Require time difference $t\in[T/8,T/4]$ and squared interval $u\in[0,1]$. Both endpoints pass the edge and mutual separation cuts for large $T$. Under two-point insertion the probability of simultaneous isolation and linkage is at least $e^{-2v-\pi/24}$ by bounding the volume of the union. The shell Jacobian is at least $\pi T/16$. Multiplying by the time ranges and dividing by the allowed centre time length, at most $T$, gives twice the displayed coefficient in the spatial limit.

For the upper bound count unsigned four-step closed walks in the full slab, rooted inside the spatial box. Repeated-vertex walks have at least one opposite pair equal. The expected number per unit root four-volume, averaged in root time, is at most $2(D_T+2D_T^2)$. Indeed each of the two choices counts the second degree moment, moving the root to the common vertex for the second choice by integrating over the full time range and translating in space. For distinct neighbours, joint linkage is bounded by the exponential of minus half the sum of interval volumes, so each radial integral costs at most $\sqrt2$ times the previous bound. For four different vertices use minus a quarter of the sum instead. Put $g(w)=1_{|w^0|\le T,\, w^2>0}\exp[-\pi(w^2)^2/96]$. The loop bound per root is $\int(g*g)^2$. At displacement $z$ with spatial length $\rho>0$, use the two squared intervals $w^2,(w-z)^2$ and the azimuth about the spatial axis of $z$. Their spatial Jacobian is $1/(4\rho)$, so

$$
 (g*g)(z)\le\frac{2T\cdot 2\pi}{4\rho}\left(\int_0^\infty e^{-\pi u^2/96}\,du\right)^2
 =24\pi T/\rho .
$$

Integration over $|z^0|,\rho\le2T$ gives at most $18432\pi^3 T^4$. The ratio of full to admissible time lengths tends to one, and all these counts have bounded spatial reach at fixed $T$. The same spatial law of large numbers gives both claimed inequalities with the stated slack.

Finally spectral Hölder gives $\|J\|_1\ge(\operatorname{tr} J^2)^{3/2}/(\operatorname{tr} J^4)^{1/2}$. Thus throughout the argument one may replace $c_h$ by $\alpha c_2^{3/2}/\sqrt{c_4}>0$. This extremely conservative check is independent of Theorem 5. It still samples all centres uniformly in the continuum experiment.

## Errors and limits

Whenever $\lambda q\le d_*/2$, the quiet success probability is at most $d_*/4$ and the web probability at least $d_*/2$. This includes any fixed quiet variance for long enough slabs. Classify as web when the success frequency is at least $3d_*/8$. For $n$ independent trials with replacement, ordinary multiplicative Chernoff bounds at the worst endpoints give false-positive probability at most $e^{-nd_*/40}$ and false-negative probability at most $e^{-nd_*/64}$. Thus $\lceil64\log(1/\epsilon)/d_*\rceil$ centre draws, using twice as many preparations, suffice for both errors at most $\epsilon$. These statements are conditional on the fixed web satisfying the certificate. No probability of finite-web failure is included.

**Fixed frequency option.** For a fixed $q$ choose once and for all $\lambda>0$ with $\lambda q\le d_*/2$ and $\lambda\sqrt2\,\kappa P_0\le c_h$. For sufficiently large $T$, $\lambda\ge1/(\alpha\kappa T)$ so the first term in (1), divided by $\kappa T$, is at most $2\alpha d$. The divided remainder is at most $\lambda\sqrt2\,\kappa P_0/2\le c_h/2$. Thus the very same $d_*$ and trial count work without retuning the apparatus. More generally the varying frequency above works for $q=o(T)$.

The physical questions left open are how to realise independent preparations on one web, how to implement the effect with limited resolution and whether the gap survives realistic profile widths at a specified finite duration. The result does not show that one history of a correlated field supplies repeated independent trials. No specialist has checked this derivation.
