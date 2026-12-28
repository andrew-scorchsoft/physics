# D157. Integrate the flux across null slices

Independent calculation, 28 December 2026, after the [prior screen](RAYS-PRIOR.md). Starting point was the question and [two-length identity](../horizon-information/records/INDEPENDENT.md). The result below is a pair of bounds with a gap. Even in flat space a line can fail to describe the required chord, and conservation rules out a tempting positive bump construction.

## Model

Use a unit Euclidean chart ball in flat four-dimensional spacetime with $g=\mathrm{diag}(-1,1,1,1)$. Take a symmetric, conserved tensor with components bounded by one and Lipschitz constants at most one. Use a fixed $0<L\le1$, the nine directions of the earlier identity, and allow the full continuations from the ball out to affine distance $2L$, including the required shifted starts. Each ramp costs one reading with adversarial absolute error at most $0\le\delta\le1$. The target is the mean tensor on this ball modulo a metric multiple, with quotient maximum component norm. The deterministic minimax error obeys

$$
 c(N^{-1/2}+\delta)\le e_N\le C(N^{-2/5}+\delta).
$$

Constants may depend on the fixed chart, direction list and length $L$. The upper estimate uses two facts. A conserved flux integrated over a slice varies more regularly than individual values. The ray lies in that slice.

## Where conservation helps

Fix $k=(1,n)$, $|n|=1$, and orthonormal **Euclidean** coordinates with normals $a=gk/\sqrt{2}$ and $b=k/\sqrt{2}$. They are perpendicular since $k$ is null. Write $x=t a+z$, $z\in a^\perp$. Put $q=D(k,k)$ and $J^i=g^{ij}D_{jl}k^l$. Then $\mathrm{div}\,J=0$ and $a\cdot J=q/\sqrt{2}$. Let $r(t)=\sqrt{1-t^2}$ and

$$
 G(t)=\int_{|z|\le r(t)} q(t a+z)\,dz .
$$

Apply the divergence theorem to the ball between two slices. The outward normal to the curved part is $x$. On the unit three-sphere the area element is $r(t)\,dt\,d\omega$ for $\omega\in S^2\subset a^\perp$. Thus for $-1<t<1$,

$$
 G'(t)=-\sqrt{2}\, r(t)\int_{S^2} J(t a+r(t)\omega)\cdot(t a+r(t)\omega)\,d\omega .
$$

The sign also follows from constant $q$, when $G=4\pi q r^3/3$. The integrand times $r$ has total variation bounded uniformly in $\omega$ since $r$ rises and falls once and the path is a semicircle of finite length. Hence $G'$ has bounded variation even at grazing slices. On an interval of width $h$, the midpoint rule integrates the tangent exactly and the remaining integral error is at most $h^2$ times the variation of $G'$ there. Summing gives error $O(m^{-2})$ for $m$ equally spaced slices. This gain would be unjustified for an arbitrary Lipschitz scalar.

## A stable rule within each slice

Write $z=y+s b$ where $y$ is in the two-plane perpendicular to $a,b$, and $l=\sqrt{r^2-|y|^2}$. Let $W=W_Lq$ and $B=A_Lq=2W_{2L}q-(W+W(\cdot+Lk))/2$. The earlier identity yields

$$
 G(t)=\int_{|y|\le r}\left(\int_{-l}^l B(t a+y+s b)\,ds
 -\frac{L}{\sqrt{2}}[W(t a+y+l b)-W(t a+y-l b)]\right)dy .
$$

The factor is $L/\sqrt{2}$ since $\partial_k=\sqrt{2}\partial_s$. The two endpoint values by themselves miss the box term. To avoid a grazing singularity set $y=r\sin\phi\,(\cos\theta,\sin\theta)$, $l=r\cos\phi$, $0\le\phi\le\pi/2$, $0\le\theta\le2\pi$. The area weight is $r^2\sin\phi\cos\phi$. Rescale the two angles to $v\in[0,1]^2$ and set $s=(2u-1)l$ for $0\le u\le1$. Denote the rescaled integrand including all weights by $F(v,u)$, with the endpoint term constant in $u$.

Both $F$ and $\partial_u F$ are Lipschitz in $v$ uniformly in $u,t$. For the derivative use $\partial_s B=[q(x+Lk)-q(x)]/(\sqrt{2}L)$. All geometric weights and coordinate changes are smooth with bounded derivatives. This is a mixed regularity statement about the **box**, without any mixed derivative assumption on $D$.

For level $p$ use all $4^p$ centres of equal dyadic squares in $v$. Label a square by the $p$ quaternary digits obtained by recording its successive quadrants. Reverse these digits to give the index of a midpoint in the $4^p$ equal intervals in $u$. Every level-$j$ square therefore contains one sample in each of the $4^{p-j}$ equal longitudinal strata.

Let $F_j$ be the transverse cell average of $F$ on level $j$, a function of $u$ on each cell. Replacing $F$ by $F_p$ changes the rule by $O(2^{-p})$ and preserves its integral. Telescope $F_p=F_0+\sum_{j=1}^p(F_j-F_{j-1})$. On each level-$j$ square the detail has longitudinal Lipschitz constant $O(2^{-j})$ by the transverse bound on $\partial_u F$. Its stratified integration error, after summing with cell areas, is $O(2^{-j}4^{j-p})$. Summing these costs with the $O(4^{-p})$ cost for $F_0$ gives $O(2^{-p})$. The cell averages are only a proof device. No measured differences of nearby noisy data occur in the rule.

Each point uses at most five ramps. Absolute coefficient sums stay bounded because all chart weights are bounded and the samples are averaged. Thus adversarial errors cost $O(\delta)$ overall. Taking $m=2^{\lceil p/2\rceil}$ gives at most $45m4^p$ queries and error $O(2^{-p}+\delta)$. Take the largest level fitting the budget and use the zero estimate for tiny budgets. Recover the mean modulo a metric multiple by the fixed nine-direction linear map. For comparison, without the flux step replacing two transverse coordinates by three on a full four-ball gives a direct $O(N^{-1/3}+\delta)$ bound by the same argument with octants.

## Budgets and a lower bound that moves

At target error $\eta$ with $\delta=O(\eta)$, setting $p$ of order $\log_2(1/\eta)$ requires angular, longitudinal and position errors $O(\eta)$, with bounded tangent errors of the same order admissible if the field extends over the position tolerance. For slice radii use $O(\eta^2)$ error in $1-t^2$ before square roots. Round each normalised weighted summand to absolute accuracy $O(\eta)$ and divide the integer sum only at the end. Streaming needs $O(\log(1/\eta))$ working bits, including the counters and accumulator, for the standard chart and $L=1$ (or constants supplied to working precision). Bounded-argument trigonometric series and bisection to this accuracy, using a fixed multiple of the precision for guard digits, give $O(N\,\mathrm{polylog}(1/\eta))$ bit operations. These are upper bounds for processing scalar data. The analogue ramp, calibration and causal scheduling cost are external. With uniform full-range rounding, two small constant pressures can occupy one bin for every direction. This forces bin width $O(\eta)$ in that model. Adaptive thresholds have a different precision budget.

Take $w=(1,\beta,0,0)$ with $0<\beta<1$ fixed and $P(x)=(x_1-\beta x_0,x_2,x_3)$. Let $D_{ij}=(gw)_i(gw)_j\rho(Px)$. This is conserved since $Pw=0$. Follow the zero transcript of a deterministic algorithm. Its projected segments have bounded lengths in three dimensions. Inside a fixed small cube about zero, the union of their radius-$h$ tubes has volume at most $CNh^2$ for $0<h\le1$. Choose $h=cN^{-1/2}$ so at least half the cube remains. As in [the stationary calculation](../horizon-information/records/SAMPLES.md), smooth a capped distance with a dead zone of radius $h/4$ by a positive kernel of radius $h/8$. Multiply by a smooth compact spatial cutoff equal to one on the cube and a small fixed constant. The profile vanishes on the projected segments, stays uniformly Lipschitz and reaches order $h$ off their tubes in the cube. The pushforward of the unit ball under $P$ has a density bounded below there, by the positive fibre length. The mean of $D_{01}=-\beta\rho$ has magnitude at least $c'h$ and no metric term changes it. The compact profile can vary along the direction of motion, so the field evolves in the laboratory.

One can even exclude stationarity in **every** inertial frame for the difference. Choose the cutoff supported in a small ball strictly inside the projected unit ball and repeat the construction on the same transcript with $w'=(1,0,\beta,0)$ and $P'(x)=(x_1,x_2-\beta x_0,x_3)$. Add the two tensors, each scaled to half the budget. Components 01 and 02 isolate the respective profiles, so the signal in 01 survives. If a constant translation generator $u$ preserves the sum on the unit ball, then $(Pu)\cdot\nabla\rho=0$ throughout its projected ball and therefore globally by compact support. A nonzero compactly supported function cannot be invariant under a nonzero translation direction. Thus $u$ must lie in both $\ker P$ and $\ker P'$, forcing $u=0$. Two different positive multiples of the sum are both dynamic and give the same zero transcript. Constant pressure offsets on a common dynamic field also hide errors of order $\delta$ by midpoint noise. This proves the lower bound even with unrestricted processing.

## What remains open

A compact conserved symmetric bump wholly inside the ball integrates to zero, by testing its divergence with the coordinate functions. Missing a four-volume of rays is insufficient. The lower construction uses a superposition of two independently transported profiles. It still leaves a gap between $\eta^{-2}$ and $\eta^{-5/2}$ queries. Can one attain either exponent for a full conserved field with no stationarity assumption? Processing and precision costs for a general interactive controller remain open. No independent physical prediction follows.
