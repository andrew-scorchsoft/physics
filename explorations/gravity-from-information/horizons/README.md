# Two different laboratories behind the same Schwarzschild exterior
[Extension with an incoming pulse and a common growing horizon](GROWTH.md) · The construction below uses the original stationary exterior.

28 December 2026 · D139 · [Prior work and failure tests](PRIOR.md) · [Algebra checks](check.py)

**Claim for review.** Two smooth, complete, one-ended initial data sets on $\mathbb R^3$ in one Einstein–matter theory can have the same regular centre neighbourhood, the same total map degree and the same Schwarzschild end starting **inside** its future horizon. Inside, one admits a local expanding-flat-slicing de Sitter experiment and the other a future-trapped experiment. They agree on a specified radial record and an intrinsic null sheet over a nonzero interval. One extra angular curvature reading separates them. This extends [D84](../../horizon-information/follow-up/matter.md) from local solutions to regular data with a common exterior. It concerns different initial states, with no assertion about formation from an initially untrapped star.

An event horizon is a global boundary. A trapped sphere is a local geometric condition once one has identified the sphere. Both laboratories are behind the outer horizon. Only one marked sphere is trapped. We assume Einstein dynamics throughout.

## The two local experiments

Use $G=c=1$, signature $(-+++)$ and $K=1/2$ in units of the marked radius. Couple Einstein gravity with zero bare cosmological constant to a map $X$ into a unit round three-sphere with matter Lagrangian
$$
-\frac{1}{16\pi}|\partial X|^2-U(\chi),\qquad
X=(\cos\chi,\sin\chi\,\omega),\quad\omega\in S^2.
$$
Here $\omega$ is the radial unit vector in space. Choose one smooth function of $\cos\chi$ that equals $3K/(8\pi)$ on a neighbourhood of $0\le\chi\le\pi/2$, vanishes near $\pi$ and stays between those values. The angular map is equivariant. Positive kinetic terms and nonnegative potential ensure the dominant energy condition, by summing ordinary scalar stresses in an orthonormal target frame and adding vacuum energy.

The two solutions on an annulus have $\chi=0,\pi/2$ respectively. Write $C=1,0$ in this order. Their metrics are
$$
g=h_C+r^2d\Omega^2,\qquad h_C=-f_C\,dt^2+dr^2/f_C,\qquad f_C=C-Kr^2 .
$$
These are [known metrics](https://arxiv.org/pdf/gr-qc/0002031#page=8). The maps solve their equations since the pole is constant, the equatorial embedding is totally geodesic and the potential is stationary. The base has curvature $K$, $\nabla^2r=-Kr h_C$, and $|\nabla r|^2=f_C$. Thus the full Ricci tensor is $3K g$ plus $(1-C)d\Omega^2$, exactly the trace-reversed source $X^*g_{S^3}+8\pi Ug$. Choose the decreasing future for $r$ when $C=0$. For $C=1$ around $r=1$, the change $T=t+\log(1-Kr^2)/(2\sqrt K)$, $x=r e^{-\sqrt K T}$ gives the expanding flat slicing. This slicing is a choice, not a preferred cosmological flow.

For clarity, use the [D84 record](../../horizon-information/follow-up/refpair.md) on a sufficiently small neighbourhood of the mark:
$$
h=-2q(1-wuv)^{-2}du\,dv,\quad
r_C=\frac{1+wuv+q(C-K)u/(2b)-bv}{1-wuv},
\qquad q=b=1/8,\quad w=Kq/2 .
$$
Direct differentiation gives the same three geometric identities, so these are the local metrics above. Indeed the dual in the radial plane of $dr$ is Killing by the Hessian identity and has squared norm $-f_C$. Both coordinates increase towards the future. The radial metric, both optical coefficients $\nabla^2r(\ell,\ell)/r$ and the reduced massless spherical potential $\Box_h r/r=-2K$ coincide. On $u=0$, $v$ is affine, $r=1-bv$, and the stress pulls back to $-Ug$ restricted to the sheet, since the equatorial angular gradient has zero angular stress. Yet at the mark $r_v=-1/8$ and $r_u=+1/4,-1/4$ respectively. The record excludes the full fields, the off-sheet radii and calibrated amplitudes of the **unweighted** wave.

## Filling the centre without changing the experiment

Use areal radius on an initial slice, future unit normal $n$, $v(r)=n(r)$ (from now on $v$ is a function on the slice, unrelated to the null coordinate), and $\Pi=n(\chi)$. In particular, at a pole the velocity means $\Pi\,\partial_\chi X$ in the embedding formula, smooth on an annulus. Impose $\Pi\chi'=0$, so matter momentum vanishes, and take
$$
\gamma=dr^2/F+r^2d\Omega^2,\quad
F=1+v^2-2m/r,\qquad
k^i{}_j=-\mathrm{diag}(v',v/r,v/r)
$$
with $k=-\tfrac12\mathcal L_n\gamma$. The momentum equation reduces to $(-v/r)'=(-v'+v/r)/r$. The scalar curvature $2(1-F-rF')/r^2$ plus $(\operatorname{tr}k)^2-|k|^2$ equals $4m'/r^2$. Hence the only constraint left is
$$
m'=4\pi r^2\rho=\frac{r^2}{4}(\Pi^2+F\chi'^2)+\frac{\sin^2\chi}{2}+4\pi r^2U.
\tag{1}
$$
This linear ODE is used only where $F>0$, verified below. All switches and compactly supported pulses are smooth, with support away from the ends of their respective intervals.

1. Near zero use $\chi=\Pi=0$, $v=-\sqrt K r$, $m=Kr^3/2$. This gives $F=1$ and smooth isotropic $k$. Hold $v$ fixed to this formula until $r=1/3$. On branch $C=0$ raise $\chi$ monotonically from zero to $\pi/2$ inside $(1/8,1/4)$ with $\Pi=0$. Keep branch $C=1$ at the pole. Put $D=r/2+Kr^3/2-m$. In this region $F=2D/r$ and
$$
D'+(r/2)\chi'^2 D=\cos^2\chi/2 .
$$
The integrating factor gives $D>0$ away from the centre. In particular the equatorial branch reaches its plateau with a **positive** constant deficit. This avoids the singular centre of the extrapolated equatorial metric.
2. Between $1/3$ and $1/2$ increase $|v|$ smoothly to 10, keeping $v<0$ and $|v|\ge\sqrt K r$. Leave it at 10 to $r=4$. On the equatorial branch only, add a smooth velocity pulse in $(1/2,3/4)$ with $\int r^2\Pi^2\,dr/4$ equal to that deficit. Scale any nonzero bump. During the pulse $D$ decreases to zero, so $F=v^2-Kr^2+2D/r>0$. On the pole branch the original mass formula still holds.
3. On $(3/4,5/4)$ both data sets now coincide **with their respective exact solutions**. The masses there are $m=(1-C)r/2+Kr^3/2$ and $F=v^2+f_C$. To embed the slice in each local metric take the radial unit tangent with components $(v/f_C,\sqrt F)$ in $(t,r)$, and normal $(\sqrt F/f_C,v)$. They are orthonormal. Here $f_C$ is nonzero. Their angular extrinsic curvature is $-v/r$ and the momentum constraint gives the radial component $-v'$. The maps have zero normal velocity. Thus local Cauchy uniqueness supplies both spacetime patches on open neighbourhoods of the marked spheres. Restrict the matched record to their intersection in the displayed common coordinates. The preparation slices and their normal frames **are not** part of the matched measurements.

## Matching to the same exterior

4. With $\Pi=0$ raise both map profiles to $\pi$ inside $(5/4,2)$ and keep them there. The data define smooth maps from compactified space to $S^3$ of the same degree, since both profiles start at zero and finish at $\pi$ with identical angular directions. In the transition
$$
rF'=1+100-F-\sin^2\chi-8\pi r^2U-\tfrac12r^2F\chi'^2 .
$$
At a hypothetical first zero the right side is at least $100-3Kr^2>0$. Hence both spatial metrics stay positive. At $r=2$ both masses are below 101.
5. Set $M=\max(3,m_0(2),m_1(2))$. On each branch add a velocity bump at the south pole in $(2,3)$, with integral $\int r^2\Pi^2\,dr/4=M-m_C(2)$, taking zero for no difference. These are smooth equivariant initial velocities even at the pole. The mass increases at most to $M<101$, so $F>0$ for $r\ge2$ while $v=-10$. From $r=3$ onward take identical vacuum data of mass $M$. Keep $v=-10$ through $2M+1$, then switch smoothly to zero beyond that radius. There $1-2M/r>0$. The slice is complete and asymptotically Schwarzschild, with a single regular origin and no second end.

The common vacuum region starts at $3<2M$. It lies on a slice through the **future** Schwarzschild horizon: inward normal velocity is negative and the outgoing derivative of $r$ is $v+\sqrt F<0$ just inside. In advanced Schwarzschild coordinates the slice has advanced-time derivative $1/[\sqrt F(\sqrt F-v)]$ with respect to $r$, regular through $2M$. Its exterior future domain is fixed by Cauchy uniqueness. Specifically, the outgoing radial null ray from the inner cut obeys $dr/dV=(1-2M/r)/2<0$ in advanced time $V$ and ends at $r=0$. The region on its outer side to the future of the common slice is the corresponding Schwarzschild domain of dependence: radial outgoing light is the fastest way out, and the slice reaches spatial infinity. Equivalently, every past-inextendible causal curve in this domain from the future outer horizon or exterior meets the shared half-slice. Standard domain-of-dependence uniqueness for the maximal globally hyperbolic development therefore supplies the whole future exterior and horizon of this end. No interior signal can overtake that characteristic and emerge. This uses the smooth classical Einstein–map Cauchy problem (in wave gauge the map equations have the metric wave operator as principal part, with smooth lower terms, see [the general Cauchy framework](https://arxiv.org/pdf/gr-qc/0505133)). No extension through a singularity or censorship assumption enters.

## What one more reading costs

For the two known alternatives the angular sectional curvature $(1-|\nabla r|^2)/r^2$ equals $1/2$ or $3/2$ at the mark. One scalar with bounded additive error strictly below $1/2$ distinguishes them, and at $1/2$ the two error intervals touch. This is exact **for that reading**. The sign of $r_u$ also suffices with error below $1/4$ in the stated normalisation. Neither is necessary if the fields themselves can be measured. With exactly equal radial records, processing those records classically or in an identical quantum channel cannot discriminate equal-prior alternatives better than guessing. A quantum field coupled to the full geometry need not realise this restricted channel. We have no general detector cost or equality of unrestricted quantum states.

## What remains open

Can both patches arise after collapse from an initially untrapped regular slice with one prescribed history of incoming radiation? Can the ambiguous record coexist with a **growing** common event horizon? This example supplies a stationary future exterior, no such formation history, no resolved evaporation and no evidence of successive cosmological beginnings. The matched sheet is an interior null sheet, **not** the outer horizon. The conclusion concerns a restricted record in solutions of a deliberately selected matter theory.
