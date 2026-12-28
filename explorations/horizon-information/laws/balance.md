# D138 · How accurately do local horizon tests determine Einstein's law?

28 December 2026. [Literature and assumptions](prior.md). We test an inference needed by a proposed emergence mechanism. We assume a smooth metric and conserved stress. We **do not** derive either, or the entropy or its response, microscopically.

## The exact and approximate questions

In four dimensions, fix an observer frame, signature $(-+++)$ and $k=(1,n)$ for $n\in S^2$. A candidate local law with area entropy density $\eta$ and boost heat, in [Jacobson's equilibrium calculation, (2)–(6)](https://arxiv.org/pdf/gr-qc/9504004#page=3), tests
$$
 q(n)=D_{ab} k^a k^b,\qquad D=G-\alpha T,\qquad \alpha=2\pi/(\hbar\eta).
$$
Here $G$ denotes the Einstein tensor. Null contractions discard a multiple of the metric, so they give the same reading for Ricci in place of $G$. We assume $\alpha$ constant. With exact zero readings, $D=f g$ and conservation makes $f$ constant. This step is known. Nothing fixes the value of the cosmological constant $-f$.

**Failure test.** Suppose the readings are accurate to $\epsilon$ everywhere. Can one still fail by order one with *every* constant? Yes, even in a uniformly regular frame, with no restriction on derivatives of curvature. Below we give the optimal logarithmic order under a resolution limit, and a sharp leading coefficient in a stationary flat experiment. The inputs are local leading coefficients. One must separately control the bias in extracting them from finite horizons.

For $|q|\le\epsilon$, set $S^a{}_b=D^a{}_b-f\delta^a_b$, $f=\operatorname{tr}_gD/4$. Then $\|S\|\le C\epsilon$ in the Euclidean frame norm. Indeed the odd part controls $2D_{0i}n^i$, while the even part bounds the operator norm of the spatial matrix $D_{ij}+D_{00}\delta_{ij}$. Subtracting its trace contribution gives the claim. A finite set of well-conditioned directions suffices with a constant loss, as in [the finite-direction discussion](prior.md). Bounds for unlimited boosts would be much stronger.

## A resolution bound in a general chart

Use a coordinate four-ball $B_2$ with uniform frame and inverse frame bounds and bounded Christoffel symbols. Distances, balls and means in this estimate are Euclidean in this specified chart. Write $F_r(x)$ for the coordinate average of $f$ on $B_r(x)$. For $x,y\in B_1$ and $0<r\le1/2$,
$$
 |F_r(x)-F_r(y)|\le C\epsilon(1+\log(1/r)).
$$
Thus for one constant $c$ the same estimate holds for the averaged mixed defect $D^a{}_b-c\delta^a_b$, using e.g. $c=F_{1/2}(0)$. If $f$ is $L$-Lipschitz, replace the averages by point values at additional cost $O(Lr)$. In particular the worst pointwise error is $O(\epsilon[1+\log(1+L/\epsilon)])$. Coordinate resolution is part of the experiment.

**Proof.** Conservation reads $\partial_b f=-\partial_a S^a{}_b+E_b$ with $|E|\le C\epsilon$ from connection terms. At radius $1/2$ integrate the derivative over a translated ball. The divergence term is a surface integral bounded by $C\epsilon$ after division by volume. Thus $F_{1/2}$ has gradient $O(\epsilon)$. For the scale derivative use the dilation field $z$ about the centre. Since the mixed trace of $S$ vanishes, integration by parts gives
$$
 r\partial_r F_r=-4\,\operatorname{avg}_{\partial B_r} \nu_a S^a{}_b\nu^b+
 \operatorname{avg}_{B_r} z^b E_b .
$$
Here $\nu$ is the coordinate Euclidean outward normal. Integrating in log radius gives the estimate. This argument needs no bound on a derivative of the angular residual.

**Sharp order and failure without resolution.** Use [the smooth static geometric example](prior.md) with $T=0$, allowing $d$ to vary independently, and extend the displayed density to $r\le 2$ with $r$ now spatial radius. Add a constant $2\epsilon$ to the density if needed. Then in mixed components $f=-\rho+\epsilon r^2/(2(r^2+d^2))$. For $d=\epsilon$ its Lipschitz bound is uniform, and its oscillation between the centre and radius $1/2$ is $2\epsilon\log(1/\epsilon)+O(\epsilon)$. Thus a single constant cannot improve the order. Taking $d$ exponentially small as in the example instead makes this oscillation order one. The metric coefficient $1-2m/r$ is uniformly positive for small $\epsilon$ on this enlarged domain since $\int_0^r s^2[1+\log(5/s^2)]ds=O(r^3(1+|\log r|))$. Its derivative and its departure from one divided by radius are uniformly bounded there, including in Cartesian spatial coordinates. At each fixed $d$ the centre is smooth. In the exponential example the averages of $f$ over four-balls of radius $r$ around the spatial origin differ from those at a fixed noncentral point of spatial radius $1/2$ by $2\epsilon\log(1/r)+O(\epsilon)$ for $d\le r\le1/8$. Rescale the centred ball and use integrability of the logarithm in three spatial dimensions. No vacuum Einstein solution is claimed. These are metrics offered to a test of whether the vacuum equation follows.

## Sharp coefficient in the stationary case

Take any smooth stationary conserved symmetric tensor $D$ on a flat spatial ball $B_2$ in Minkowski spacetime, with $0\le q\le\epsilon$ and $\rho=D_{00}$ Lipschitz with bound one. Then
$$
 \sup_D\ \inf_{c\in\mathbb R}\ \sup_{x\in B_1}|\rho(x)-c|
 =2\epsilon\log(1/\epsilon)+O(\epsilon).
$$
The same leading constant holds for the maximum absolute component error of $D+c g$. This is a one-sided test, a stronger premise than an absolute error bound. Either sign convention is equivalent after reversing $D$. Sharpness holds even for a conserved source satisfying dominant energy. This class concerns inference from conservation and does not impose a matter equation.

Put $A_{ij}=D_{ij}+\rho\delta_{ij}$. The even null readings give $0\le A\le\epsilon I$. Stationarity gives $\partial_i\rho=\partial_j A_{ji}$. Write $w=\rho-\operatorname{tr}A/3$. The same dilation identity in three dimensions yields
$$
 r\partial_r\operatorname{avg}_{B_r}w=
 \operatorname{avg}_{\partial B_r}(3\nu^T A\nu-\operatorname{tr}A).
$$
Its absolute value is at most $2\epsilon$, by completing $\nu$ to an orthonormal basis. The means at radius $1/2$ differ by $O(\epsilon)$ by translation. At radius $\epsilon$ each mean differs from the central density by $O(\epsilon)$. Thus the range is at most $4\epsilon\log(1/\epsilon)+O(\epsilon)$. Take the midpoint. The other components add at most $O(\epsilon)$ by the null bounds.

For sharpness choose two disjoint spatial balls of radius $1/4$ centred at opposite points of radius $1/2$. In each let $e(r)$ rise smoothly from zero to $\epsilon$ on $[C\epsilon,2C\epsilon]$, stay constant to $1/8$, then fall smoothly to zero at $1/4$, with profiles flat at the joins. Here $r$ is distance to the respective centre and $C$ is a sufficiently large fixed constant. In the first ball put $A=e(I-\nu\nu^T)$ and in the second $A=e\nu\nu^T$, with $\nu$ radial. Outside put $A=0$. Use zero time-space components and baseline density one outside. Integrate inward with $\rho'=-2e/r$ in the first and $\rho'=e'+2e/r$ in the second. These are exactly the divergence equations. The gradient bound holds by choice of $C$ and small $\epsilon$. Smoothness is automatic since $A=0$ near each centre. The two central densities are $1\pm 2\epsilon\log(1/\epsilon)+O(\epsilon)$. The pressures lie between $-\rho$ and $-\rho+\epsilon$ and the density stays positive and close to one, proving dominant energy. For a flat candidate geometry with positive matter coupling this source corresponds to the opposite sign of the residual after rescaling.

## Interpretation and credit

The logarithm is familiar. Compare the spherical yield limit in [Bower, §6.1.3](https://solidmechanics.org/Text/Chapter6_1/Chapter6_1.php), the [anisotropic vacuum identity](https://arxiv.org/pdf/gr-qc/0010016#page=5) and [trace, deviator and divergence estimates](https://arxiv.org/pdf/2403.01291). We are testing the stability of a particular inference. Do fixed microscopic response laws forbid such concentrated defects? Can an invariant instrumental averaging rule replace these chart means?

### Independent checks and scope

The [independent derivation](refemerge.md) reaches the same stationary leading term by a surface-stress argument. The [adversarial check](balancecheck.md) gives a variant. For unrestricted two-sided stationary readings $|q|\le\epsilon$ the sharp coefficient doubles to four. Map the one-sided data to $A'=2A-\epsilon I$, $\rho'=2\rho$, $D'_{0i}=2D_{0i}$. This doubles the Lipschitz budget and the range, while mapping $q$ to $2q-\epsilon$. Apply the result and its inverse with the initial Lipschitz budget $1/2$ in place of one. This changes only the bounded term inside the logarithm. No energy condition is imposed in this variant.

Important overlap from the last search. [Constantin, Lemma 1](https://arxiv.org/pdf/1309.5789#page=3) and [Chae and Wolf, Lemma 2.1](https://arxiv.org/pdf/1506.04361#page=4) already have the stationary pressure identities for Euler stresses. [Francfort et al., Remarks 3.2–3.3](https://ems.press/content/serial-article-files/36551?nt=1#page=7) record bounded mean oscillation. A rescaled trace estimate and doubling also yield the general logarithmic upper order. The contribution here is the instability test in a gravitational chart and the two-centre sharp comparison for a single fitted constant. We found no earlier example of this precise combined result. Neither the pressure identity nor the logarithm alone is a priority claim.
