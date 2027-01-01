# Displacement and tilt from a graviton pole

Pole diagrams can complete an apparently forbidden local contact. See [D368](../d368/LORENTZ-TEST.md) and [D379](../d379/TILT.md). Here we test a difference of full amplitudes. A bulk graviton makes both tests consequences of physical factorisation and decoupling of longitudinal gravitons. Neither axiodilaton is taken soft.

For connected amplitudes $B_{b,o}$ of b bulk and o open physical particles, strip the common tangent delta and scattering phase. At nonzero Fourier charge subtract a **number** times the complete disk-order answer at the same homogeneous degree. Match $H$ on all states before adding legs, as in [MATCH](MATCH.md). Denote the difference by a bar, so $\bar H=0$.

| $H$ and its hard component | degree | add open normal scalar $X^i$ | add bulk graviton $h$ |
|---|---:|---:|---:|
| $B_{2,0}$, opposite complex bulk scalars | 4 | $B_{2,1}$ at 5 | $B_{3,0}$ at 4 |
| $B_{1,2}$, bulk scalar and two like photons | 6 | $B_{1,3}$ at 7 | $B_{2,2}$ at 6 |

Use nonzero normal squares and non-null total normal momentum in row one, noncollinear photons in row two. For extra null $q=(k,r)$ with tangent $k$ and normal $r$, keep one hard bulk momentum fixed in row one and both photons fixed in row two. Change the remaining hard tangent momentum by $-k$ and adjust its non-null normal length analytically. No dependence on $r$ is needed. Write $S_i(k)$ for the difference with $X^i$ added, on $k^2=0$. We will show $S_i(\epsilon k)=O(\epsilon^2)$.

## Singular channels

Take the homogeneous order before the soft limit. After continuum cancellation the graviton can join a hard bulk through the bulk cubic, or a photon through the leading $B_{1,2}$. The moving divisors are $q\cdot P=0$ for hard bulk $P$ and $2k\cdot p+k^2=0$ for photon $p$. Their residues multiply $\bar H$ and vanish. Row two also has higher $B_{1,2}$ emission multiplying a lower cubic. Matching the six-derivative cubic on all states cancels both placements. Absence of the intermediate four-derivative cubic follows first by applying row one at excess two with zero lower amplitude and no disk subtraction.

In row two the other open channels have hard tangent squares or require an abelian three-open amplitude. In row one the hard bulk pair, total bulk momentum and individual hard tangent momenta are generically off shell. A bulk four-point correction sewn to the tension would require an absent six-derivative bulk vertex. Neither hard scalar converts into one open state. These facts also give regularity for $S_i$ itself. Kinetic poles are removed by LSZ and closed lines between brane ends enter the continuum count.

The surviving pole at $k^2=0$ converts the graviton into $X^i$. The brane volume density contains $\tfrac12 X^i\partial_i h_a{}^a+h_{ai}\partial^a X^i$. For incoming $q$ and $-k$ at this vertex the numerator is
$$D_i(h)=r_i h_a{}^a-2k^a h_{ai}.$$
With metric perturbation $2\kappa h$ and $X_{\rm can}=\sqrt{T_3}X$ the magnitude outside $D_i$ is $\kappa\sqrt{T_3}$. This is the physical $B_{1,1}$ of [Lin, Shao, Wang and Yin](https://arxiv.org/pdf/1503.02077v3) (2.26–31). A graviton has no one-photon mixing. With any analytic extension of $S_i(k)$ and common nonzero $c$ including the propagator phase,
$$
 \bar{\cal A}(h)=c\,D_i(h)S_i(k)/k^2+h_{MN}R^{MN}(q),\qquad R^{MN}=R^{NM}.
$$
Keep the entire analytic quotient of every cancelled propagator.

## Regular representative

Local massless tree matching gives tensor numerators regular before the soft denominators, for instance in covariant propagator gauges. Hard wavefunctions are smooth. To see why cancellation of *physical* residues suffices, multiply by the distinct moving factors. On each generic divisor the residual numerator after the explicit conversion subtraction is $\eta_{MN}v+q_M u_N+q_N u_M$, the annihilator of transverse traceless tensors, including pure gauges. This decomposition is unique for $q\ne0$ and locally analytic by a nonzero minor, hence holds off the origin also at intersections by continuity.

In $q^2=0$ the conversion divisor is the product of the four- and six-dimensional null cones. A fixed null hard vector gives the hyperplane section $P\cdot q=0$ with quadric rank eight after eliminating one coordinate. The open emission and recoil-deformed closed emission have the same rank-eight quadratic tangent cone after eliminating a coordinate by the nonzero linear part. The irreducible initial form gives a reduced irreducible hypersurface germ and the rank-eight Hessian minor bounds its singular locus by dimension one. These divisors are normal by the complete intersection criterion. Analytic functions $u,v$ extend across the origin by normality and codimension. Lift from each divisor, subtract the invisible terms and divide by its reduced defining equation. Repeat for the remaining distinct poles, testing first away from intersections. Thus $R$ has a regular representative. A branch point or a separate supported distribution would require another analysis.

## Ward identity

For $h_{MN}=q_M\xi_N+q_N\xi_M$ with $q\cdot\xi=0$,
$$
 D_i(h)=-2k^2\xi_i,\qquad q_M R^{MN}\xi_N=c\,\xi_i S_i(k).
$$
Start with generic null $q$, $k^2\ne0$. At degree zero $S_i(0)=0$ since the normal part of $\xi$ is arbitrary. Write $S_i(k)=J_{ia}k^a+O(|k|^2)$. This first jet is independent of the extension and of recoil since $S_i(0)=0$ throughout the hard locus. At degree one the linear map
$$q\longmapsto R(0)q-c\,\iota_{\perp}J q_\parallel$$
is parallel to $q$ on every null ray by continuation. Such a map is scalar since the projective null quadric is irreducible and spans and a matrix has only finitely many eigenspaces. The metric-lowered $R(0)$ is symmetric, whereas the second term has only a normal-tangent block and no transpose block. Therefore $J=0$. Restricting $q$ to tangent rays at the start loses the opposite block. This is a test of the full physical amplitudes. See [check_graviton.py](check_graviton.py).
