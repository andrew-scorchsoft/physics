# A one-ghost normal form for the physical measure

The mathematical step explains which part of a quantum Ward identity implies the overlap needed by [D407](../d407/SATURATION.md). Work on amputated physical waves, with normal propagators sewn and the rigid volume included. The input is stronger than formal BV flatness. [SEWING](SEWING.md) and [RIGID](RIGID.md) discuss it separately.

## Statement

Let $z=(x^\mu,\theta^\alpha)$ be the ten even and sixteen odd coordinates of a residual chart. Use formal Taylor series in the displacement $x$ and the exterior algebra in $\theta$. The origin means the entire odd fibre at $x=0$. Let $j_i$ be independent wave labels of the appropriate parity and $J_i=e^{ip_i x}j_i$. Write $T_\mu J_i=i p_{i\mu}J_i$ and extend by derivation. $T$ acts only on waves. Use a Berezin density $\rho(\theta)$ with invertible body, independent of $x$. To first relative order $g$ write
$$
 Z=\rho e^{D(J,\theta)}(1+g A),\qquad A=A_0+A_1+A_2.
$$
The subscripts are homogeneous degrees in waves, $D$ is linear. Write $\partial$ for the physical derivative at fixed $j$ and $\partial^0$ for the derivative holding $J$ fixed. Thus $\partial_\mu=\partial^0_\mu+T_\mu$. The odd derivatives are unchanged. Put $q=d_zD$ using the physical derivative. Assume its components are independent linear forms in waves over the local superalgebra, with a split surjection onto the cotangent space. This can be tested on finitely many probes.

Suppose the single-ghost identity through degree two is
$$
 \mathrm{div}_z\left[(\partial_\mu+g c_\mu) Z\right]=T_\mu Z
 \quad \bmod\ g Z\cdot\{\text{wave-independent functions}\},\qquad
 c_\mu=a_\mu+b_\mu,\quad \deg(a_\mu,b_\mu)=(0,1).                 \tag{1}
$$
Here $\partial_\mu$ inside the current denotes the unit vector. The possible exception concerns the connected vacuum coefficient only, after division by $Z$. Divergences include the Berezin sign. No equation at the second power of the translation ghost is assumed.

**Conclusion.** A supercoordinate pullback $z_{\rm raw}=z+g u(z,j)$ with $u=u_0+u_1$, of the same two degrees and $u|_{x=0}=0$, puts the marked coefficients in the form
$$
 A^{\rm can}_2=A_2(0),\qquad
 A^{\rm can}_1=A_1(0)+\sum_\mu b_\mu^{x^\mu}(0).               \tag{2}
$$
Arguments $J,\theta$ on the right are held fixed when evaluating at zero. At any centre the physical waves still carry their phases. If (1) also holds in degree zero, $A^{\rm can}_0$ is constant in $x$. Otherwise keep the unmarked remainder separate. Through this order it multiplies the unchanged leading waves and drops out of the scalar increments in a leading chart with pure bottom waves.

## Proof

Use the divergence $\delta$ on multivectors associated to $\rho$, with derivatives at fixed $j$. Equivalently it is the residual BV Laplacian on antifield polynomials conjugated by $\rho$. Let $m$ denote contraction by $q$ with the sign such that $m v=v(D)$ on an even vector. The operator
$$
 \mathcal L=\delta+m=e^{-D}\delta e^D
$$
squares to zero, so $\delta m+m\delta=0$ by wave degree. All three operators commute with $\partial^0_\mu$, since $D,\rho$ have no stripped $x$ dependence and the $T_\mu$ commute. In particular $\delta$ still differentiates the stripped coefficients. Omitting those derivatives gives a false radial argument. A coordinate pullback adds $\mathcal L u$ to $A$. Equation (1) gives $\partial^0_\mu A=-\mathcal L c_\mu$ in degrees one and two.

Here is the needed exactness, including odd slots. For a vector $w$ linear in waves with $m w=0$, there is a unique wave-independent graded bivector $h$ with $w=m h$. Complete the $q_A$ to linear coordinates in wave space using the split probes. Coefficients of $q_A$ times any complementary variable in $mw$ force the latter variables out of $w$. On multivectors represented by polynomials in parity-reversed variables $z^*_A$, use $m z^*_A=q_A$ in the corresponding sign convention and the odd derivation $h_0 q_A=z^*_A$, zero on all other generators. Their anticommutator counts $q$ and $z^*$, so $h=h_0w/2$. An odd $q_A$ has square zero and its conjugate even $z^*_A$ has a **nonzero** square. The same identity implies injectivity of $m$ on wave-independent positive multivector degrees. For packet labels apply the finite-rank splitting to the wave kernels. Only two wave slots occur.

First integrate just the algebraic equation in degree two. With $J$ held fixed set
$$
 u_1(x)=\int_0^1 x^\mu b_\mu(t x)\,dt .
$$
Then $m u_1=A_2(0)-A_2(x)$. Thus $w_\mu=b_\mu-\partial^0_\mu u_1$ satisfies $m w_\mu=0$. Write $w_\mu=m h_\mu$. The remaining degree-one equation reads
$$
 \partial^0_\mu(A_1+\delta u_1)
 =-m a_\mu-\delta w_\mu
 =-m(a_\mu-\delta h_\mu).
$$
Take $u_0(x)=\int_0^1 x^\mu (a_\mu-\delta h_\mu)(tx)\,dt$. This makes the degree-one part of $A+\mathcal L u$ independent of $x$. In fact injectivity gives $a_\mu-\partial^0_\mu u_0=\delta h_\mu$, hence
$$
 c_\mu-\partial^0_\mu u=\mathcal L h_\mu .
$$
The change in the current is an identically conserved improvement. This proves the assertion about degree zero if its Ward equation holds. At the origin both $u_i$ vanish on the entire odd fibre, all their odd and wave derivatives there vanish, and $\partial^0_\mu u_1(0)=b_\mu(0)$. The only marked change at that point is the **positive even trace** in (2). This completes the proof. The argument also works with smooth local coefficients on a star-shaped patch. No inverse of a momentum transfer or assumption of flat off-shell Hamiltonians enters it.

## Identifying the trace

On the body let $D_a$ be a bottom wave including its normalisation. Write $b_{\mu,a}^{x^\nu}=D_a B_a{}^\nu{}_\mu$ for its contribution to the current and $F_{ab}$ for the pair divided by $D_a D_b$. The degree-two part of (1) gives
$$
 \partial_\mu^0 F_{ab}(0)
  =-i[p_{b\nu}B_a{}^\nu{}_\mu+p_{a\nu}B_b{}^\nu{}_\mu].       \tag{3}
$$
The derivative on the left is CCO minus $i(p_a+p_b)_\mu$ times the **full** CC, in the leading position units, divided by the leading waves. The coefficient tested by [D407 BOSON](../d407/BOSON.md) has exactly this sign. It suffices to compare the trace after a conserved group $A$ is added. Sum (3) over that group and take ten independent spectator directions $p_b$. The second term drops and the first determines the entire summed matrix. Equivalently the possible ambiguity of an individual $B_a$ is a bivector acting on $p_a$. The disc fixes the marked part of the **current**. The divergence of that current changes the one-leg measure by (2).

## What counts as gluing

Start at each translated Dirichlet background $X$ with the same local normal integration rules. Every coefficient has the identical dependence on its displacement jet and waves $e^{ip_i X}j_i$, by the change of matter zero mode. Use the same probes and radial primitive there. The transformed jets of each positive-degree coefficient at every $X$ are now the jets of a single smooth function of $Y=X+x$, obtained by substituting $J_i=e^{ip_iY}j_i$ in (2). Thus the transition in the **normalised** charts is ordinary translation of the origins with fixed $j$. In raw jets at formal infinitesimal separations this transition is conjugated by the two local reparametrisations. Use the inverse first-order map $z\mapsto z-g u$ and its cotangent lift on the retained duals. Compositions telescope in normalised coordinates. This constructs the marked formal density by descent of its full jets. It does not evaluate a formal raw power series at a finite displacement. For an actual smooth local reduction satisfying (1) the same proof gives the corresponding finite local overlap. Formal series alone would not imply a convergent finite shift of a raw string field or uniqueness of a global integration contour.

A compact test $f(Y)$ is a scalar on this last, physical base. In a raw chart it is $f(X+x)-g u^x\partial f(X+x)$ to first order. The derivative of this test cancels the extra derivative from its pullback, before taking an exterior limit. For a test specified before normal integration, insert it in the Wick contractions. In particular a displacement $\sqrt g\,v+g w$ and prefactor $h_0+\sqrt g\,h_1+g h_2$ give the two additional coefficients $\langle wh_0+v h_1\rangle$ on $\partial f$ and $\langle v^\mu v^\nu h_0\rangle/2$ on $\partial_\mu\partial_\nu f$. Here the projection is defined in residual coordinates after normal integration. Its pullback to the original normal Lagrangian is independent of the normal fluctuations. Transporting that Lagrangian or the projection requires the same test insertion. This concerns scattering, with no assertion of invariance of every off-shell position observable.

For a locally finite translated partition use the normalised expression with tests $\psi_i f$. Include derivatives of a partition in any pulled-back expression. Their sum in common coordinates is zero. Choose a submersive total-momentum chart. At fixed admissible stubs and after full physical subtraction the stripped coefficient on a compact regular hard chart is smooth in total momentum $P$ along the on-shell packet. Pair poles are avoided and one-hard loops depend on the fixed null invariant with smooth tensor factors. Integrating against a smooth compact packet gives a Schwartz function of $Y$ by integration by parts. Hence smooth bounded exhaustions give the ordinary single delta independently of the exhaustion. This is an **ordered** prescription. The false simultaneous limit $P^2\log\epsilon$ in [D409](../d409/PACKETS.md) is a reason to retain the order.

A scalar added by hand to $A_1(0)$ would survive the mathematics. Its absence or value must come from the specified microscopic action.
