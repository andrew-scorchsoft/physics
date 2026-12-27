# A single changed count at the receiver

D49 · 27 December 2026 · Auxiliary estimate

Suppose the last added point changes the count on one edge. We allow arbitrary noise in the field entering that edge. The light-cone moment of the step still cancels the dominant term because the field propagated back from the receiver varies slowly.

## Statement

Use $y^2=(y^0)^2-|\mathbf y|^2$, $c_4=\pi/24$ and $T\ge2$. Let $g$ satisfy

$$
 |g(p)|\le C e^{-c p^2},\qquad
 \int_0^\infty p^2g(p)\,dp=0 .
$$

Here $p$ is squared proper time. For the finite-layer mean step $k(V)$, take $g(p)=k'(c_4 p^2)$. Integration by parts makes the second condition equivalent to $\int_0^\infty k(c_4 p^2)\,dp=0$.

For an arbitrary incoming $H\in L^2(\mathbb R^4)$ and a receiver profile $\psi_T$ define

$$
 (A_T H)(z)=\int_{y,w\succ0,\ y^0+w^0\le T}
 H(z-y)\,\psi_T(z+w)\,g((y+w)^2)\,d^4y\,d^4w .
$$

An extra factor depending only on $y^0,w^0$ and bounded by one is allowed. On a lab time slab of duration $T$, extend $H$ and $\psi_T$ from their respective incoming and outgoing supports. If both vanish outside the slab, $z$ automatically belongs to it.

* If $\psi_T(x)=\Psi_T(x/T)$ with $\int(1+|q|^2)|\widehat\Psi_T(q)|\,d^4q\le C$, then $\|A_T\|_{2\to2}\le C'\log(2T)$.
* If $\|\psi_T\|_\infty\le1$ and $\operatorname{Lip}(\psi_T)\le C/T$, then $\|A_T\|_{2\to2}\le C' T^{3/2}\log(2T)$. No support bound is needed.

Both bounds gain a power over $T^2$. The second also holds for a profile given only on a slab, if $H$ vanishes before its lower face and the profile vanishes at its upper face. Extend the profile by zero above the slab and constantly in time below it. Values below the slab do not enter the integral.

## Proof for a plane wave at the receiver

Set $\psi_T(x)=\exp(iq\cdot x/T)$, using Euclidean Fourier coordinates. After taking out the modulation $\exp(iq\cdot z/T)$, the operator is convolution. For incoming frequency $k$ its multiplier is the integral above with the fields replaced by
$\exp(-ik\cdot y+iq\cdot w/T)$. We prove the uniform bound

$$
 |M_T(k,q)|\le C(1+|q|^2)\log(2T). \tag{1}
$$

Write $u=y^0$, $v=w^0$, $t=u+v$, $s=y^2$, $\sigma=w^2$, $p=(y+w)^2$. Let $n$ be the direction of $\mathbf y$ and $\varphi$ the azimuth of $\mathbf w$ about $n$. Using $p$ for their angle gives

$$
 d^4y\,d^4w=\tfrac18\,du\,dv\,ds\,d\sigma\,dp\,d\Omega_n\,d\varphi .
$$

Indeed the two radial Jacobians give $|\mathbf y||\mathbf w|/4$, and the derivative of $p$ with respect to the cosine is $-2|\mathbf y||\mathbf w|$. Degenerate radii have zero measure.

**The allowed area.** At fixed $u,v,p>0$, let $E$ denote the domain of $s,\sigma$. It has $0\le s\le u^2$, $0\le\sigma\le v^2$, and

$$
 p_-=s+\sigma+2uv-2\sqrt{u^2-s}\sqrt{v^2-\sigma}
 \ \le p\le\
 p_+=s+\sigma+2uv+2\sqrt{u^2-s}\sqrt{v^2-\sigma}.
$$

By the arithmetic-geometric mean inequality, $E$ is contained in the triangle

$$
 L=\{s,\sigma\ge0:\ t(s/u+\sigma/v)\le p\},\qquad
 |L|=p^2uv/(2t^2).
$$

In fact $|L\setminus E|\le C |L|p/(uv)$. When $p/(uv)$ exceeds a fixed small constant the bound follows from containment. Otherwise $s/u^2,\sigma/v^2\le p/(uv)$ throughout $L$, and $p_+\ge2uv>p$. Taylor's formula gives $p_-\le t(s/u+\sigma/v)+Cp^2/(uv)$, so only a strip of relative area at most $Cp/(uv)$ can be lost.

**The angular average.** We compare the average of the spatial phase on $E$ to the average with $\mathbf y=u n$ and $\mathbf w=v n$. The latter is independent of $s,\sigma,p$. For $p/(uv)$ small, set $r=\sqrt{u^2-s}\ge u/2$ and $b=\mathbf w\cdot n$. Then

$$
 b=\frac{uv-(p-s-\sigma)/2}{r},\qquad
 |b-v|\le Cp/u,\qquad |\mathbf w-bn|^2\le Cpv/u .
$$

These follow from $u-r\le s/u\le p/t$ and $s+\sigma\le p$. At fixed $n$ the transverse vector has zero mean over $\varphi$. Expanding its phase to first order and bounding the quadratic remainder shows that replacing $\mathbf w$ by $vn$ in the average costs at most
$C(|q|p/(Tu)+|q|^2pv/(T^2u))$.

The remaining spatial average over $n$ equals
$\operatorname{sinc}(|r\mathbf k-v\mathbf q/T|)$, where $\operatorname{sinc}(a)=\sin(a)/a$. Its derivative in $r$ on $[u/2,u]$ has magnitude at most $C(1+|q|)/u$. Indeed $|\operatorname{sinc}'(a)|\le C/(1+a)$ and $r|\mathbf k|\le |r\mathbf k-v\mathbf q/T|+|q|$. Replacing $r$ by $u$ therefore costs at most $C(1+|q|)p/(ut)$, uniformly even at arbitrarily large incoming frequency.

Since $t\le T$, the combined error is at most $C(1+|q|^2)p/(uv)$. This also bounds the trivial error when $p/(uv)$ is large. Temporal phases do not change.

**The moment.** After replacing $E$ by $L$ and taking the simplified phase, the integral in $s,\sigma,p$ is proportional to
$[uv/(2t^2)]\int_0^\infty p^2g(p)\,dp=0$. For $1\le t\le T$ the area and angular errors together are bounded by

$$
 C(1+|q|^2)\int_1^Tdt\int_0^t\frac{du}{t^2}
 \int_0^\infty p^3|g(p)|\,dp .
$$

For $t\le1$ use the absolute integral over $L$ instead, which is bounded. This proves (1). The same absolute estimate for all $t\le T$ gives $\int |g((y+w)^2)|\,d^4y\,d^4w\le CT^2$ on the truncated domain. It justifies convolution and bounds $\|A_T\|_{2\to2}$ by $CT^2\|\psi_T\|_\infty$ without any cancellation.

## From a plane wave to a profile

Plancherel and Fourier inversion give the stated logarithmic estimate by integrating (1) against $|\widehat\Psi_T|$.

For a Lipschitz profile first restrict the output to a lab cube of side $T$. Causality and the time cutoff confine both inputs to the concentric cube of side $3T$. Multiply the receiver profile by a smooth cutoff equal to one there and zero outside the cube of side $5T$. After translation and dilation its rescaled profile $\Psi_T$ has uniformly bounded Lipschitz and $H^1$ norms. Mollify it on the rescaled coordinates with a smooth compactly supported unit-mass kernel of width $\eta\le1$. The uniform error is $O(\eta)$, so the operator error is at most $CT^2\eta$. For the mollified profile, Cauchy–Schwarz gives

$$
 \int (1+|q|^2)|\widehat\Psi_T(q)\widehat\rho(\eta q)|\,d^4q
 \le C\|\Psi_T\|_{H^1}
 \left(\int(1+|q|^2)|\widehat\rho(\eta q)|^2\,d^4q\right)^{1/2}
 \le C'\eta^{-3}.
$$

Choose $\eta=T^{-1/2}$. The bound on each cube multiplies only the $L^2$ norm of the incoming field in the cube of side $3T$. Tiling spacetime by disjoint output cubes, squaring and summing uses bounded overlap of the enlarged cubes and proves the result.

## Scope

This controls a single final point inside a counted edge. It does not give an estimate for several points in that edge, or for a field that fluctuates on both sides of the point.
