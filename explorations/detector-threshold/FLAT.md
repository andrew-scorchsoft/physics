# A quarter turn changes whether a detector recovers the wave

D62 · 27 December 2026 · Logarithmic band

The maximum proper time fixes the leading exponential. Two detectors with **the same maximum proper time** can nevertheless be on opposite sides of the transition. In the example below a rotation through a right angle suffices. The reason is that propagation has to connect two long narrow regions. How well they overlap depends on their relative orientation.

## 1. A matched experiment

Use the [same six-layer inverse](../smearing-limit/PROOF.md) and one Poisson process. In laboratory coordinates $(t,x,y,z)$ set
$$
 \Psi=1/4-t^2-x^2-y^2-4z^4,\qquad
 J=\exp[-\log^2\Psi]\ \text{where }\Psi>0 ,
$$
extending $J$ by zero elsewhere. Rotate the same pulse by angle $\theta$ in the $y,z$ plane and translate it by $(R,R,0,0)$ to make the receiver $W_\theta$, with $R\ge4$ fixed. By reflections and periodicity take $0\le\theta\le\pi/2$. The supports are smooth and strictly convex. One curvature vanishes at each relevant tip. The two extreme orientations $0,\pi/2$ have identical coordinate widths.

Use the [ball geometry](ROUNDED.md#2-geometry-and-the-general-formula)
$$
 R(1-\beta)=2\beta/\sqrt{1+\beta^2},\qquad
 H=\sqrt{(1+\beta^2)/(1-\beta^2)},\qquad
 D=R(1-\beta)/\sqrt{1-\beta^2}+H .
$$
Indeed the projection of either support onto $(t,x)$ is still the same disc, with unique transverse point zero on its rim. The extreme boosted times are attained at the same two events as for balls, and the displacement in their rest frame is $(D,0,0,0)$. This proves the same maximum proper time for **every** rotation.

Write $T=1/h$, $L=(h/\ell)^2$, $X=T/L$, $\lambda=\lambda_*$, $\gamma=\lambda D$, $C_0=1/(\kappa\lambda^2)$, $m$ as in [PROFILE (3)](PROFILE.md) and $a=\lambda H$. Set
$$
 \begin{aligned}
 I(a,X)&=\int_0^1\exp[-2\log^2(d(1-d))-2aXd]\,dd,\\
 v_1&=D/(2\lambda)+1/(2aH^2),\qquad
 v_2=D/(2\lambda)+1/(2a),\\
 B(\tau)&=\frac1{2\pi\sqrt{v_1v_2}}\int_{\mathbb R}
             \exp[-16a u^4-\tau^2u^2/(2v_2)]\,du,\\
 K(\tau)&=\kappa C_0^2m\,\frac{\pi}{2a}\sqrt{\lambda B(\tau)} .
 \end{aligned}
$$

**Rotation theorem.** Send $T$ to infinity with $X/\log T$ in a fixed compact subinterval of $(0,\infty)$. Uniformly over all angles, including sequences tending to zero, the standard deviation and centred law satisfy
$$
 \sigma_{T,\theta}(X)\sim
 \frac{e^{\gamma X}I(a,X)}{T X^{25/8}}\,
 K(X^{1/4}\sin\theta),\qquad
 \frac{S_\theta-\mathbb ES_\theta}{\sigma_{T,\theta}(X)}
 \ \Longrightarrow\ \mathcal N(0,1).                       \tag{1}
$$
Since $B(\tau)\sim1/(\tau\sqrt{2\pi v_1})$ as $\tau\to\infty$, the power in the denominator is $25/8$ for aligned tips and $13/4$ for any fixed positive angle. The transition in angle is on the scale $X^{-1/4}$. The scalar integral keeps its full shape on this scale. At $\tau=0$ the integral in $B$ equals $\Gamma(1/4)/(2(16a)^{1/4})$.

With $x=(\log T)/\gamma$, the unit standard deviation crossing exists uniquely for large $T$ and obeys
$$
 X_{*,\theta}=x+\frac{(25/8)\log x-\log[I(a,x)K(x^{1/4}\sin\theta)]}{\gamma}
 +o(1).                                                   \tag{2}
$$
The angle may depend on $T$, held fixed when varying $X$ at that $T$. At any bounded offset converging to $s$, $S_\theta-S_{0,\theta}$ converges in law to $\mathcal N(0,e^{2\gamma s})$ where $S_{0,\theta}$ is the corresponding continuum reading. Within the band, offsets tending to minus infinity give mean-square recovery and offsets tending to plus infinity give escape from every fixed-length interval uniformly in its centre.

**One schedule, opposite outcomes.** Choose
$$
 X=x+\gamma^{-1}\left[(51/16)\log x-\log I(a,x)\right].
$$
The aligned standard deviation grows like a positive constant times $x^{1/16}$, and the rotated one at $\pi/2$ decays like a positive constant times $x^{-1/16}$. By the union bound, on a shared sample the aligned reading escapes and the rotated reading recovers with probability tending to one for any fixed escape interval and positive recovery tolerance. Both continuum readings are positive because the light cone crosses the two interiors. They can differ, and dividing each reading by its own continuum value leaves the distinction intact. This is a limit statement, with particularly slow powers of $\log T$.

## 2. The general formula behind the rotation

Use the lab separation, unique tips, local rest coordinates, amplitude and defining function assumptions of [ROUNDED §2](ROUNDED.md#2-geometry-and-the-general-formula), replacing its positive Hessian condition as follows. In window units take orthonormal frames $O_i$ for the local spatial coordinates $\mathbf z$ at $i=J,W$, and write $\mathbf z=O_i u$. The receiver coordinates are reflected towards the source as there. Choose even integers $p_{ij}\ge2$ and let
$$
 D_i(X)=\operatorname{diag}(X^{-1/p_{ij}}),\qquad
 B_i=\sqrt X\,O_i D_i(X),\qquad d_i=|\det B_i| .
$$
Assume the smooth boundary $t=g_i(\mathbf z)$ has anisotropic leading polynomial $\Phi_i$ in the following sense. The Taylor terms $u^\alpha$ of $g_i(O_i u)$ of weight $\sum_j\alpha_j/p_{ij}<1$ all vanish, and those of weight one sum to $\Phi_i(u)>0$ for $u\ne0$. This includes positive quadratic forms, and permits mixed terms. The data may be rotated as in §1, with the same local functions in the rotated frames, a common positive lab time gap, bounded supports and uniform smooth bounds and isolation of the tips. In the general family we keep the boost, $D$, the powers and the local functions fixed.

Define
$$
 \begin{aligned}
 G_D(w)&=\lambda(\lambda/(\pi D))^{3/2}\exp(-\lambda |w|^2/D),\\
 M&=[B_J\ B_W],\qquad \mathcal J=\sqrt{\det(MM^{\mathsf T})},\\
 \mathcal B_X&=\int_{\mathbb R^6}
 e^{-2\lambda(\Phi_J(u)+\Phi_W(v))}\,G_D(M(u,v))\,du\,dv,\\
 \mathcal K_X&=\kappa C_0^2m\left[
 d_Jd_W\mathcal B_X
 \prod_{i=J,W}\frac{|A_i(0,\mathbf0)|^2}{b_i}
 \right]^{1/2},\qquad b_i=\partial_t\Psi_i(0,\mathbf0)>0 .
 \end{aligned}
$$
Here $A_i$ is the local amplitude multiplying $\exp[-\log^2\Psi_i]$. Then
$$
 \sigma_T(X)\sim\frac{e^{\gamma X}}{T X^{13/4}}\,
 \mathcal K_X\sqrt{I(\lambda/b_J,X) I(\lambda/b_W,X)},\qquad
 \mathcal B_X\asymp \mathcal J^{-1}.                       \tag{3}
$$
The same standard normal limit and crossing assertions hold by using the power $13/4$ and the corresponding product and coefficient from (3) in (2). For positive quadratic forms this reduces to [ROUNDED (4)](ROUNDED.md) by Gaussian convolution. For the proof the key point is the **relative** accuracy in (3). A bounded absolute error tending to zero in $\mathcal B_X$ would give no information for the flattened tips.

For fixed frames there is a simple rule for the power. Give each of the six frame columns weight $\delta_{ij}=1/2-1/p_{ij}$. Let $s$ be the sum of the six weights and $s_*$ the largest sum on a linearly independent triple. Then $\mathcal K_X\sim c X^{(s-s_*)/2}$ for some $c>0$. Indeed, partition $M=[U\ V]$ with $U$ a maximising triple. In the integral defining $\mathcal B_X$ change the three corresponding variables to $w=M(u,v)$, retaining the other three variables $r$. The Jacobian is $1/|\det U|$, a constant times $X^{-s_*}$. The three replaced variables are $U^{-1}w-U^{-1}Vr$. Both matrices converge, since $U^{-1}$ is a fixed inverse multiplied on the left by nonpositive powers of $X$, and Cramer's rule for $U^{-1}V$ uses only triples of no greater weight. The exponentials in the original variables are bounded by $C e^{-c|r|^2}$ by weighted homogeneity and positivity. Dominated convergence gives the claimed positive constant.

## 3. Tilted endpoints on the correct derivative scales

For a single end omit $i$, write $\delta_X=D_i(X)$, $a_i=\lambda/b_i$ and let $u$ now denote the scaled variable $\mathbf z=O_i\delta_X u$. Put $P(u)=\sum |u_j|^{p_{ij}}$. Weighted Taylor expansion gives $\Phi_i(u)\asymp P(u)$, $g_i(\mathbf z)\asymp P(u)/X$ near the tip, and
$$
 Xg_i(O_i\delta_Xu)=\Phi_i(u)+o(1)
$$
uniformly for $P(u)\le\log^3 X$. Indeed positivity and compactness give comparability on $P=1$, and normalising by $P$ handles all other radii. Expand to any fixed Taylor order exceeding twice the largest power. Each retained term above weight one has a fixed extra negative power of $X$ after scaling, with at most logarithmic losses on the indicated set. The remainder is bounded by $C|\mathbf z|^{n+1}$ at order $n$.

Let $t$ be inward time in window units and $d=\Psi_i(t,\mathbf z)$. Locally
$$
 t=g_i(\mathbf z)+d/b_i+O(d|\mathbf z|+d^2),
 \qquad \partial_d t\to1/b_i,\qquad Xt\ge c(Xd+P(u)).
$$
For $P(u),Xd\le\log^3 X$ the error in $Xt$ is $o(1)$ uniformly, and $\log^2 d$ may be replaced by $\log^2(d(1-d))$ at the same precision. The complementary tails are $O(X^{O(1)}e^{-c\log^3 X})$ in window units, including any fixed factors $d^{-j}(1+|\log d|)^k$ on this patch. This follows by keeping half the time tilt and using integrability with $e^{-2\log^2d}$. Outside a fixed tip neighbourhood uniqueness gives exponential suppression. The error in using $\lambda$ in the tilt instead of $\lambda_L$ is $o(1)$ in the exponent by [ROUNDED §3](ROUNDED.md#3-tilted-mass-and-frequency-localisation).

For the tilted input $i_*$ in smearing units write $N_i=\|i_*\|_2$ and $I_i=I(a_i,X)$. The preceding estimates and [PROFILE §2](PROFILE.md#2-the-two-longitudinal-faces) give
$$
 N_i^2\sim T^4 X^{-3/2}d_i I_i\,
       \frac{|A_i(0,\mathbf0)|^2}{b_i}\int e^{-2\lambda\Phi_i(u)}\,du .
 \tag{4}
$$
In fact on the restricted set the unnormalised squared measure is, up to a uniform factor $1+o(1)$, the product obtained in (4) before integrating in $u,d$. The tail bounds above beat every fixed power of $X$ relative to (4).

We need the following stronger version of frequency localisation. Put
$\mathcal D_j=T X^{-1/p_{ij}}\partial_{O_i e_j}$ in smearing units, at **fixed Cartesian time**, and let $\nabla$ include all four coordinates in those units. Then
$$
 \|\mathcal D^\alpha i_*\|_2=O(N_i)
   \quad\text{for every fixed }\alpha,\qquad
 L\|\nabla i_*\|_2=O((\log X)^{-1/2})N_i.                 \tag{5}
$$
For the first bound use the local factorisation $\Psi_i=(t-g_i)\,b(t,\mathbf z)$ with smooth positive $b$. For every nonempty scaled spatial derivative the derivative of $g_i$ is bounded by $X^{-1}$ times a fixed polynomial in $1+|u|$ on the patch. This follows by the same Taylor expansion, now through order $n$ large enough that $n-|\alpha|>\max_j p_{ij}$. Differentiation in the scaled variables leaves the powers of $X$ of the Taylor monomials unchanged. Consequently
$$
 |\mathcal D^\alpha\Psi_i|
 \le C(1+|u|)^C (d+1/X),\qquad |\alpha|\ge1 .
$$
Spatial derivatives of the time tilt vanish at fixed time. By the chain rule derivatives of the remaining exponential divided by that exponential are bounded by a fixed polynomial in $1+|u|$ and
$$
 (1+|\log d|)\big(X^{-1/p_{\max}}+(Xd)^{-1}\big),
 \qquad p_{\max}=\max_j p_{ij}.
$$
Here the sharper factor $X^{-1/p_{\max}}$ multiplying the first term comes from a nonempty derivative of the smooth $b$ in $(t-g_i)b$ when no derivative hits $g_i$. Explicitly, $|\mathcal D^\alpha\Psi_i|/d\le C(1+|u|)^C[X^{-1/p_{\max}}+(Xd)^{-1}]$, and the $j$th ordinary derivative of $e^{-\log^2d}$ divided by that function is bounded by $C_j d^{-j}(1+|\log d|)^j$. The displayed polynomial has bounded moments of all fixed orders in the normalised product measure. For the depth variable put $d=e^{-w-y}$ where $w e^w=a_i X/2$. Then $(Xd)^{-1}=a_i e^y/(2w)$ and the weighted domination in [PROFILE §2](PROFILE.md#2-the-two-longitudinal-faces) covers all fixed powers of $1+|y|$ and $e^{|y|}$. The discarded tails are negligible by the preceding integrability bound. This proves the first assertion.

The second assertion follows exactly by the integration by parts in [ROUNDED §3](ROUNDED.md#3-tilted-mass-and-frequency-localisation) with the new product measure. In window units the Laplacian of $\log^2d+\lambda_L Xt$ is bounded by $C(1+|\log d|)/d^2$ on the patch. Its absolute expectation is $O(X^2/\log X)$, and the smooth amplitude and cutoff terms are bounded. Rescale the gradient by $T^{-1}$ to obtain (5).

In the Fourier variables dual to smearing units, (5) and Plancherel imply that outside $L|\xi|\le(\log X)^{-1/4}$ the squared Fourier mass of $i_*$ is $o(N_i^2)$. The same holds for every fixed $\mathcal D^\alpha i_*$ by Cauchy–Schwarz, using the bounded norm of $\mathcal D^{2\alpha}i_*$. Thus [PROFILE §§1, 3](PROFILE.md) gives, with the endpoint kernels and step displacement $y$ of [ROUNDED §4](ROUNDED.md#4-keeping-the-signed-ends),
$$
 \|\mathcal D^\alpha[A_y(z)-C_0J_*(z)\chi_L(y)]\|_{L^2(dz\,dy)}
     =o(L N_J),                                            \tag{6}
$$
and similarly at the receiver. The derivatives act on the base point holding $y$ fixed. The corresponding norms of both terms separately are $O(LN_J)$. The shape-independent multiplier bound is $O(L)$ everywhere and its difference from the limiting replacement is $o(L)$ on the shrinking band.

## 4. The central overlap to relative precision

For $DT/2\le d^0\le DT$ the middle kernel of [ROUNDED §5](ROUNDED.md#5-a-spatial-local-limit-for-propagation) satisfies the strengthening
$$
 L^2 X^{3/2}v_{\ge12}(d)
     \le C e^{-c|\mathbf d/(L\sqrt X)|^2}.                  \tag{7}
$$
In the proof of (11) there, split the sum of $n$ steps into two groups and apply the exponential Markov bound to the largest centred coordinate among time and space. The moment generating function estimate is uniform since the spatial norm is bounded by the time. One may therefore use the larger of $|d^0/L-n\mu_L|$ and $|\mathbf d|/L$ in the exponent there, adjusting constants for a component of the spatial vector. Split this exponent in half for the two deviations. On the central range $n\asymp X$ use $|\mathbf d|/L\le DX$ by causality, obtaining the spatial factor in (7) times the summable time bound. Off this range absorb the spatial factor into half the exponentially small time tail. This proves (7) after summing. The local limit on compact rescaled spatial sets remains (10) there.

We now show why (6) suffices despite the small overlap. In the six scaled spatial coordinates $(u,v)$ choose the three columns of $M$ giving the largest absolute determinant. Their submatrix $U$ has
$$
 |\det U|\ge\mathcal J/\sqrt{20}
$$
by Cauchy–Binet. For any fixed displacement $\eta$ and fixed values of the other three coordinates, integration of $e^{-c|M(u,v)+\eta|^2}$ in the chosen coordinates costs at most $C/\mathcal J$. Take a supremum of each squared endpoint kernel in its own chosen coordinates. Integrate each such supremum in the remaining base coordinates and the step. This costs at most a constant times the sum of its squared norms with scaled derivatives through order two, after including the spatial Jacobians. Indeed the full change of spatial variables at each end has constant Jacobian $T^3 X^{-3/2}d_i$, and $H^2(\mathbb R^j)$ bounds the supremum in $0\le j\le3$ scaled coordinates. The choices of columns are finite, so these bounds are uniform.

In particular, in [ROUNDED (12)](ROUNDED.md#6-assembly-of-the-variance) summed over $n\ge12$ on the long-time region, the upper bound on the integral with two squared ends of the sizes in (6) is
$$
 C\epsilon^4 L^{-2}X^{-3/2}\mathcal J^{-1}
                  (L N_J)^2 (L N_W)^2 .                   \tag{8}
$$
Here $\mathbf d/(L\sqrt X)$ is the negative of $M(u,v)$ plus a shift from the two steps. The shift is fixed when integrating the chosen coordinates. Replacing either end by its error in (6) makes the bound little-oh of this scale. The triangle inequality for the weighted $L^2$ norm therefore permits both replacements at relative precision once the leading positive size is established.

The same integration gives $\mathcal B_X\le C/\mathcal J$ using $e^{-2\lambda\Phi_i(u)}\le C e^{-c|u|^2}$. For a lower bound integrate over the unit ball of the three-dimensional kernel of $M$ and, independently in its orthogonal complement, over $|M(u,v)|\le1$. The volume in the latter space is the unit ball volume divided by $\mathcal J$. All singular values on that complement are at least $\sqrt2$ because $B_i B_i^{\mathsf T}\ge\mathrm{Id}$. Both factors of the integrand are bounded below on the product. Hence $\mathcal B_X\asymp\mathcal J^{-1}$.

After replacement, condition on the two steps with densities proportional to $\chi_L^2$. Their times divided by $L$ have uniform exponential tails by [PROFILE (3)](PROFILE.md). On step times at most $L\log^2 X$, and on the restricted product regions in §3, $d^0/(LX)\to D$ and the shift from the steps in units $L\sqrt X$ is $o(1)$ uniformly. The omitted mass contributes less than every fixed inverse power of $X$ on the scale before the $\mathcal J^{-1}$ improvement, using the bounded central kernel. This suffices since $\mathcal J$ grows at most polynomially. On $|M(u,v)|\le K$ for any fixed $K$, the local limit and continuity give a uniform $o(1)$ absolute kernel error in (7) units. Integration of the product density here costs $O_K(1/\mathcal J)$ by the same determinant argument. On its complement (7) and the Gaussian limiting bound cost $O(e^{-c'K^2}/\mathcal J)$ for large $X$. Sending $K$ to infinity yields relative precision. The uniform product approximation of §3 gives
$$
 \mathbb E F^2\sim
 \epsilon^4 C_0^4(m L^2)^2 L^{-2}X^{-3/2}\,
 \mathcal B_X
 \prod_{i=J,W}\left[T^4X^{-3/2}d_i I_i
                    |A_i(0,\mathbf0)|^2/b_i\right].          \tag{9}
$$
All discarded orders and short central times cost $L^2 X^{O(1)}e^{-cX}$ by the damping and envelope proof in [ROUNDED §§4, 6](ROUNDED.md). It needs only the polynomial derivative bounds on the original tilted inputs and disjoint lab supports, still valid uniformly here. The right side of (9) is $L^{2+o(1)}$, since $\log I_i=O(\log^2 X)$. Thus the same reduction and [martingale limit](GAUSSIAN.md) apply. Restoring $\kappa T^{-6}L^4e^{\lambda_L DX}$ in standard deviation yields (3).

For crossing inversion $\log\mathcal K_X=O(\log X)$, and replacing $X$ by $X+O(\log^2 X)$ changes $\mathcal K_X$ by a factor $1+o(1)$ uniformly. To see this, on the restricted region $\|M\|=O(\sqrt X)$ and $|(u,v)|=O(\log^{3/2}X)$. Each changing power in $M$ has relative variation $O(\log^2 X/X)$, giving an absolute $o(1)$ change in $M(u,v)$. Use the same compact-set and tail split as for (9), with the bound for the shift on the restricted region. The discarded spatial tails are superpolynomially small. The determinant prefactors change by $1+o(1)$ directly. The scalar integral stability, strict variance monotonicity and inversion in [ROUNDED §7](ROUNDED.md#7-locating-the-crossing-and-using-it) now prove the crossing and probability claims. The $O(T^{-2})$ mean error is uniform under the allowed rotations by the fixed lab time gap and bounded derivatives.

## 5. Integrating the rotated example

In the boosted coordinates the local defining function is as in [ROUNDED (3)](ROUNDED.md), with the transverse quadratic pair replaced by $y^2+4z^4$ in its own frame. Thus $b_i=1/H$, the tip amplitudes equal one and the leading boundary term is
$$
 \Phi_i(u)=H(H^2u_1^2+u_2^2+4u_3^4).
$$
Indeed the extra terms involving time in the defining function have weight greater than one on solving for the boundary. Put $r=X^{1/4}$, so $d_J=d_W=r$. Let $e_1$ be the longitudinal unit vector, and $e,f$ the two transverse axes. Take $e'=\cos\theta\,e+\sin\theta\,f$ and $f'=\cos\theta\,f-\sin\theta\,e$ at the receiver. Define $Z=\pi/(2aH)$ and
$$
 V_\theta=\frac D{2\lambda}\mathrm{Id}
  +\frac{e_1e_1^{\mathsf T}}{2aH^2}
  +\frac{ee^{\mathsf T}+e'e'^{\mathsf T}}{4a}.
$$
Write $\varphi_V$ for the centred normal density with covariance $V$. Integrating out the two quadratic variables at each end by Gaussian convolution gives exactly
$$
 \mathcal B_X=Z^2\lambda\int_{\mathbb R^2}
  e^{-8a(s^4+t^4)}\varphi_{V_\theta}(r(sf+tf'))\,ds\,dt.
$$
Put $\tau=r\sin\theta$ and $w=r(s+t\cos\theta)$. After extracting $Z^2\lambda/r$ the integral becomes
$$
 \int_{\mathbb R^2}
 e^{-8a[(w/r-t\cos\theta)^4+t^4]}
 \varphi_{V_\theta}(wf-\tau t e)\,dw\,dt.                   \tag{10}
$$
For bounded $\tau$, $\theta\to0$ and the integral differs from $B(\tau)$ by $o(1)$ uniformly. Domination follows from $Ce^{-c w^2-8a t^4}$ and the limit is obtained on each convergent subsequence by integrating out $w$. For $\tau\to\infty$ put $y=\tau t$. The quartic factor tends to one on compact $(w,y)$ sets uniformly and the tails are bounded by a fixed integrable Gaussian. The remaining density integrates to $1/\sqrt{2\pi v_1}$ over this plane at every angle, since the longitudinal marginal is fixed. Thus (10) is asymptotic to $1/(\tau\sqrt{2\pi v_1})$, as is $B(\tau)$ by simple rescaling. These two cases prove $\mathcal B_X\sim Z^2\lambda B(\tau)/r$ uniformly in angle. Substituting in (3), $d_Jd_W=r^2$ and $HZ=\pi/(2a)$ give (1) and (2).

## 6. Independent limiting fluctuations on the same sample

The two centred readings at angles $0$ and $\theta$ divided by **their own** standard deviations converge jointly to independent standard normals whenever $\tau=X^{1/4}\sin\theta\to\infty$. This includes a right angle. In fact the same argument works for two angles with $\tau_1$ bounded and $\tau_2\to\infty$.

To see this, use the nonnegative long-time measure in [ROUNDED (12)](ROUNDED.md#6-assembly-of-the-variance) summed over $n\ge12$, before inserting the endpoint factors. The two deterministic functions in this common $L^2$ space are the products of the source and receiver endpoint kernels. The ordered isometry gives their inner product for the corresponding covariance. Short times and low orders are negligible for each squared norm and hence also for the covariance by Cauchy–Schwarz. By (6)–(9), replacing the functions changes their normalised inner product by $o(1)$.

Under the probability measure from each squared replacement, examine the **same** variable
$$
 U=X^{1/4}\mathbf z_W\cdot f
   = t\cos\theta + r^{-1}v\sin\theta
$$
where $\mathbf z_W$ is the local receiver position in window units, $t$ here is its scaled quartic coordinate as in (10), and $v$ its scaled quadratic coordinate along $e'$. The relative product and kernel approximations in §4 hold in integrated absolute error, so still apply when testing by any bounded indicator. Under the resulting spatial law in (3), $v/r\to0$ in probability. Its tail above $\eta r$ in absolute value costs $O(e^{-c_\eta r^2})$ before normalisation, whereas $\mathcal B_X$ decays at most polynomially. The marginal of the quartic coordinate is exactly the normalised $t$-marginal in (10). When $\tau$ converges to a finite limit, (10) shows that $U$ converges in law to a continuous distribution without an atom at zero. When $\tau\to\infty$, the same calculation shows $\tau t$ is tight and $U\to0$ in probability. Split the normalised inner product on $|U|<\eta$ and its complement. Bound each piece by Cauchy–Schwarz and let $\eta\downarrow0$ after taking the limit. This proves vanishing correlation, taking subsequences for a bounded nonconvergent $\tau_1$.

For joint normality the mixed bracket argument in [PAIRED §2](PAIRED.md#2-proof-of-the-joint-limit) applies with common $H$ and two different $B$ kernels. The ratios of the standard deviations of the retained stochastic integrals grow at most as powers of $X$ by (1), hence are $L^{o(1)}$. Thus, for a fixed linear combination of standardised integrals, first put both on the scale of one of them. The corresponding deterministic coefficients cost $L^{o(1)}$ in the fourth moment and bracket estimates. Every nonzero combination has positive limiting variance after standardisation by vanishing correlation. Cramér–Wold and the reduction prove the claim.

## Checks and open questions

The [deterministic check](check_flat.py) compares the original overlap and the reduced angular formula by separate quadratures, and checks the power law and the quadratic limit. It uses no detector simulations. The prior comparison in [PRIOR3](PRIOR3.md) concerns the earlier finite-type, propagation and window calculations.

The transition time may be far beyond the range of direct numerical tests. Can a finite density exhibit a useful rotation effect before the asymptotic separation develops? The proof keeps isolated tips with a positive weighted leading polynomial. It does not cover a tip flat to every order, multiple competing tips or single-sample escape far above the logarithmic band.
