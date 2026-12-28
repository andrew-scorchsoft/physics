# Duration from five ordinary variances at one separation

D105 · 27 December 2026 · [Tests](PLAN104.md) · [Search](PRIOR105.md) · [Sampling proof](SAMPLING105.md)

## What to measure

Use the [turned experiment](TURN103.md), fixed $R\ge4$, $s=t_{\rm lab}-2$, smooth odd $H(s)$ supported strictly inside $(-3/2,3/2)$, and the same laboratory perturbation $4bH(s)(z^2-y^2)/X$ throughout. Use one cutoff flat near the union of all hulls. Let
$$
 u=((R-1)/(R+1))^2,\quad w=1-u,\quad B=3-u,\quad e=(2-u)/2,\quad
 \mu=\langle z^2\rangle,\quad \alpha=\gamma/(R+1).
$$
Write $A_j=\int s^j H^2\,ds$, $P_0=\int(\int_{-\infty}^s H)^2\,ds$, $a_j=b^2 A_j$ and $p_0=b^2P_0$. For $a_0>0$ the squared rms duration is $r=a_2/a_0$. This is a property of the unobserved profile.

Let $V_i(d)$ be the ordinary variance with the pair pointing along axis $i=x,y$ and **both windows** displaced by $d$ in lab $z$ from their centred positions. All configurations use gain one and the same homogeneous variance $\sigma_0^2$. The scan requires additional access to the medium. Set
$$
 D_i(t)=\frac{X}{\alpha\sigma_0^2}\frac{V_i(\sqrt t)-V_i(0)}{t},\qquad t>0.
$$
For fixed offsets we obtain
$$
 \begin{aligned}
 D_x(t)&=-B(t+4\mu)a_0+4wp_0+O(X^{-1/2}),\\
 D_y(t)&=-B(t+6\mu)a_0+2Bu a_2+2(2-u)wp_0+O(X^{-1/2}). \tag{1}
 \end{aligned}
$$
Take $v>0$ large enough that $t=e(v+4\mu)-6\mu>0$ and any fixed $0<l<v$. Five ordinary variances at $x:0,\sqrt l,\sqrt v$ and $y:0,\sqrt t$ give
$$
 a_{0,X}=\frac{D_x(l)-D_x(v)}{B(v-l)},\qquad
 a_{2,X}=\frac{D_y(t)-eD_x(v)}{2Bu}.                              \tag{2}
$$
These differ from $a_0,a_2$ by $O(X^{-1/2})$ in the logarithmic band. Four settings suffice for $a_2$ alone. In the ratio, **the entire homogeneous calibration cancels**, including $X/\alpha$ and any common multiplicative conversion. An equal additive noise variance across settings, independent of the signal, cancels too. This requires stability across the scan. At a fixed nonzero signal the population ratio has bias $O(X^{-1/2})$. The constants can depend on $H,b$ and the settings. There is no certified numerical onset.

To check (1), the joint time and longitudinal reversal still flips the sign of the perturbation while interchanging the ordinary pulses. The exact variance therefore equals the sign average. On the $x$ axis use [EVEN91 (1)](EVEN91.md) with $Q=4((z+d)^2-y^2)$. The aperture mean of $Q^2/16$ increases by $d^4+4\mu d^2$ since the two transverse second moments agree. The mean of $|\nabla Q|^2/64$ increases by $d^2$. On the $y$ axis use [TURN103](TURN103.md) with $q=(z+d)^2$. Its mean increases by $d^2$ and its second moment by $d^4+6\mu d^2$. The constant term drops out. The earlier results give the limits. The rate needs the extra argument below.

## Why the scalar bias shrinks at this rate

Use [EVEN91 §§2–7](EVEN91.md), with $L$ now the smearing scale. Replacing the exact endpoint fields by their limiting longitudinal profiles would introduce an unquantified error. We only need the sign average and an ordinary reading. Errors below use homogeneous variance units, **after** multiplying the difference by $X$. Error estimates under an integral refer to integrated absolute error against the positive homogeneous path measure, normalised by its total mass. Its mass before normalising agrees with the reduced homogeneous variance up to smaller than every inverse power in relative error, by EVEN91 §2.

Keep $n\asymp X$ central steps and end depths at most $Lh$, $h=(\log X)^3$. The discarded parts are smaller than every inverse power. The scalar substitution in EVEN91 §5 costs $O(X^{7/2}/L)$. The degree remainder, two exceptional insertions and fourth-order exponential remainder cost $O(X^{-1})$ after scaling. For one exceptional insertion the sign average gains $O((\sqrt X+h)/X)$ by EVEN91 §6, hence the cost is $O(X^{-1/2})$. The general zero-line case uses §9 there. Let $P(a)$ be the extremal segment written in lab coordinates through the transverse coordinate $\zeta$ of the first mark. Write $g=G(P)$, $l_\parallel$ for the boosted axial derivative of $G$ there, $h_\perp$ for its transverse gradient, and $D=2\sqrt R$.

For steps $U_i$ in boosted $L$ units, let $C_i$ be the first two components of their partial sum minus $i/n$ times their total, and $Y_i$ the transverse partial sum. With $a_i=i/n$ form
$$
 Z=X^{-1}\sum_{i=0}^{n-1}
 \left[D^{-1}g'(a_i)C_i^0+l_\parallel(a_i) C_i^1+h_\perp(a_i)\cdot Y_i\right].
$$
The scaled integrand up to integrated error $O(X^{-1/2})$ is
$$
 \frac{b^2}{8X}(Z+J)^2-\frac{b^2n}{4X}\int_0^1g^2\,da.              \tag{3}
$$
Here $J$ retains a possible logarithmic loss in EVEN91 §7. The time and axial displacement of the actual interpolated inner tips from the extremal line is affine in $a$ and $O(h/X)$. Include its linear Taylor contribution to $\sum G$ in $J$, along with the initial transverse displacement from the first mark to the first visit dotted into $\sum h_\perp$ in window units. Thus $J=O(h)$ and is independent of the order of the steps and of their transverse signs at fixed longitudinal ends, end displacements and $\zeta$. With $M$ the centred maximum of EVEN91 (3), the remaining Taylor error in $\sum G$ is $O(1+(M+h)^2/X)$ by the zero segment integral and a bounded Riemann error. The error in $\sum G^2$ is $O(1+M+h)$. These bounds give (3) by the moment estimates there. The $J^2/X$ term costs $O(h^2/X)=O(X^{-1/2})$. We eliminate the cross term below.

### Separate the transverse factors with a rate

At either end replace the homogeneous kernel $A(z,x)$ or $B_f(q,p')$ for $f=1$ by the product of the corresponding transverse pulse $p$ at the outer mark and a kernel independent of that transverse coordinate. For the latter apply the same **signed** endpoint operator with transverse input equal to one on a fixed enlarged aperture and smoothly cut off further out. On the depth restriction every contributing input coordinate is within $O(h/X)$ in window units of the outer mark. Translation invariance gives a common value at fixed longitudinal mark and end displacement wherever $p$ is nonzero. This value can be used everywhere as the factor multiplying $p$.

The difference has $N$ norm at most $C(h/X)LT\sqrt{M_L}$ in the notation of [ODD91 (3)](ODD91.md). Its partition argument applies with the enlarged pulse as the base and gain $p$, with the depth restriction imposed at the output. Both kernels before and after replacement individually obey $N+TN_\perp=O(LT\sqrt{M_L})$ by [COLUMNS §4](COLUMNS.md). The longitudinal and displacement $L^2$ norm of the constant-aperture value is bounded by $N_\perp$ for the enlarged pulse. Apply the weighted projected estimate of EVEN91 §3, placing an erroneous end in $N$ and the other in $N_\perp$ using Cauchy–Schwarz for products. This costs $O(h/X)$ for the denominator and (3), including $J$. Now replace $p(q_\perp/T)^2$ by $p(\zeta)^2$. Their difference is $O((M+h)/X)$, costing $O(X^{-1/2})$ by the same bound. In this last step integrate over $\zeta$ on the source aperture and over the two longitudinal kernels using the preceding norms. There is no transverse constraint on the central sum left.

The resulting positive base measure factors into the transverse law $\nu$ and a longitudinal and increment part of mass $1+O(X^{-1/2})$. The latter depends on the steps only through the homogeneous product and their total time and axial displacement. End displacements are held fixed. Hence the $C_i$ have zero permutation mean and the $Y_i$ have zero transverse reflection mean. This kills the $JZ$ integral exactly.

### Compute the second moments without a rate in a local limit theorem

Under this remaining integral use permutation of all steps and independent component reflections in the transverse plane. Write $\widehat\Sigma$ for the empirical covariance of the two longitudinal coordinates with divisor $n$ and $Q_j=n^{-1}\sum_k U_{k,j}^2$ for each transverse component $j$. The averaged products are
$$
 \mathbb E_* C_i C_k^\top=\frac{n^2}{n-1}\widehat\Sigma(\min(a_i,a_k)-a_i a_k),
 \qquad \mathbb E_*Y_{i,j}Y_{k,j}=nQ_j\min(a_i,a_k).
$$
All remaining mixed components with a transverse index vanish. The first identity follows by counting ordered pairs of indices sampled without replacement. The second uses reflections to leave only matching step indices.

Inside this normalised integral, replacing $n/X$ by $\gamma$, $\widehat\Sigma$ by $\omega I_2$ and $Q_j$ by $\omega=1/(2\lambda_*^2)$ costs $O(X^{-1/2})$ in each fixed positive integer moment norm. For $n/X$ use the projected end constraint $n\mu_L=DX+O(M+h)$ where $\mu_L$ is the step time mean. For empirical first and second moments use the proof of [EVEN91 (3)](EVEN91.md) with sums of centred monomials of degree one or two in place of the partial sum maximum. Split into two lists, bound the $2k$-th centred moment of either list by $C_k n^k$ by independence and the step exponential moments, and supply projected density $C/n$ from the other list. Cauchy–Schwarz against the unweighted projected density restores its time tail. Summing over orders and integrating the ends gives $O(X^{k/2})$ for the absolute $k$-th moment of the unaveraged sum. Products use Hölder. In [CENTRE §2](CENTRE.md) the projected single-step first and second moments differ from their limiting values by $O(X^{-2}+L^{-1})$. This follows from the lost-length estimate in EVEN91 §5 with time-polynomial weights and $\lambda_L-\lambda_*=O(X^{-2})$. The two transverse second moments equal the axial one by rotation.

The Riemann sums for the two continuous, piecewise smooth kernels have error $O(1/n)$. Inserting the products in (3) gives the integrals of EVEN91 (10), using $\gamma^2\omega=D^2/2$, $\int g=0$ and $\int h_\perp=0$. The time bridge contributes $\int g^2/D^2$ before multiplication by $D^2$. This proves the rate in (1). The same proof covers the two scalar Figure 6 variances individually.

## What this buys

For fixed profiles use [the repeated-sample law](SAMPLING105.md) and [design comparison](DESIGN105.md). A ratio of noisy contrasts needs a denominator test. With $n$ proportional to $X^2$ one cannot linearise that ratio as if the denominator were already known. [The short-scale obstruction](LIMIT105.md) explains why this bias order cannot be made uniform over all smooth profiles by fixing their energy alone. A next question is a computable bound for a specified bandwidth or derivative budget.
