# A second view of the two disjoint histories

## Checks that could rule this out, set before the derivation

Take the Figure 6 changes of G21 in fixed laboratory coordinates, with a single common smooth cutoff equal to one near the causal hulls of *both* experiments. Keep the G21 cube source and receiver, their separation and their powers of X fixed. Change only the spatial pose of the pair as a rigid body. The following failures would kill a proposed distinction.

1. Test the leading segment law for cancellation by the polynomial degree of the original laboratory quadrupole. A change of transverse coordinates alone gives no evidence of timing.
2. Test the first correction only where its hypotheses hold. In particular, test zero segment average on a whole neighbourhood of the aperture, and the reversal needed to infer a single-sign effect. A nonzero segment average cannot be put into the zero-average formula.
3. Test that a single receiver configuration with the same unknown profile can access any proposed contrast. Merely taking an average of opposite physical signs would require control over the underlying perturbation.
4. Reject any configuration sampling the density change at the endpoints, exploiting the cutoff or changing the lab profile. Check mixed longitudinal and transverse derivatives, since the bridge and free kernels differ. Test the sign of any proposed separation for the bump width in Figure 6 and confirm that the averaging weight does not cancel it.

## Independent derivation

This calculation uses [BULK](BULK.md), [ODD91](ODD91.md) and the general formula [EVEN91, (10)](EVEN91.md). It assumes their estimates and applies to the same centred population covariances in the logarithmic band. The controls are spatial poses, receiver gains and homogeneous comparisons. No reversal of the physical intensity is required.

Write $s=t-2$ and keep the fixed laboratory field $G=4H(s)(z^2-y^2)$ with $H$ smooth, odd and supported strictly in $|s|<3/2$. For any finite set of views use a common smooth spatial cutoff equal to one near the union of the causal hulls. Statements for all separations below are pointwise in each fixed separation. If a single global intensity is desired even for this whole family, smoothly saturate $1+bG/X$ outside $|bG/X|\le1/2$ at positive bounded levels. For each fixed hull this agrees exactly with the assumed intensity for all sufficiently large $X$. In Figure 6, $H=\psi_d'$ with $\psi_d(s)=\varphi(s-d)+\varphi(s+d)$, where $\varphi$ is a fixed even smooth bump of half-width $\delta<d$ and $d+\delta<3/2$.

**The first test fails for every ordinary straight view.** On a segment crossing the full temporal support, $4(z^2-y^2)$ is a polynomial of degree at most two in $s$. The three integrals of $H,sH,s^2H$ are $0,-2\int\varphi,0$, independent of $d$. Therefore every such view has the same leading response for all $d$, including cases with a nonzero common segment average. This argument presumes the cutoff is one on the segments. It does not give a joint law across poses.

## A right angle and a single physical sign

Turn the apparatus about $(t,x,y,z)=(2,2,0,0)$ so its longitudinal direction is the laboratory $y$ axis. At separation $R=4$ the two centres are $(0,2,-2,0)$ and $(4,2,2,0)$. Their sampling laws remain homogeneous. For the optional separation test below put the centres at $(2\mp R/2,2,\mp R/2,0)$, $R\ge4$, using the same field. The old $x$ direction now supplies one transverse coordinate. Put

$$
 L=R+1,\quad D=2\sqrt R,\quad v=(R-1)/L,\quad
 u=v^2,\quad w=1-u=D^2/L^2,\quad \Gamma=L/D,
 \qquad s=L(a-1/2).
$$

Here $L$ refers only to the lab duration. The central segments have $y=vs$. Write $q=z^2$, $[F]=\int_0^1 F\,da$ and $\langle k\rangle=\int k\,d\nu$ in the turned aperture. Define $\psi(s)=\int_{-\infty}^s H(r)\,dr$, $\chi(s)=\int_0^s \psi(r)\,dr$ and $M=\chi(L/2)$. Thus $\psi$ is even and compactly supported in the gap and $\chi$ is odd. The line value $g=4(q-us^2)H$ is odd in $s$, so every segment average vanishes in a neighbourhood of the aperture. Reversal of time and the axial coordinate maps the profile to its negative on the hull. In particular, for the ordinary variance the even part equals either sign's variance exactly. For a cross covariance with the ordinary reading, let $k$ be the other gain. From the two expansion formulas,

$$
 \lim\frac{X}{\sigma_0^2}\big(C_b(1,k)-C_0(1,k)\big)
 =\frac{bR}{2}\langle\nabla k\cdot\nabla J\rangle+
 \frac{b^2\gamma}{16}\langle k E(q)\rangle,
 \qquad \nabla J=8z I\,e_z,\quad I=[sH]/L.
$$

Indeed the omitted term in $J$ is constant on the aperture. In the even bracket (10) the transverse gradient is $8zH e_z$. The axial derivative in the boosted frame is

$$
 l=\Gamma(v\partial_s+\partial_y)G
   =\frac vD g'(a)-\frac{8v}{\Gamma}sH.
$$

The quadratic form with kernel $\min(a,c)-ac$ is the variance of the primitive of $l$ on the unit interval. Since $[g]=[s\psi-\chi]=0$, its centred primitive times $D$ is $v(g-8w(s\psi-\chi))$. The transverse primitive is $8z\psi e_z/L$. Hence

$$
 E(q)=-3[g^2]+u[(g-8w(s\psi-\chi))^2]+64wq[\psi^2].
$$

To expand use $[H(s\psi-\chi)]=[\psi^2]/2$, obtained by integrating by parts. Also
$$
 [s^2H(s\psi-\chi)]=-\tfrac12[s^2\psi^2]+M^2-[\chi^2],
 \qquad 2[s\psi\chi]=M^2-[\chi^2].
$$
These follow by differentiating $\psi^2,\chi^2$ and using $\chi(\pm L/2)=\pm M$. Thus $E(q)=c_0+c_1q+c_2 q^2$ with

$$
\begin{aligned}
 c_2&=-16(3-u)[H^2],\\
 c_1&=32(3-u)u[s^2H^2]+32(2-u)w[\psi^2],\\
 c_0&=-16(3-u)u^2[s^4H^2]\\
 &\quad+64uw\left((1-\tfrac32u)[s^2\psi^2]+(2u-1)M^2+(2-3u)[\chi^2]\right).
\end{aligned}
$$

In particular, after calibration in the original orientation, $I,[H^2],[\psi^2]$ are known at the same $R$. The gain $k=q-\langle q\rangle$ removes $c_0$, and the coefficient of $c_1$ is the strictly positive $\operatorname{Var}_{\nu}(q)$. This gives the second time moment of $H^2$ for **any** such odd profile. For two disjoint-bump pairs with offsets $d_1<d_2$ and common shape, $[s^2 H_2^2]-[s^2 H_1^2]=A(d_2^2-d_1^2)$ with $A=[H_1^2]$. The scaled cross covariance for the farther pair minus the nearer is

$$
 2b^2\gamma(3-u)u\,\operatorname{Var}_{\nu}(q)\,A(d_2^2-d_1^2)>0
$$

for any nonzero shape and nonzero $b$. There is no need to assume an unknown sign can be controlled. Even the scale $b$ drops out of the ratio $[s^2H^2]/[H^2]$ if the calibration and turn have common $b$.

## The ordinary variance suffices for Figure 6

Set $R=4$, $d_1=0.50,d_2=1.11,\delta=0.22$. Let $\Delta$ denote farther minus nearer and $h=d_2^2-d_1^2>0$. Put $P=[\psi^2]$. Translation of the disjoint bumps gives
$$
 \Delta[s^2\psi^2]=Ph,\quad
 \Delta[s^4H^2]\ge A(d_1^2+d_2^2)h,\quad
 \Delta[\chi^2]=-2(d_2-d_1)M^2/L.
$$
For the second inequality the discarded term is six times $h$ times the nonnegative average of the squared local offset weighted by the squared derivative. For the last equality, on the positive half-line the translated rise of $\chi$ has the same shape, while the outer plateau of height $M$ shortens by $d_2-d_1$. Reflect to the negative half. Cauchy–Schwarz from the outer edge to each point of each half bump and integration give $P\le\delta^2 A/2$.

The $q^2$ coefficient is unchanged. Since $u=9/25$, $2-3u>0$ and $0\le q\le1/4$, the whole aperture satisfies
$$
 \frac{\Delta E(q)}{Ah}
 \le -16(3-u)u^2(1.4821)
 +64uw(1-3u/2)\frac{0.22^2}{2}
 +8(3-u)u
 =-0.3461179392.
$$
Thus the farther pair has **lower ordinary variance** in the new view for all sufficiently large $X$ in the band. This bound applies to every even bump of this support size. It compares disjoint profiles through a population variance and gives neither a finite onset nor a one-shot decision.

## A separation selecting the fourth time moment

If the second experiment can also choose $R$, use $R=5+2\sqrt6$, giving $u=2/3$. Recompute the geometric normalisations at that separation. The original three statistics at $R=4$ give the unnormalised integrals $\int sH\,ds=-2M$, $\int H^2\,ds$ and $\int\psi^2\,ds$ by the corresponding powers of 5. At the longer separation divide these same lab integrals by the requisite powers of $L$. The centred gain gives $c_1$, then the ordinary variance gives $c_0$ after subtracting the known $q$ and $q^2$ terms. Both $[s^2\psi^2]$ and $[\chi^2]$ disappear from $c_0$. Specifically,

$$
 c_0=-16(3-u)u^2[s^4H^2]+64uw^2M^2\qquad (u=2/3).
$$

This yields both the second and fourth moments of $H^2$ with the second pose. The same conclusion for their ratios to $[H^2]$ holds with common unknown nonzero $b$ since the calibration gives $bI$, $b^2[H^2]$, $b^2[\psi^2]$. The centres move farther into homogeneous times. This experiment compares population limits, with the actual homogeneous reference for each separation. No assumption of independence across poses is needed.

## Three poses suffice for all centred axial views

Write $A_j=\int_{\mathbb R}s^jH^2\,ds$, $P_0=\int_{\mathbb R}\psi^2\,ds$ and
$$
 K=\int_{\mathbb R}\left(s^2\psi^2+2(\chi^2-M^2)\right)\,ds.
$$
This integrand vanishes outside the gap. The previous expression for the constant term reads
$$
 L(c_0-64uw^2M^2)=-16(3-u)u^2 A_4+32uw(2-3u)K .
$$
At $R=4$ the coefficient of $K$ is nonzero. Thus the original view at $R=4$ and the two turned views at $R=5+2\sqrt6$ and $R=4$ recover the list
$$
 bM,\qquad b^2 A_0,\qquad b^2 P_0,\qquad b^2 A_2,\qquad b^2 A_4,\qquad b^2 K
$$
from the first corrections. Conversely this list predicts all the first corrections at any fixed $R\ge4$ with the common midpoint and the axis parallel to $x,y$ or $z$, using $k=fh$ for a general pair of gains. For the original view use [MOMENTS91](MOMENTS91.md). For the $z$ view exchange the laboratory coordinates $y,z$ and negate $b$. Changing transverse basis within each pose just changes the known weight and the expression of the physical transverse coordinate in that basis. Leading segment averages vanish for this family. Equality of the list is therefore equivalent to equality of this family of first corrections. This does not assert independence of its entries, minimality of the number of poses, or a joint covariance law across poses.

## A residual ambiguity even with these separations

All the turned $y$-axis views with the stated midpoint and all $R\ge4$ can still share the same corrections. Choose a nonzero smooth even compactly supported $\varphi$ of integral zero, for example the second derivative of an even bump of half-width $0.03$. Use $\psi$ as a sum of three symmetric pairs of this shape, at positive offsets $\tfrac12\sqrt j$ with $j$ drawn either from $\{1,5,6\}$ or from $\{2,3,7\}$. Take $H=\psi'$. All twelve individual bump supports are disjoint and inside the gap. The two index sets have equal size, sum 12 and sum of squares 62. The sums of the squared and fourth powers of the offsets therefore coincide. Now $M=0$ and even the primitive $\chi$ is a sum of disjoint translated copies, as each bump has zero integral. All terms in $c_0,c_1,c_2$ and $\nabla J$ agree. These histories give the same original and turned first corrections for every gain pair, at every such separation. The same holds for an axial turn into $z$ by exchange. This is a limitation for those views only.

## Checks and scope

I checked the sign bound by rational arithmetic, giving $-3380058/9765625$. As a separate calculation, I integrated the direct derivative form $l=\Gamma(4vH'(q-us^2)-8vsH)$ using cumulative trapezoids on $10^4$, $2\times10^5$ and $10^6$ intervals and compared the variance of its primitive with the expanded coefficients. For the unnormalised unit-height bump $\varphi(r)=\exp(1-1/(1-(r/0.22)^2))$ inside its support and zero outside, at $z=0,0.123,0.5$ and both offsets, the maximum absolute bracket discrepancy fell from $1.7\times10^{-4}$ to below $1.7\times10^{-8}$. The plotted derivative may have another common amplitude. I also checked the constant term at $R=6$ and $R=5+2\sqrt6$ against direct integration. These are checks on the algebra only. The calculation uses the earlier asymptotics, with no independent specialist review. It leaves open identifiability for general oblique views and the number of realisations required to see the difference at finite parameters.
