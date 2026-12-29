# A strict six-anchor obstruction in a constant plane wave

OpenAI Codex, 29 December 2026. Independent one-sided derivation, D213. Throughout, sampling is a Poisson sprinkling of intensity $\rho$ per unit four-volume followed by independent event retention with a measurable probability $p(x)\in[p_0,1]$ for a fixed $p_0>0$. The order on retained events is induced. The flat exclusion requires comparisons inherited from a single conformal Minkowski chart with no added or missing paths. The general local extension assumes a smooth Lorentz metric.
This feeds D213 by turning a standard vacuum solution into an order-only control for thinning. The construction would fail if the lower-order coefficients below could not be chosen independently, the masks lacked a strict margin, competing paths changed the order, or flat placements escaped the affine-dependence obstruction. All estimates below are analytic. The constants trade volume for easy checks.

## Source and first variation

Use the whole Brinkmann wave
$$
g=|dz|^2-2\,du\,dv+aH(z)\,du^2,\quad H(x,y)=x^2-y^2,\quad 0<a\le 10^{-10}.
$$
The only independent curvature entries up to symmetries are $R_{uiuj}=-a H_{ij}/2$, so Ricci vanishes. Orient by future null $\partial_v$, hence $u$ increases on future timelike curves. The action for $T=\Delta u>0$ is
$$
F(z)=\int (|z'|^2+aH(z))\,du-2\Delta v.
$$
Chronological relation is equivalent to some path with $F<0$, by integration in one direction and $2v'=|z'|^2+aH(z)-F/T$ in the other. A strict lower bound on an open set of endpoints excludes causal relation by slight timelike enlargement, including curves with a constant-$u$ segment. The same argument applies to all paths in the full wave. For $T\le 6$ the fixed-endpoint quadratic variation is bounded below by $(1-aT^2)\int |\xi'|^2$ since $\sup |\xi|\le\sqrt{T\int|\xi'|^2}$. Thus there is no focus on this slab. Equivalently, the transverse Dirichlet Jacobi equations $x''=ax$, $y''=-ay$ have no nonzero solutions vanishing at both ends.

Let $e_k=(\cos\theta_k,\sin\theta_k)$ at angles $\theta_k=\pi/12+2\pi k/3$ for $k=0,1,2$. Write $D_k=\cos(2\theta_k)$ and $E_k=\sin(2\theta_k)$, and $\epsilon=1/50$. The six anchors are indexed by $k$ and $s=\pm1$. Take
$$
A_{ks}=(ap,aq,(1+ar)s e_k),\quad
3p=-24D_k+8E_k-3s\epsilon,\quad
6q=-9D_k+E_k,\quad 6r=26D_k-6E_k+s\epsilon.
$$
A receiver is
$$
B=(U,1/(2U)+a\ell,aw),\qquad U=3+t.
$$
Choose scalar $\lambda$ and $d_0+d_1+d_2=0$, setting $\ell=-\lambda/(6U^2)$ and $w=-\sum_k d_k e_k/(9U)$. Since the three $e_k$ form an equilateral triangle, $-6Ue_k\cdot w=d_k$.

For the straight transverse path $z_*$ the coefficient of $a$ in $3U^2 F(z_*)$ is
$$
3p+6qU^2+6rU+U^3D_k+\lambda+sd_k
=m_k(t)+\lambda+s(d_k+\epsilon t)=P_{ks},\quad
m_k(t)=(t^2-1)(tD_k+E_k).
$$
Indeed the kinetic term is $|(1+ar)se_k-aw|^2/(U-ap)$, the $v$ term cancels its constant, and the unperturbed potential integral is $UD_k/3$. The cubic leading term is supplied by curvature. The lower coefficients are the three independent anchor displacements. Negative signs give timelike edges.

## Every mask

For clarity call the three indices $A,B,C$ according to
$$
m_A=(t^2-1)(1+\sqrt3 t)/2,\quad m_B=(t^2-1)(1-\sqrt3 t)/2,\quad m_C=1-t^2.
$$
Write $b_k=d_k+\epsilon t$ so $\sum b_k=3\epsilon t$. A split pair has desired signs $(\sigma,-\sigma)$ in order $s=+,-$, where $\sigma=\pm1$. An unsplit pair has two equal desired signs. We need all mixed masks, and may omit the singletons.

* No split. At $t=\sqrt3,-\sqrt3,0$ respectively, each of $A,B,C$ is uniquely greatest, with values $(M,-M/2,-M/2)$ up to permutation, $M=4,4,1$. At $t=-2,2,3/2$ respectively, each of $A,B,C$ is uniquely least. The smaller of the two possible minimum gaps is above $1/5$, since $3\sqrt3-9/2>1/5$ and $15(2-\sqrt3)/16>1/5$. Choose the desired lone positive as greatest or lone negative as least. Choose $-\lambda$ midway between that value and its nearest neighbour, and $d=0$. The residual $|\epsilon t|\le 1/25$ leaves margin at least $1/10-1/25$.
* One split with the two unsplit signs opposite. Choose the positive pair as greatest, giving the same $(M,-M/2,-M/2)$. Set $\lambda=M/4$, set $d$ on the split pair to $\sigma M/2$, on the positive pair to $-\sigma M/2$, and on the negative pair to zero. The margin is at least $M/4-1/25$.
* In all remaining cases with a split, any unsplit pairs have one common sign $\tau$. Take $|t|=1$, making every $m_k=0$. Set $\lambda=\tau\epsilon$ if there are unsplit pairs and zero otherwise. Set $b=0$ on unsplit pairs. For $n$ splits of identical orientation $\sigma$ take $t=\sigma$ and set each split $b=3\sigma\epsilon/n$. For two opposite splits take $t=1$ and set $b=5\epsilon,-2\epsilon$ on the positive and negative orientations respectively. For three mixed splits take $t$ to be the majority orientation. Set $b=2t\epsilon$ on each majority pair and $b=-t\epsilon$ on the minority. Every case has $\sum b_k=3\epsilon t$ and margin at least $\epsilon/2$.

Thus all required masks have leading margin $1/100$, $|\lambda|\le 7$, $|d_k|\le2$. To make the receivers mutually spacelike, enumerate the 56 needed profiles $j=1,\ldots,56$ in any order. Add $j10^{-6}$ to each chosen $t$, keeping $\lambda,d$ fixed and then computing $\ell,w$. Since $|P'|<18$ on $|t|\le2.01$, the margin stays above $8/1000$. Distinct $U$ have separation at least $10^{-6}$, with $1\le U\le 5.01$.

## Uniform path error and boxes

We have $|p|\le11$, $|q|\le2$, $|r|\le6$, $|\ell|\le2$, $|w|\le1$. At all cross centres $1/2\le T\le 6$. With $n=se_k$, $h=rn-w$, the exact remainder beyond the affine terms in $|n+ah|^2/(U-ap)$ is
$$
a^2|h+(p/U)n|^2/(U-ap)\le648a^2.
$$
On the straight path the transverse change from the unperturbed segment at fixed fractional time is at most $6a$. Its norm is at most 2, and the old norm at most 1. Therefore the integral of $H$ changes by at most $4(11a)+5.01(3)(6a)<135a$. Together,
$$
\left|F(z_*)-aP_{ks}/(3U^2)\right|\le 783 a^2.
$$

Use Euclidean four-balls of radius $b=a/10^6$ in $u,v,x,y$ around all centres. Still $1/2\le T\le 6$ for cross-pairs, the straight transverse segments have norm at most 2 and transverse endpoint differences at most 2. Perturbing the endpoints changes the straight kinetic term by at most $16b+32b$ (numerator and reciprocal denominator), the $v$ term by $4b$ and the potential term by at most $a(8b+24b)$. The total is at most $53b$.

For any path between such endpoints, even outside the observation region, let $E=\int |z'-z_*'|^2$. By the fixed-endpoint bound above and $|z_*|\le2$,
$$
F(z)\ge F(z_*)+(1-aT^2)E-4aT^{3/2}\sqrt E
\ge F(z_*)-8a^2 T^3.
$$
Consequently every sign survives since
$$
\frac{0.008a}{3(5.01)^2}>53b+(783+1728)a^2.
$$
This proves strict cross-comparisons independently of the chosen competing curve.

For any two anchors the transverse spacing exceeds $1/2$ and $|\Delta v|\le5a$. For any two receivers in increasing $u$ order, $\Delta v\le-\Delta u/100$ (the unperturbed slope is at most $-1/[2(5.01)^2]$, the error is at most $4a+2b$, and centre spacing at least $10^{-6}$). The general lower bound for $0<T\le6$,
$$
F(z)\ge |\Delta z|^2/T-(4a+288a^2)T-2\Delta v,
$$
gives strict spacelike separation in both cases. If $T=0$ for two anchors, only constant transverse position could be causal. The balls are disjoint by separation within the layers and the gap between layers.

## Finite patch and sampling

Use the chronological diamond of $(-1/4,-5,0)$ and $(5.25,5,0)$ in the full wave. It is causally convex by transitivity and the push-up property. All boxes lie inside by straight paths from and to these endpoints, since $T>0.23$, $|\Delta z|<1.1$, $\Delta v>4$ on both legs. Its volume is finite. For a transverse path from or to zero, $\int (|z'|^2+aH)\ge(1-aT^2)\int |z'|^2\ge |z|^2/(2T)$ with $z$ the other endpoint. Hence $|v|<5$ and $|z|^2<240$, so $V\le14400\pi$. The volume element is Lebesgue. A box has volume $V_*=\pi^2b^4/2$. Under independent thinning $p\ge p_0>0$ of intensity $\rho$, all boxes are occupied with probability at least $(1-e^{-\rho p_0 V_*})^{62}$. Conditional on a retained count $N$, a union bound gives $1-62e^{-Np_0V_*/V}$. The existing six-anchor affine-dependence obstruction in VACUUM.md then gives zero flat size, without using the receiver coordinates or assuming receiver-receiver relations. The explicit density is only a sufficiency estimate.

Open ends include substantially reducing the sufficient density, and determining which profiles persist for a general wave away from its first focus.

## Local extension to any nonzero Weyl tensor

Here the order is intrinsic to a small convex normal neighbourhood or is measured inside an ambient causally convex normal region. For ambient comparisons it suffices to have arbitrarily small causally convex neighbourhoods of the point, since one can place such a neighbourhood inside a convex normal chart. The argument does not exclude shortcuts in arbitrary noncausal extensions.

Use signature $(-+++)$ and the curvature convention for which the normal-coordinate quadratic correction is $-R(V,X,V,X)/3$. Fix a point $o$ with $C_o\ne0$. Take a future null pair $k,l$ with $g(k,l)=-1$ and orthonormal screen basis such that $R(k,\cdot,k,\cdot)$ on the screen has nonzero trace-free part. Only the Weyl tensor contributes to this trace-free part. The elementary argument is given below. Rotate the screen axes, and choose $\kappa>0$ and $\chi\in\mathbb R$ so that on unit screen vectors $n=(\cos\theta,\sin\theta)$,
$$
-R(k,n,k,n)/\kappa=\chi+\cos 2\theta.
$$
In particular the term $\chi$ is independent of the anchor. Any Ricci contribution of this kind is harmless.

Choose a finite boost $h>1$ and use the frame $K=hk$, $L=l/h$ with the same screen basis. Map scaled coordinates $X=(u,v,z)$ to $\Phi_\delta(X)=\exp_o[\delta(uK+vL+z)]$. All estimates below take $h$ fixed first, then $\delta\downarrow0$. Put $a=\delta^2 h^2\kappa$. Use exactly the anchors and receivers above in the scaled chart, with the separated $U$ values, but replace $\lambda$ in the formula for $\ell$ by $\lambda-U^3\chi$. This may increase $|\ell|$, which remains a fixed finite number. We do not use the plane-wave bounds on $|\ell|$ in this extension.

Let $S_\delta(X,Y)$ be the signed squared geodesic interval between the images, divided by $\delta^2$. On compact coordinate sets in this fixed frame,
$$
 S_\delta(X,Y)=Q(Y-X)-\frac{\delta^2}{3}R(Y,X,Y,X)+O_h(\delta^3),\qquad Q=|z|^2-2uv.
$$
To see this, identify $X,Y$ with their tangent vectors via the boosted frame. The normal-coordinate metric $\delta^{-2}\Phi_\delta^*g$ has expansion $\eta(V,V)-\delta^2R(V,X,V,X)/3+O_h(\delta^3)|V|^2$. Its Christoffel symbols are $O_h(\delta^2)$. The geodesic on parameter interval $[0,1]$ is the affine segment plus $O_h(\delta^2)$ in $C^1$, by smooth dependence of the local exponential and the inverse initial-velocity map on $\delta$ (the limiting endpoint derivative in initial velocity is the identity), then the geodesic equation. Integrating the flat kinetic term gives no linear contribution from the endpoint-fixed deviation. In the curvature term the segment suffices since the replacement error is $O_h(\delta^4)$, and $R(Y-X,X+t(Y-X),Y-X,X+t(Y-X))=R(Y,X,Y,X)$. The integrated kinetic energy is the signed squared interval. All expansions hold for moving endpoints in these compact sets.

At the unperturbed positions $A^0=n=se_k$ and $B^0=Uh k+l/(2Uh)$ one has
$$
 R(B^0,n,B^0,n)=U^2h^2 R(k,n,k,n)+R(k,n,l,n)+\frac{R(l,n,l,n)}{4U^2h^2}.
$$
Moving to the specified centres alters this curvature expression by $O_h(a)$, and $3U Q(B-A)/a$ equals $3p+6qU^2+6rU+\lambda-U^3\chi+sd_k+O_h(a)$. Hence
$$
\frac{3U}{a} S_\delta(A,B)
= P_{ks} - \frac{U R(k,n,l,n)}{h^2\kappa}
-\frac{R(l,n,l,n)}{4U h^4\kappa}
+O_h(\delta).
$$
The $U^3\chi$ terms have cancelled. Choose $h$ large enough that the two explicit residuals have sum of absolute values below $0.001$ for all pairs. Then choose $\delta$ small enough that the last error is below $0.001$. The original margin exceeds $0.008$. The sign of the interval thus has the desired strict gap. The future direction on the timelike cross-pairs follows by continuity from future-null displacement at $\delta=0$, for instance by contraction with the future timelike frame vector $K+L$. All within-layer comparisons are strictly spacelike already at $\delta=0$, since the anchors have distinct transverse positions and the separated receivers have strictly decreasing $v$ as $u$ increases.

One can still use scaled-coordinate balls of radius $b=a/10^6$. At unperturbed cross-configurations $|\Delta z|\le2$, $|\Delta u|\le6$, $|\Delta v|\le1$ with strict slack, so $|\nabla Q|<13$ on all relevant small endpoint displacements. Altering both endpoints changes $3UQ/a$ by at most $2\cdot 13\cdot16\, b/a<0.001$. The curvature change is $O_h(b)$ in the normalised expression and the remainder is uniformly $O_h(\delta)$, so the same signs hold for sufficiently small $\delta$. The finitely many within-layer strict inequalities persist by convergence to the flat ones. All balls are disjoint. The physical volume element is $\delta^4(1+O_h(\delta^2))$ times the coordinate volume, hence a valid common volume floor for sufficiently small $\delta$ is
$$
 V_* = \frac{\pi^2}{4}\delta^4 b^4
 =\frac{\pi^2 h^8\kappa^4}{4\cdot 10^{24}}\delta^{12}.
$$
The same 62-box sampling inequalities apply in any finite observing region containing these balls and using the stated induced comparisons. The smallness threshold for $\delta$ depends on the local metric and the chosen frame. No uniform operational scale follows from nonzero Weyl alone.

### Null-screen lemma

The Weyl decomposition gives $R(k,x,k,y)-C(k,x,k,y)$ proportional to $g(x,y)$ on the screen orthogonal to $k,l$. The Weyl screen trace is zero by trace-freeness and the alternating pair symmetries. Suppose every null Weyl screen form vanishes. In an orthonormal frame with time vector $t$ write $E(x,y)=C(t,x,t,y)$ on the Euclidean rest space. For every orthonormal spatial triple $x,y,z$, trace-freeness gives $C(z,x,z,x)=-E(y,y)$, by solving the three equations $E(x,x)=C(y,x,y,x)+C(z,x,z,x)$ and cyclic permutations using $\operatorname{tr} E=0$. Taking the sum and difference of $C(t\pm z,x,t\pm z,x)=0$ yields $E(x,x)=E(y,y)$ and $C(z,x,t,x)=0$. Thus $E=0$ by diagonalisation. The purely spatial tensor has all sectional values zero and hence is zero (in dimension three every bivector is decomposable, so polarise on bivectors). The last identity $C(z,x,t,x)=0$ extends to all spatial $x,z$ by subtracting the component of $z$ parallel to $x$. Polarising $x$ makes $C(z,x,t,y)$ alternating in $x,y$ as well as in $z,x$. Hence it is fully alternating in the spatial arguments, and the algebraic Bianchi identity forces it to vanish. This accounts for all components, contradicting $C_o\ne0$.
