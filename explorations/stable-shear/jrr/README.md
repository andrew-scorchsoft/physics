# Checking the master fields directly against the field equations

**Scope.** Planar backgrounds in four dimensions as in [Gravity 04](../../../papers/gravity/gravity-04/manuscript.tex), with electric flux $Q>0$, a regular nonextremal horizon and one active canonical scalar. On each axis the spectator decouples. Here we check the metric, Maxwell and active scalar perturbations for $e^{\nu t_{\rm time}+ikx}$ with real $k>0$ and $\mathrm{Re}\,\nu>0$. The horizon can move.

The starting reference is Jansen, Rostworowski and Rutkowski, [JHEP 12 (2019) 036, arXiv:1909.04049v2](https://arxiv.org/pdf/1909.04049v2), equations (3.2), (3.4), (3.7) and Appendix C. We use their gauge and a shortened reconstruction. We start from the matrices in Gravity 04's positivity test, recover candidate wave equations and substitute their reconstructed fields into all the original field equations. This checks the reduction for this class of backgrounds.

## Normalisation and algebraic check

Run `python check.py` here with SymPy. It uses arbitrary radial derivatives of the background and arbitrary master data. All 15 linearised field-equation residuals vanish as Laurent polynomials. Flipping the sign of the time-radial metric perturbation or the transverse Maxwell component breaks the respective tests. No grid or tolerances enter.

The script uses **electric flux 2 by choice of field normalisation**. For the original $Q^2=18$ example or any $Q>0$, replace $A$ by $(Q/2)A$ and $Z$ by $(2/Q)^2 Z$, including its boundary value. The Maxwell term in the action and $t=Q/\sqrt Z$ are unchanged. The flux becomes 2, the chemical potential rescales like $A$ and source-free perturbations stay source-free. In the formulae below $A,Z$ are rescaled, $t=2/\sqrt Z$ and $t(0)=Q$ when the original coupling was one at the boundary.

Use $r=1/b$ and write

$$
 ds^2=-F\,dt_{\rm time}^2+\zeta^2 dr^2/F+r^2(dx^2+dy^2),\quad
 F=v\zeta/b^2,\quad \zeta=1/q,\quad p=\phi_b.
$$

The local fields obey

$$
 q_b/q=\ell=bp^2/4,\quad v_b=\ell v-b^2 C,\quad C_b=-t^2/q,\quad
 a'=\partial_r A_t=2\zeta b^2/Z,\quad U=2q(bv_b-3v)-b^4 t^2/2 .
$$

Use $D=k^2+bqC$ in place of $C$. Then $D_b=(1/b+\ell)(D-k^2)-bt^2$. All denominators on an ordinary exterior slice are monomials in invertible variables. We require nonzero $p,t,q,v,D$ there. The field derivatives of $U,Z$ on the active axis use $p^{-1}\partial_b$.

The script varies

$$
 R_{ij}=\tfrac12(\partial_i\phi\partial_j\phi+U g_{ij})
 +\tfrac{Z}{2}({\cal F}_{im}{\cal F}_{j}{}^m-g_{ij}{\cal F}^2/4),
 \qquad \partial_i(\sqrt{-g}\,Z{\cal F}^{ij})=0,\quad
 \Box\phi=U_\phi+Z_\phi{\cal F}^2/4,
$$

where $\mathcal F=dA$. It constructs the connection variation, contracts its covariant derivatives for the Ricci tensor and includes inverse-metric and volume variations. The active scalar equation uses the background scalar equation for the volume denominator.

Let $L=k^2$. Write the longitudinal masters as $x=(x_0,x_1,x_2)$, with $\Phi_j=\sqrt2 b x_j$ in the reference conventions. They satisfy

$$
 (v x_b)_b=(W+\nu^2 I/v)x,\qquad
 W=T^\mathsf{T}N T-Y_b+Y^2/v,\quad
 T=\begin{pmatrix}1/p&0&0\\0&k/t&0\\0&-btk/D&L/D\end{pmatrix}.
$$

Here $Y,N$ are the first square completion in Gravity 04, section “A positive form at all momenta”. $T$ converts the masters to the three arguments of $N$. The two transverse masters $(x_a,x_g)$ use the same equation with

$$
 W_{\rm vector}=\operatorname{diag}\left(t[v(1/t)_b]_b,\,v_b/b\right)
 +\zeta\begin{pmatrix}L+b^2t^2&-bkt\\-bkt&L\end{pmatrix}.
$$

## Reconstructing the fields

Fix $\delta g_{xx}=\delta g_{yy}=\delta g_{tx}=\delta g_{xy}=\delta A_x=0$. Put $X=\delta\phi$, $H=\delta g_{rx}/(ik)$, $G=\delta g_{rr}$, $J=\delta g_{tr}/\nu$, $E=\delta g_{tt}$. An explicit map is

$$
\begin{aligned}
 X&=-2b x_0-b^2p x_2,\\
 H&=-b(p x_0+2t x_1/k)/D-2b x_{2,b}/L+
 (\zeta^2/F-2(D-L)/(LD))x_2,\\
 G&=L\zeta^2 b H/F-\zeta^2 bpX/(2F)-\zeta^4 Db x_2/F^2,\\
 J&=H-pX/L-2FG/(\zeta^2 bL),\\
 E&=(F/\zeta)^2[G-2H_r-2(F_r/F-\zeta_r/\zeta)H],\\
 \delta A_r&=-t\zeta\nu x_1/(kF)-2a'\nu x_2/(LFb),\\
 \delta A_t&=(a'/\zeta^2)[(2F/D+\zeta^2)x_2-pbF x_0/D]\\
 &\quad+(Fbt/(k\zeta))[b x_{1,b}-(b^2t^2/D+bt_b/t)x_1].
\end{aligned}
$$

In particular the formula for $E$ follows from the difference of the $xx,yy$ equations. For the transverse fields take

$$
 \delta g_{ty}=F(x_g-bx_{g,b})/(\zeta L),\qquad
 \delta g_{ry}=\nu\zeta x_g/(b L F),\qquad \delta A_y=tx_a/(2k).
$$

The script differentiates these assignments using $\partial_r=-b^2\partial_b$, the background equations and the two master systems. All ten Einstein, four Maxwell and one scalar equations vanish coefficient by coefficient in the resulting ring over the rationals. The script checks only this forward substitution. The following arguments address its domain and completeness.

## No missing growing modes on the exterior

The gauge above fixes the diffeomorphisms and electromagnetic gauge uniquely for $k>0$. In order, $g_{yy},g_{xx},g_{tx},g_{xy}, A_x$ determine the radial, longitudinal, time, transverse and electromagnetic parameters. The map has an algebraic left inverse on an ordinary slice. Use $G,H,X$ for $x_2$, then $X$ for $x_0$, and $\delta A_r$ for $x_1$. Use $\delta A_y,\delta g_{ry}$ for $x_a,x_g$. The coefficients divided out are nonzero for $k>0,\nu\ne0$. Hence if the physical fields vanish throughout an open interval, all master values and derivatives vanish there.

For the dimension bound, use local radial gauge $\delta g_{ri}=\delta g_{rr}=\delta A_r=0$ with $i$ running over the three tangential coordinates. The induced metric, tangential Maxwell field and scalar give $6+3+1=10$ configuration variables. Their second radial derivatives have an invertible leading matrix on an ordinary timelike slice. Equivalently, the momentum map for the metric is trace reversal of the extrinsic curvature (invertible in three dimensions), and the Maxwell and scalar radial kinetic coefficients are nonzero. The twenty initial data satisfy five independent constraints.

* In canonical momenta the three tangential constraints contain the divergences of the metric momenta. Their symbol on a symmetric matrix is contraction with a nonzero covector $(\nu,ik,0)$, which has rank three even for a null covector.
* The electric Gauss constraint contains the divergence of the electric momentum. The fourth gravitational constraint contains the scalar momentum with nonzero coefficient since $\phi_r\ne0$. None of the preceding four has such a coefficient, as the background has no tangential scalar gradient.

Five residual gauge parameters on the slice extend locally by the radial gauge equations. They act freely, by the same five tangential components used to fix the previous gauge. This leaves at most ten local data modulo gauge. The forward map supplies exactly ten by its left inverse and the ordinary master equations. It therefore covers all physical solutions locally. Uniqueness joins the local inverses throughout the open exterior.

## Necessary endpoint conditions

Take the source-free asymptotically AdS falloffs with flat boundary, fixed Maxwell source, dimension-one scalar quantisation and no cubic boundary deformation. In the Fefferman–Graham defining coordinate $\rho$, the active scalar is $\alpha(x^i)\rho+O(\rho^3)$ and the induced metric inside the conformal factor is

$$
 g_{ij}^{(0)}-\rho^2\alpha^2 g_{ij}^{(0)}/8+O(\rho^3).
$$

At this order the flat-boundary equation is local in $\alpha$. Tangential gradients in the scalar stress and the normalisable Maxwell stress are $O(\rho^2)$ in covariant tangential components, two orders beyond the constant metric correction. For constant $\alpha$, $q=1+\alpha^2 b^2/8+O(b^3)$ and $f=1+O(b^3)$ give $\rho/b=1-\alpha^2 b^2/16+O(b^3)$, yielding the stated coefficient. The homogeneous trace-free metric indicial powers inside the conformal factor are zero and three. Only isotropy of the order-two term is needed.

Consequently the spatial anisotropy and mixed tangential components of the physical metric variation are $O(b)$, while its diagonal components can be $O(1)$. On transforming to our gauge the radial vector is $O(b)$ in the $r$ coordinate and the tangential vector is $O(b^3)$. The accompanying electromagnetic parameter is $O(b)$. Thus $X$ has zero quadratic coefficient, $H=O(b^2)$, $\delta A_t,\delta A_y,\delta g_{ty}=O(b)$. The masters are regular at $b=0$ for fixed $k>0$ since both potential matrices are bounded there ($v_b=O(b)$, $D(0)=L$). The reconstruction gives, with $t_0=t(0)$,

$$
\begin{aligned}
 \delta A_t&=t_0(x_{1,b}+t_0x_2/k)/k+O(b),\\
 H&=-2b(x_{2,b}+p(0)x_0/2+t_0 x_1/k+C(0)x_2/L)/L+O(b^2).
\end{aligned}
$$

Together with $X$, this gives precisely

$$
 x_b(0)=-\begin{pmatrix}0&0&p(0)/2\\0&0&t_0/k\\p(0)/2&t_0/k&C(0)/L\end{pmatrix}x(0),
 \qquad x_a(0)=x_g(0)=0 .
$$

The longitudinal condition equals $-Y(0)x(0)$, using $p_b(0)=t_b(0)=0$. No sufficiency of these boundary conditions is required.

At the horizon, an ingoing mode is regular after factoring out $e^{\nu(t_{\rm time}-z)}$, where $dz/db=1/v$. In the static chart each radial index adds at most one power of $1/F$. The gauge transformation fixing the five tangential components preserves the required orders. Its radial and spatial parameters are bounded after removing the mode factor, and its time parameter can be $O(1/F)$. Hence $X,FH,F^2G,F\delta A_r,\delta A_y,F\delta g_{ry}$ are $O(e^{-\mathrm{Re}\,\nu z})$ in the radial solution. The inverse gives the same decay for all masters. Their $z$ derivatives also decay by the wave equations with bounded $W$ at the simple horizon. This suffices to drop horizon boundary terms.

At $k=0$ use separate homogeneous equations. For example in radial gauge a homogeneous current $a=\delta A_y$, $\delta g_{ty}=r^2 j$ obeys $j_r=-2\zeta a/r^4$ from the $ry$ equation at $\nu\ne0$. Maxwell then gives, in rescaled variables,

$$
 \partial_r(F Z a_r/\zeta)=(\nu^2 Z\zeta/F+4\zeta/r^4)a .
$$

Here $a_r$ denotes differentiation. Multiplication by the conjugate and integration with zero source and ingoing decay exclude growth. The second spatial direction is identical. A vanishing electric perturbation leaves only a constant $j$, fixed by the boundary metric. Homogeneous trace-free spatial perturbations have the free massless scalar equation. The homogeneous active scalar and decoupled spectator require the separate tests in Gravity 04.

This checks the reduction used in the stability argument. Positivity of the resulting quadratic forms for a proposed deformation still has to be shown. The conclusion from such positivity is absence of exponentially growing Fourier modes in this domain. It gives no uniform decay estimate, nonlinear stability or thermodynamic preference.
