# Can an expanding laboratory and a trapped one agree even on waves?

**D75 · 27 December 2026 · A sharp width and a finite-error test**

Yes. There is a stronger ambiguity than the one in [R171](radial.md). Keep the same radial metric and also match the focusing of narrow light beams travelling in **both** directions and the coefficient in the reduced spherical wave equation. Every radial free-fall observer then measures the same tidal accelerations as in the comparison cosmology.

In an expanding FLRW comparison this requires **constant spacetime curvature** on the sampled time interval. In flat slicing with expansion rate $H>0$, a rectangular laboratory with fixed comoving ends can lie strictly inside the future trapped region exactly when its final proper width satisfies

$$
\boxed{D_{\rm final}<2c_{\rm light}/H.}
$$

There is no bound on the duration by itself. A sufficiently small initial laboratory fits for any given finite duration. The weaker experiment of R171 had no such width restriction. The magnetic factor of three in [R185](matter.md) concerns a different metric and matter restriction. None of these statements bounds our Universe's Hubble rate.

## First, an equivalence that is already known

Write a flat cosmological metric as $a^2(\eta)(-d\eta^2+d\mathbf X^2)$ with light speed one. A transition with constant frequency $\nu_*$ ticks $a(\eta)\nu_*\,d\eta$ cycles. In a flat description with time coordinate $\eta$, assign that frequency $a\nu_*$, and assign an atomic length $\ell_*/a$. The number of ticks along the same comoving history and the number of rulers between two labels agree. In the flat description light's coordinate frequency stays fixed. The same light is compared to a faster local oscillator at reception and gives $1+z=a_{\rm rec}/a_{\rm emit}$.

The **period** of the clock shrinks in the flat description. The number of cycles per unit coordinate time increases. All standards, masses, couplings and dynamics must transform consistently. A rescaling of units cannot change a dimensionless observation. Slowing selected clocks alone, leaving rulers or a second species of clock fixed, is a physically different proposal. Relative transition frequencies, radar and angular sizes can test it. See [Catena, Pietroni and Scarabello, §IV](https://arxiv.org/abs/astro-ph/0604492) and [Lombriser, §3.1.2](https://arxiv.org/abs/2306.16868).

Below we keep the same units and compare **distinct spherical geometries**. Agreement on a subset of measurements can then hide real differences.

## Which measurements are fixed?

Set $c_{\rm light}=1$. On a compact rectangle including both final endpoints, with positive width and duration and $a>0$, take the radial metric $g_2=-dT^2+a^2(T)dX^2$ as given, with $H=\dot a/a>0$. This fixes direct radial clock experiments. Write the full metric $g=g_2+R(T,X)^2d\omega^2$ with $R>0$. The FLRW reference uses $R_0=a S_k(X)$ where $S_k''=-k S_k$, $(S_k')^2=1-kS_k^2$, on a patch away from centres. The radial coordinates on the two sides need not have the same polar origin. Put $n=\partial_T$, $s=a^{-1}\partial_X$.

* The actual sphere is future trapped if $R_T<-|R_X|/a$. This says both future radial null rays move to smaller spheres.
* Define $M=\nabla^2_{(2)}R/R$. A round radial pencil has zero optical shear by symmetry. Its Jacobi equation along an affinely parametrised radial light ray with tangent $l$ is $D''=M(l,l)D$. We ask for the local coefficient in each direction, with $l=n\pm s$ at measurement, accessible from a family of direct beams. This is stronger than one source distance.
* For a spherical minimally coupled massless scalar, $\psi=R\phi$ obeys $(\Box_2-\operatorname{tr}_2 M)\psi=0$. We match the **reduced propagation operator**. The physical amplitude $\phi$, the preparation and the boundary conditions need not match.

The two null contractions give the sum of the diagonal components and the off-diagonal component of $M$. The wave term gives the difference. These three data are equivalent to knowing $M$. In an orthonormal radial frame the mixed angular curvature is $R_{aA bB}=-M_{ab}\delta_{AB}$ with the geodesic-deviation sign convention. Thus a freely falling observer moving radially also gets the same transverse tidal accelerations. The radial one already follows from $g_2$.

## Why ordinary evolving cosmologies fail the stronger test

In the reference,
$$
M^0_{nn}=\ddot a/a,\qquad M^0_{ns}=0,\qquad
M^0_{ss}=-(H^2+k/a^2).
$$
Define $W=aR_T-\dot a R$ and $P=R/a$. With exact agreement $W_T=W_X=0$, $P_T=W/a^2$ and
$$
P_{XX}+kP=HW.
$$
The time derivative gives $W(\dot H-k/a^2)=0$. But trapping implies $W<-aHR<0$. Hence $\dot H=k/a^2$. Equivalently $\ddot a/a=H^2+k/a^2$, with the latter constant by differentiation. These are the FLRW constant-curvature conditions. Conversely if $\dot H-k/a^2$ is nonzero somewhere, exact agreement forces $W=0$ throughout the connected rectangle. Then $R=aP(X)$ grows on every clock. This excludes the proposed future trapped laboratory without a field equation or a matter assumption.

### How much error could hide it?

Keep the radial metric exact and let $E_{ij}=R(M_{ij}-M^0_{ij})$. Suppose $|E_{ij}|\le eR$ in the stated orthonormal frame, uniformly. For example, absolute errors at most $d$ in each null contraction and the trace suffice with $e=d$ by the three linear combinations above. Use an interval of coordinate width $L$ and duration $\Delta T$. Every smooth trapped realisation must obey

$$
\left|\int_{T_i}^{T_f}(\dot H-k/a^2)\,dT\right|
\le e\left(\frac1{H_i}+\frac1{H_f}+\Delta T+
\frac2L\int_{T_i}^{T_f}\frac{dT}{aH}\right)
+2 e^2\int_{T_i}^{T_f}\frac{dT}{H^2}.
$$

Indeed $W_T=a E_{nn}$, $W_X=a^2E_{ns}$ and $P_{XX}+kP=HW+aE_{ss}$. Differentiate the last relation, use $P_T=W/a^2$, then divide by $W$. The identity is
$$
\dot H-k/a^2=\partial_X(E_{ns}/W)-\partial_T(aE_{ss}/W)
 +a^2(E_{ns}^2-E_{ss}E_{nn})/W^2-HaE_{nn}/W .
$$
Integrate over the rectangle, use $|W|\ge aHR$ and divide by $L$. No derivative error bound or knowledge of the sphere radius is needed. For $k=0$ the left side is $|H_f-H_i|$. One may use any subinterval to avoid cancellation. For instance $a=T$ on $1\le T\le2$ and $L=1$ in normalised units require $1/2\le 6e+(14/3)e^2$. This is a necessary tolerance, not an optimal estimate for a finite set of noisy signals.

## Sharp reach in the flat de Sitter case

Set $a=e^{HT}$ with constant $H>0$. The exact equations now give
$$
HR=A/a+a\,[B-Ax^2],\qquad x=H(X-X_c),\qquad A=-W/2>0 .
$$
This follows by integrating $P_T=W/a^2$ and $P_{XX}=HW$ and completing the square in $X$. With $Z=a|x|$, positive radius and strict trapping give, respectively,
$$
 Z^2-1 < Ba^2/A < (1-Z)^2.
$$
This requires $Z<1$ at every point. The final width is strictly less than $2/H$. Conversely centre $X_c$ at the midpoint of any narrower rectangle. Take $B=0$ and any positive $A$. Both strict inequalities hold throughout. Equality of widths would put an endpoint outside the allowed open domain.

## Turning this into a black hole and testing what is hidden

A first integral is
$$
|\nabla R|^2+H^2R^2=C=4AB .
$$
The two-dimensional dual of $dR$ is Killing because $\nabla^2 R=-H^2R g_2$. Where $dR$ is timelike use $R$ as a coordinate, taking the orthogonal coordinate along that Killing field. The local lapse in reciprocal coordinates is $f=C-H^2R^2$. The same chart covers the rectangle: at fixed $X$, $R$ decreases strictly, and at fixed $R$ the Killing coordinate increases or decreases strictly with $X$ on the entire trapped component used here. For $C\ge0$ this component has connected constant-radius slices, as also follows by solving the quadratic for $a$ on the branch with $R_T<0$.

Choose $0\le C\le1$. To achieve any such $C$ on a narrower rectangle, put $B=C/(4A)$ and increase $A$ until $\sqrt C\,a_f/(2A)<1-Z_{\max}$. Einstein gravity in units $G=1$ with the vacuum term counted as matter gives
$$
8\pi\rho=3H^2+(1-C)/R^2,\quad p_r=-\rho,\quad 8\pi p_\perp=-3H^2 .
$$
This satisfies the dominant energy condition. At a radius above all sampled radii let $q=1-f-Rf'=1-C+3H^2R^2>1$. Blend $d\log q/d\log R$ smoothly to $-2$ over a short interval where $q>1$, using a flat-ended step. The initial slope lies in $[0,2]$, so $|Rq'|\le2q$ throughout, preserving dominant energy. Thereafter $q$ falls as $R^{-2}$. Integrate $(Rf)'=1-q$ with the matching value. It starts with $Rf<0$, decreases, then increases to infinity, producing one additional simple outer zero and a finite asymptotically flat mass. In the ingoing chart every future causal curve in the sampled band moves to smaller spheres. No such curve can cross the outer zero outwards, while outward radial rays above it escape. Use the black-hole branch relative to this exterior.

For $C=0$ there is no positive-radius inner horizon and the centre is singular. For $C>0$ there is an inner zero at $\sqrt C/H$. No stability of this inner horizon is assumed. The two most useful cases have different interpretations.

* **$C=1$.** The entire sampled geometry has de Sitter curvature, hence even a small four-dimensional laboratory can agree locally. This is a de Sitter core with a choice of contracting symmetry spheres. Whether a given round sphere is trapped depends on which sphere is picked. The local isometry does not force the independently marked angular congruences to coincide. Their initial relative velocities can differ. There is no local experiment that can read off the full future completion.
* **$0\le C<1$.** The angular sectional curvature is $H^2+(1-C)/R^2$. It differs from de Sitter while the other curvature planes in the adapted frame agree. In an orthonormal frame, boost a radial clock sideways with speed $v$. Its transverse stretching acceleration in the remaining angular direction shifts by $-\gamma^2v^2(1-C)/R^2$. A curvature-coupled scalar also probes the difference, since the four-dimensional Ricci scalar is $12H^2+2(1-C)/R^2$. The minimally coupled reduced spherical wave misses it. Measurements of how initially comoving symmetry spheres change size would already differ.

The earlier [wave obstruction](radial.md) fixes a static receiver, an orientation of the radius and a different patch. Here both observers are inside, with a freely chosen radius function and no static centre in the experiment. No contradiction arises.

## Precedent and scope

The core exact compatibility obstruction also follows by combining the radial Killing equations of [Aldrovandi, Cuzinatto and Medeiros, equations (5), (6), (12) and (16)](https://arxiv.org/abs/gr-qc/0509003) with the identity that equal normalised Hessians make $R_0\nabla R-R\nabla R_0$ Killing, as in [He, Petersen and Wylie, Lemma 3.1](https://arxiv.org/abs/1110.2455) on warps and Killing fields. The local identity works in Lorentz signature. Using the radial coordinates of Aldrovandi et al., the Killing time component is $-S_k W$. [Bertola and Gouthier, Lemma 3.1](https://arxiv.org/abs/math/0204335) give the constant-curvature first integral. [Bezerra de Mello, equations (8)–(10)](https://arxiv.org/abs/0905.1615) studies the de Sitter global monopole lapse, and [Conboy and Lake](https://arxiv.org/abs/gr-qc/0504036) match de Sitter to a Schwarzschild region. We ask which radial measurements can agree, for what width, and how much error is needed if $H$ changes in a flat cosmology.

[Checks](equivalence_check.py) verify the identities. This is a local inverse problem with a designed exterior stress. We do not construct a stable collapse, a detector spectrum or a holographic encoding. Can one obtain comparably strong error bounds if the radial metric itself is recovered from noisy clocks?
