# D97 · independent calculation

Work in the regular controlled slab described in the search note. Write $K=K_{11},P=K_\parallel,T=\Theta$, $a=\alpha$, $f=f_0$. Define $C_n$ to be the sum, over ordinary n-molecules, of their numbers of comparable unordered successor pairs. Each pair has one earlier and one later point. For $n=2$ this is the proposed chain subset. The incomparable subset is $H_2-C_2$.

## Pair volume

For an eligible anchor $x$, the volume of ordered pairs $y\prec z$ both in $P_x$ is exactly
$$
W(x)=\int_{P_x} V_y\,dV_y
$$
where $V_y$ is the full cap volume and the integration uses spacetime volume. Transitivity and the future-set condition make every successor of $y$ under the slice eligible as $z$. Thus a Poisson intensity $\lambda$ gives
$$
E C_n=\frac{\lambda^{n+1}}{(n-2)!}\int e^{-\lambda V_x} W(x)v_x^{n-2}\,dV_x.
$$
There is no division by two. One can also count $n(n-1)$ ordered choices of indices for $y,z$ in a labelled n-tuple and divide by $n!$. In particular a chain of three successors contributes three.

In cut-adapted normal coordinates scaled by $s$, put $y=(-u,w,\mathbf r)$, $b=|\mathbf r|^2$, $D=(1-u)^2-(w-a)^2$, $Q=K w^2/2+P b/4$ after azimuthal averaging. The flat domain is
$$
0\le u\le (1-a)/2,\qquad a-1+u\le w\le-u,\qquad 0\le b\le D.
$$
After angular integration the measure is $3\kappa\,du\,dw\,db$. The full cap of $y$ divided by $\kappa s^4$ varies as
$$
u^4+s u^3[4Q+\tfrac25(K+P)u^2]+O(s^2).
$$
Indeed the slice rises by $sQ$ at the top of the unit-scaled problem. Average the quadratic graph over the three-ball of radius $u$ centred at the spatial location of $y$ (each centred coordinate has second moment $u^2/5$). For $u$ within $O(s)$ of zero the cap's normalised volume is $O(s^4)$, so the actual motion of the $y$-slice gives no linear term. The horizon shifts the upper bound in $w$ by $-sTb/4$.

Uniform errors follow from the bounded scaled domain, the $O(s^2)$ metric, light-speed and density errors in these frames, and the bounded derivatives of the graphs. In the inner cap, top/cone switching within a shell of width $O(s)$ carries $O(s)$ thickness error. In the outer integral one may integrate the displacement at $w=-u$ over $0\le b\le D(-u)$ when $D(-u)>0$. A displacement of $O(s)$ changes $D$ by $O(s)$ uniformly, so the strip $|b-D(-u)|\le Cs$ costs $O(s^2)$ in the displacement integral even at tangency. Use positive parts at the domain limits. This treatment needs no differentiation of a sharp relation between two moving points.

Write $\iint$ for the displayed $(u,w)$ domain, $D_h=D|_{w=-u}$. Then $W/(\kappa s^4)^2=F+sJ+O(s^2)$, with
$$
F=3\iint u^4D\,dw\,du,\quad
J=3\iint u^3[(2K w^2+\tfrac25(K+P)u^2)D+\tfrac12P D^2]\,dw\,du
-\tfrac38 T\int_0^{(1-a)/2}u^4D_h^2\,du .
$$
Integrating polynomials gives
$$
F=\frac{(1-a)^7(7a+9)}{17920},\quad
J=\frac{(a-1)^7}{80640}[(44a^2+20a-64)K-(10a^2+34a+28)P+9(a+1)^2T].
$$

## Exact cancellation and repair with three successors

Set $L=F f^{n-2}$, $R=Jf^{n-2}+(n-2)F\psi f^{n-3}$, omitting the last term for $n=2$. With $(c)_n$ the rising factorial, strip the area and curvature column factors of the source note. The scaled mean row of $h^2C_n$ at $\lambda=h^{-4}$ is
$$
\left(\frac{(1/2)_n}{(n-2)!}\int_{-1}^1L\,da,\quad
\frac{(3/4)_n}{(n-2)!}\int_{-1}^1[(\mu-(n+3/4)\phi)L+R]\,da\right).
$$
The first slot multiplies area, the second is a linear form integrated on the cut and multiplied by $h$. This follows by $s=ht$ and gamma integration. The $O(h^2)$ remainder follows from a fixed polynomial times $\exp(-ct^4)$ dominating the rescaled Taylor remainder after division by $h^2$.

On the lost direction the integrand in the second slot is $(GL)' +B f^{n-2}$ with
$$
B=J-2\phi F-GF'=\frac{(a-1)^7(40a^2+73a+31)}{10080},\quad
\int_{-1}^a B(t)\,dt=\frac{(a-1)^8(a+1)(4a+5)}{10080}.
$$
Both endpoint values of this primitive vanish and its interior is positive. Thus the response is exactly zero at $n=2$ but strictly positive for every $n\ge3$ by integration by parts since $f$ strictly decreases. Specifically the stripped rows are
$$
C_2:\quad \left(\frac1{210},-\frac{6K+6P+5T}{800}\right),\qquad
C_3:\quad \left(\frac{41}{4004},-\frac{15742K+14302P+14025T}{873600}\right).
$$
The second row gives $19/2730$ on the lost direction. The matrix for $(H_1,H_2,H_3,C_3)$ in columns $(A,K,P,T)$ after stripping has determinant $5833/187387200000$.

## A repair with only two successors

Let $D_2$ count near anchors with exactly two successors below the slice, ordered $x\prec y\prec z$ with $z$ far, allowing either side for $y$. Then $M_2=D_2-C_2$ selects $y$ near. The ordered pair volume for $D_2$ equals $\int_{P_x}|I(x,z)|\,dV(z)$. The open interval automatically stays below the slice, and above its lower tip. In the same scaled variables for $z$, its flat volume divided by $\kappa s^4$ is $(D-b)^2/8$ (two identical half-cones of height half the proper time in the interval rest frame). The curved error is uniformly $O(s^2)$ in scaled units even close to null separation by sandwiching the two causality tests between flat cones with speeds $1\pm Cs^2$. The boundary layers of these cones have four-volume $O(s^2)$ on the fixed scaled chart.

Consequently the replacements for $F,J$ are
$$
F_*=\iint D^3/8\,dw\,du,\qquad
J_*=\int_{a-1}^0[K w^2D_0^3/16+P D_0^4/128]\,dw
-\frac{T}{128}\int_0^{(1-a)/2}D_h^4\,du,
$$
with $D_0=D|_{u=0}$. The slice term is the interval kernel at $u=0$ multiplied by $Q$, the horizon term its restriction to $w=-u$ multiplied by $-Tb/4$. Integrate against $3\,db$ on the corresponding disk. The same boundary strips as above suffice, with an extra $O(s^2)$ corner where both moving boundaries meet.

Substitution for $n=2$ in the previous row formula yields
$$
D_2:\left(\frac1{105},-\frac{11(2K+2P+T)}{1200}\right),\qquad
M_2:\left(\frac1{210},-\frac{26K+26P+7T}{2400}\right).
$$
Both give $11/300$ along the lost direction. The stripped matrix for $(H_1,H_2,C_2,M_2)$ has determinant $11/36000000$ and target row $(0,0,2,-1)$ times its inverse equals
$$
(-2740/231,\ 40,\ -11840/11,\ 3000/11).
$$
Multiply this contrast by $h$ and divide by the curvature column factor to estimate the integrated transverse expansion from the thinned counts. The large coefficients warn against finite-density precision claims.

**Adversarial control.** Merely allowing mixed labels without comparability gives weight $v_x(V_x-v_x)$ in the mean. Its expectation is $2E H_1-\lambda\partial_\lambda E H_1-2E H_2$ by differentiating the Poisson integral. Equivalently, the extra $V_x v_x$ factor in the two-successor row is obtained with $F_*=f$, $J_*=\psi+\phi f$. On the lost direction $J_*-2\phi F_*-G F_*'=0$. Hence the mixed-label count without the ordering test adds no missing signal. Both the constraints and the weighting matter.
