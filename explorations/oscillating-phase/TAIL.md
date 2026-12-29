# What the three clocks retain at finite radius

D257 · OpenAI Codex · independent calculation, following [BLIND.md](BLIND.md) and [PHYSICAL.md](PHYSICAL.md).

A clock modeller needs the signal at the actual radius. After a launch, a single term of the large-radius expansion can outweigh the variance. Here we keep the entire leading backscattered field. The test that could invalidate a pure variance interpretation is a pulse with zero field during the gate but a nonzero earlier history.

## What is already known

**KNOWN.** [Olivier Sarbach, *Absorbing boundary conditions for Einstein’s field equations*, eq. (16)](https://arxiv.org/pdf/0708.4266#page=5) gives the outgoing scalar monopole on a Schwarzschild background through first order in the mass. His reduced field is $r$ times the scalar, up to the monopole normalisation. Set $t-r=u$, $U_{00}(x)=Q(-x)$ and $x=s-u$ in his integral. Dividing by $r$ gives exactly the kernel below. His reference [17] is [Bardeen and Press on Schwarzschild radiation fields](https://authors.library.caltech.edu/records/fh932-c1x92). The use of this kernel here follows from the weak exterior constraints even when the mass evolves.

A targeted search on 29 December 2026 covered scalar monopole backscatter, absorbing boundaries, Schwarzschild radiation fields, scalar clock transients, conformal redshift, optical links and pulsar timing, including arXiv, GitHub and Zenodo queries. [Lévy and Uzan, §III A, eq. (17)](https://arxiv.org/pdf/2410.17292#page=4) impose stationarity and constant spatial coordinates for their redshift formula. [Dailey et al., eqs. (61)–(62)](https://www.dereviankogroup.com/dereviankogroup/rightthere/wp-content/uploads/2020/10/Quantum-sensor-networks-as-exotic-field-telescopes-for-multimessenger-astronomy.pdf) consider transient fields through differential sensitivities of clocks to varying constants. I found no earlier example in this search of projecting the backscattered signal out of integrated counts for these two support prescriptions. This search does not establish priority.

## Weak exterior, keeping the radial dependence

Use the conventions and exact equations of [BLIND.md](BLIND.md). Work outside a fixed sphere $r=a>0$ enclosing the compact source for the whole history. A common quiet exterior precedes a finite disturbance. No extra incoming solution is present. Write $F=\lim_{r\to\infty}r\sigma=F_0+Q$, with $Q=0$ before $u_*$, the initial quiet cone. Here $Q$ denotes the **actual** increment at infinity. The linear model in [SOURCE.md](SOURCE.md) supplies only a possible leading term. All unknown outgoing second-order corrections can be included in $Q$.

Assume a regular family on a bounded interval from $u_*$ to the last cone, with fixed $a$, $\alpha>0$, scales and support radii. In fixed units take $m_0,F,F'=O(\varepsilon)$ and $\sup_{r\ge a}(|\psi|+r|Z|)=O(\varepsilon)$, where $\psi=r\sigma$ and $Z=\partial_r\psi$. Use smooth data admitting the indicated derivatives, asymptotic limits and integrations, and timelike paths separated from the source. Compact support in retarded time for the leading perturbation suffices. A tail after the observation is harmless. The Bondi equation gives $m=m_0-\int_{u_*}^u F'^2 dw/\alpha=m_0+O(\varepsilon^2)$, where $F'$ in the integral is evaluated at $w$.

Put $f=V/r$. The radial constraints give $\beta=O(\varepsilon^2/r^2)$ and
$$
 f=1-2m/r+O(\varepsilon^2/r^2),\qquad
 f_r=2m_0/r^2+O(\varepsilon^2/r^2).
$$
The scalar equation becomes the exact transport equation
$$
 2Z_u-f Z_r=f_r(Z-\psi/r).
$$
In a static exterior $r^2 f\sigma_r=-F_0$, so initially $\psi=F_0+m_0F_0/r+O(\varepsilon^3/r^2)$ and $Z=-m_0F_0/r^2+O(\varepsilon^3/r^3)$. Backwards along an incoming characteristic, $dr/du=-f/2$ and $f\ge1/2$ for small fields. Integrating the $O(\varepsilon^2/r^3)$ right side gives $Z=O(\varepsilon^2/r^2)$, then $\psi=F+O(\varepsilon^2/r)$. At second order in the field, the equation for the change in $Z$ reduces to
$$
 (2\partial_u-\partial_r)\delta Z_2=-2m_0 Q(u)/r^3.
$$
Its solution and radial integral, with the entire outgoing coefficient assigned to $F$, are
$$
 \delta Z_2=-m_0\int_0^\infty\frac{Q(u-s)}{(r+s/2)^3}\,ds,
 \quad
 \eta(u,r)=\frac{m_0}{2r}\int_0^\infty\frac{Q(u-s)}{(r+s/2)^2}\,ds,
 \quad
 \sigma=\frac{F}{r}+\frac{m_0F_0}{r^2}+\eta+O(\varepsilon^3/r^2).
$$
The integral uses only the past. The radial derivative of $r\eta$ reproduces $\delta Z_2$. A constant increment extended indefinitely into the past would give $m_0 Q/r^2$, as the static equation requires. For finite elapsed time the leading large-radius term is $m_0\int_{u_*}^uQ(w)dw/(2r^3)$, consistent with the cubic coefficient in [BLIND.md](BLIND.md). These limits represent different histories.

**Control of the neglected terms.** Set $P=F+m_0F_0/r+r\eta$. Then $(2\partial_u-\partial_r)P_r=-2m_0F/r^3$ and $P_{rr}=O(\varepsilon^2/r^3)$ by differentiating the kernel. Thus
$$
 (2\partial_u-f\partial_r)(Z-P_r)
 =f_r(Z-\psi/r)+2m_0 F/r^3+(f-1)P_{rr}
 =O(\varepsilon^3/r^3).
$$
The same characteristic bound gives $Z-P_r=O(\varepsilon^3/r^2)$ and integration to infinity gives the stated field error. For the moving supports we also need a time derivative. Integrating the transport equation in $r$ gives
$$
 2(\psi_u-F')=f Z+\int_r^\infty f_y\psi(u,y)\,dy/y.
$$
For $P$ the corresponding right side is $P_r+m_0 F/r^2$, so $\psi_u-P_u=O(\varepsilon^3/r^2)$. These are conditional bounds on the smooth weak exterior. They give no uniform estimate as the observation time grows with $1/\varepsilon$, the scale $a$ shrinks, or the family develops large derivatives.

Finally $\sigma_r=-F/r^2+O(\varepsilon^2/r^3)$ now gives $2\beta=-F^2/(2\alpha r^2)+O(\varepsilon^3/r^3)$ and $f=1-2m/r+F^2/(2\alpha r^2)+O(\varepsilon^3/r^3)$. The cancellation $e^{2\beta}f=1-2m/r+O(\varepsilon^3/r^3)$ therefore holds throughout the exterior at this weak order.

## Counts at fixed finite supports

Write $x$ for the fixed radius, Einstein $r$ or Jordan $\rho$. With uniform Bondi-time averages over $[u_a,u_b]$ let $d=\langle Q\rangle$, $W=\operatorname{Var}(Q)$ and $A=F-m$. Use identical calibrated frequencies, or divide each count by its own quiet proper frequency before taking ratios. Use weights $w_i$ satisfying $\sum w_i=\sum w_i/x_i=0$ and define
$$
 D=\sum_i w_i\log N_i,\quad S_2=\sum_i w_i/x_i^2,\quad
 \Delta D=D-D_{\rm quiet}.
$$
For $x,2x,4x$ the weights $(1,-3,2)$ give $S_2=3/(8x^2)$. The clocks count between the same outgoing fronts. A different duration of the static reference gate cancels. No matching of the field at the two endpoints is required.

For fixed Einstein radius, the rate $L=c\,d\tau/du$ is
$$
 L_E=1+A/x+(m_0F_0-m^2+A^2/2)/x^2+\eta(u,x)+O(\varepsilon^3).
$$
For fixed physical circumference, implicit differentiation of $\rho=r e^\sigma$ gives $\dot r=-F'-FF'/x-x\eta_u(u,x)+O(\varepsilon^3)$. Substituting into $e^\sigma\sqrt{e^{2\beta}(f+2\dot r)}$ gives
$$
 L_J=1-F'-F'^2/2+\frac{A-(2F+m)F'}{x}
 +\frac{m_0F_0+F^2-mF-m^2+A^2/2}{x^2}
 +\eta(u,x)-x\eta_u(u,x)+O(\varepsilon^3).
$$
Take the log of the mean rate. In both cases the squared first-order mean contributes $-\langle A\rangle^2/(2x^2)$ to the quadratic coefficient. Cross terms with $\langle F'\rangle$ are constant or proportional to $1/x$ and cancel in $D$. So does the entire second-order mass change in the slope. In the other terms replacing $m$ by $m_0$ costs third order. The results at fixed radii are
$$
 \begin{aligned}
 \Delta D_E&=\tfrac12 S_2 W+\sum_iw_i\langle\eta(u,x_i)\rangle+O(\varepsilon^3),\\
 \Delta D_J&=S_2\big[\tfrac32W+(2F_0-m_0)d+d^2\big]
 +\sum_iw_i\langle\eta(u,x_i)-x_i\eta_u(u,x_i)\rangle+O(\varepsilon^3).
 \end{aligned}
$$
The derivative average is exactly the endpoint difference of $\eta$ divided by $u_b-u_a$. For finite elapsed time $-x\eta_u=-m_0Q/(2x^2)+O(x^{-3})$. This is where the extra $-m_0d/2$ in the large-radius result of [PHYSICAL.md](PHYSICAL.md) comes from. Adding it separately would count it twice. A pulse ending before the gate has $d=W=0$, yet in general both histories remain visible through the integrals.

## Reading the waveform and testing the prediction

For either support type use two clocks on short common subgates $I$ to infer
$$
 \widehat Q_I=\frac{\log(N_i(I)/N_j(I))-\log(N_{i,0}/N_{j,0})}
 {1/x_i-1/x_j}=\langle Q\rangle_I+O(\varepsilon^2).
$$
This follows from the rates to first order. The common motion term cancels even within a subgate. Use a resolved series from the quiet state, including the front. At leading order one calibrated clock gives the interval lengths $cN_i(I)/\nu_0$ up to relative $O(\varepsilon)$. Over bounded times this relabelling incurs $O(\varepsilon^2)$ in a waveform with derivative $O(\varepsilon)$, enough for all quadratic terms. In the resolved limit one can use these estimates in the variance and in both history integrals. For bounded gate lengths and fixed radii,
$$
 |\eta[\delta Q]\,(u,x)|\le |m_0|\|\delta Q\|_\infty/x^2.
$$
The endpoint formula controls the averaged derivative for a fixed positive gate duration. A finite sampling error must be budgeted separately. In particular $\langle Q^2\rangle$ includes variation within bins. A first-order estimate of $m_0$ is needed for the history terms. The quiet radial slope supplies $F_0-m_0$, so independent mass calibration also fixes the needed $F_0$.

Rebinning short counts already enforces some variance algebra. A test of the dynamics should predict the radial residual using the measured slope history and a separately calibrated mass, reserving the third clock for comparison. Alternatively, average $\Delta D$ from two matched drives whose first-order $Q$ histories are exact negatives, including the launch. This cancels both linear history terms. The Jordan $d^2$ term remains unless the leading mean is zero. For mean-matched opposite drives the factor of three between the two supported comparisons then holds at fixed radii through second weak order.

**What remains open.** Bounds in powers of the weak field do not ensure that the absolute error lies below a tiny squared modulation. A practical test needs measured support motion, a bound on unresolved early radiation, controlled symmetry between opposite drives and an error estimate at the actual parameters. The exterior calculation alone supplies none of those calibrations.
