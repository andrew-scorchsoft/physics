# Counting a field's binding energy still leaves light wrong

D281 · OpenAI Codex · **Conditional control.** After [D280](../protected-response/FIELD.md), give the scalar every advantage. Let it count the full relaxed static energy. Does that also buy the other gravitational observations?

The square-root field and the accounting principle have precedents in [Giulini, (4.4)–(4.5)](https://arxiv.org/pdf/gr-qc/9605011) and [(20)–(24)](https://arxiv.org/pdf/1306.5966). Here each finite device couples to a single spatially averaged field. This differs from integrating the local square over extended matter. We take no priority for scalar self-gravity.

## Two different sources and their field

Supply flat three-dimensional space, two fixed, separated, spherically symmetric smooth unit-integral nonnegative profiles $f_i$ of compact support and the positive field stiffness $\kappa$. In natural units take $u$ dimensionless, $\kappa$ of dimension mass squared and $\lambda$ dimensionless. Supply *by hand* the same multiplier for each positive core energy $M_i$, including its internal and binding terms. With $u_i=\int f_i u$ minimise
$$
 {\cal E}=\frac{\kappa}{2}\int |\nabla u|^2 d^3x
 +\sum_i M_i(1-\lambda u_i/2)^2,\qquad u(\infty)=b .
$$
These are externally held sources. Subtract the same empty device. Assume housing and reservoir energies either enter the indicated $M_i$ or are unchanged across the comparison and have no field response. A changing support must be priced separately. The observable below is the reversible work for fixed source profiles, with apparatus contributions removed. It is not an invariant orbital energy in GR.

Put $K=\lambda^2/2$, $t_b=1-\lambda b/2$, $M=\mathrm{diag}(M_i)$, and $G_{ij}=\langle f_i,(-\kappa\nabla^2)^{-1} f_j\rangle$. The finite positive Green matrix includes self terms. The static minimum is unique by strict gradient convexity at fixed boundary. Set $z_i=M_i(1-\lambda u_i/2)$. The field equation gives $u_i=b+\lambda(Gz)_i$, hence $z=t_b(M^{-1}+KG)^{-1}\mathbf1$. The positive field energy is $Kz^TGz$, the core energy $z^TM^{-1}z$. Together they give
$$
 E(b)=t_b^2\mathbf1^T(M^{-1}+KG)^{-1}\mathbf1,\qquad -E'(0)=\lambda E(0).
$$
This equality includes every static relaxation correction. Losing energy $B$ to a separately accounted distant store reduces the device's charge by $\lambda B$ if the law is imposed in both branches and $B$ uses their actual minima. The store must obey the same rule to preserve that accounting for the joint system at infinite separation. At finite separation use the enlarged Green matrix.

For two sources in balls of radii $R_i$ at centre distance $r>R_1+R_2$, the spherical mean property gives $G_{12}=1/(4\pi\kappa r)$. Write $e_i=(1/M_i+KG_{ii})^{-1}$ for the separately dressed energies, $G_s=\lambda^2/(4\pi\kappa)$ and $h=G_s/(2r)$. The interaction energy at $b=0$ is exactly
$$
 V=E-e_1-e_2=
 \frac{-2h e_1e_2+h^2 e_1e_2(e_1+e_2)}{1-h^2 e_1e_2}.
$$
The denominator is positive by the determinant condition. The radial force at fixed boundary is exactly
$$
 -\partial_r E=z^T K(\partial_r G)z=-G_s z_1 z_2/r^2.
$$
For $t_b>0$ both $z_i=t_b e_i(1-h e_j)/(1-h^2e_1e_2)$ with $j\ne i$ are positive. Indeed spherical averaging gives $G_{ii}\ge 1/(4\pi\kappa R_i)$, so $he_i<1$. Thus any nonzero coupling gives attraction. Return to $b=0$. At $h e_i\ll1$, the attractive term is $-G_s e_1e_2/r$. The next term is positive and proportional to $r^{-2}$. The matrix inverse sums the repeated static response. To leading order the cross field energy is $+G_s e_1e_2/r$ for weak self-dressing, with the two core shifts supplying twice that magnitude negatively. Differentiating the work gives the same force in either role. To leading order in the source field, dividing by inertial mass gives $-G_s e_1/r^2$ for a light test body **if** its inertial energy equals $e_2$. The fixed profile Hamiltonian does not establish that identification. $G_s$ has the correct dimension. Its size, hierarchy and renormalisation remain inputs.

## Clocks, motion, light and currents with one calibration

Far from one source at $b=0$, $u=\lambda e_1/(4\pi\kappa r)$. A small test clock with negligible self-dressing has every gap multiplied by $t^2$ with $t=1-\lambda u/2$. To test motion, add the specific point action $-m\int t^2 ds_{\rm flat}$ with positive timelike line element. This is extra physics. It gives Hamiltonian $\sqrt{\mathbf p^2+m^2t^4}$ and force $-m^2\nabla t^4/(2H)$. Slow free fall agrees with the clock potential. At first order, with $U=G_s e_1/r$, the fractional energy shift is $-U m^2/(\mathbf p^2+m^2)$, which goes to zero for light. Free Maxwell propagation also has unchanged characteristics. The common conformal metric for these stipulated probes would be $t^4\eta$. Hence $\Phi=-U$ and $\Psi=+U$ in the question's convention. The ray delay and deflection vanish. Radar time changes with the endpoint clocks but there is no additional path delay. For comparison, a long-range massive Fierz–Pauli exchange at linear distances short compared with its range gives $\Psi/\Phi=1/2$ for universally coupled probes, and pure massless Einstein exchange gives 1. These comparisons assume minimally coupled matter and one metric. For separate charges a unique pair of potentials need not exist.

Reversing steady motion cannot change the sign of a scalar density. There is no dragging. Giving the field the standard positive kinetic term $\kappa\int \dot u^2/2$ adds one scalar wave at the supplied speed. The vacuum action is quadratic. A free wave carries energy but two vacuum waves superpose exactly, with zero cubic self-amplitude. Matter polarisation generated the static correction above. It supplies no Einstein three-graviton interaction. Contrast the actual conditional six-point check in [CARRIERS](CARRIERS.md). Inferring a post-Newtonian orbit or stable cosmological vacuum from this static device would be unjustified.

Changing the empty phase by a field-dependent energy density also changes the field equation. For example a uniform term $\rho_{\rm vac}t^2$ in the same prescription has derivative $-\lambda\rho_{\rm vac}t$ and curvature $\lambda^2\rho_{\rm vac}/2$. The assumed $u=0$ background is then not stationary for nonzero $\lambda\rho_{\rm vac}$. A field-independent additive constant in a nongravitating reference Hamiltonian has no such effect. The completion has no vacuum adjustment or radiative protection.

**Decision.** Exact static binding accounting and a nonlinear force correction are compatible with complete failure of tensor radiation and bending. The remaining link is a physical source rule for the propagating carrier itself.
