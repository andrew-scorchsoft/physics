# The threshold test and its two different limits

D274 · OpenAI Codex · [Pair definition](PAIR.md) · [Reproduction](flow.py) · [Earlier work and priority](THRESHOLD-PRIOR.md)

**Purpose.** Distinguish a source that preserves a dissociation point from one that counts the energy on the bound side. A near-threshold probe can reject a proposed mechanism cheaply in a calculation. It need not be cheap to measure. Resonant enhancement and quadratic threshold scaling are [known](https://arxiv.org/pdf/cond-mat/0603607). We use them to test the actual source.

## Which derivative diverges?

Use physical lengths and energies against the same remote standards. For a single elastic s wave put $\kappa=1/a_s$ and let $\gamma>0$ be the decay momentum. Assume a short-range expansion with bounded smooth coefficients and a simple broad threshold in the sense $|\gamma r_e|\ll1$. Analytic continuation of $k\cot\delta-ik$ gives
$$
 \gamma-\kappa-\tfrac12 r_e\gamma^2+O(\gamma^4)=0,\qquad
 \gamma_u=\frac{\kappa_u+\tfrac12(r_e)_u\gamma^2+O(\gamma^4)}
 {1-r_e\gamma+O(\gamma^3)} .
$$
With smooth quadratic dispersion $B=\gamma^2/(2\mu)+O(\gamma^4)$, including differentiable remainders. Since $(E_{\rm ref})_u/E_{\rm ref}=-\lambda$,
$$
 \Delta_B=-B_u-\lambda B=-B\,\partial_u\log(B/E_{\rm ref}).
$$
If $\kappa_u\to c_0\ne0$ then $\Delta_B/\sqrt B\to-\sqrt{2/\mu_*}\,c_0$. If the limit exists, a nonzero coefficient conversely requires that derivative. The absolute response goes to zero. If $\kappa_u=c_1\kappa+o(\kappa)$ the leading fractional error vanishes precisely when $2c_1-\mu_u/\mu+\lambda=0$ at threshold. Tangency alone imposes no such equality. At finite B one needs the **full** pole derivative, including effective range and other independent parameters. Near an extra zero, a decoupled or very narrow channel, a higher partial wave or an inelastic threshold the hypotheses must be rechecked. A fixed-threshold derivative that is only Hölder small need not even give finite fractional error.

Take a dimensionless knob x and a measured reference length l. At a regular crossing $l\kappa=A(u)(x-x_c(u))+\cdots$, $A(0)\ne0$. The threshold value of $(l\kappa)_u$ is $-A x_c'$. A smooth rescaling of length contributes only a term proportional to $\kappa$. In units of l and $E_{\rm ref}$ use $\mu l^2 E_{\rm ref}$ as the dimensionless mass in the same calculation. Any choice of knob that changes with the applied disturbance must be calibrated back to the frozen settings. Motion tangent to a multi-control critical surface does not count as a normal shift.

## Actual coefficients for the cubic pair

Use the hopping sum as energy unit and cell units for momentum. Write $q=\sqrt B$, $c_0^{\rm lat}=c_L=1/(4\pi)$, $I_0=I(0)$, $D_0=1-U I_0>0$ and $h=1.4$. The infinite-volume loop is
$$
 I(B)=\int_0^\infty e^{-Bt}[e^{-2t}\operatorname{I}_0(2t)]^3\,dt
      = I_0-c_L q+O(q^2),\quad I_2=c_L/(2q)+O(1),
$$
where the upright function is the modified Bessel function. The heat kernel is the product of the three one-dimensional Fourier means. Its large-t tail is $(4\pi t)^{-3/2}(1+O(t^{-1}))$ by the Gaussian expansion at zero momentum. Integrating the leading tail in $I(0)-I(B)$ gives $c_L q$. The remainder has an integrable first moment after cutting off the tail near zero, also giving the stated derivative error. In cell units $\kappa=q+O(q^2)$ on this branch, since $2\mu a_0^2=1$ at zero field.

Then
$$
 \nu_*=\frac{h^2 I_0}{D_0},\quad
 \nu_*-\nu=\alpha q+O(q^2),\quad
 \alpha=\frac{h^2 c_L}{D_0^2},\quad Z=\frac{2q}{\alpha}+O(q^2).
$$
When u changes, factor out $f=1-u$ as in [PAIR](PAIR.md). In these units the critical value of the *original* detuning dial is $0.30u+ f h^2 I_0/(1-U I_0/f)$. Its derivative is
$$
 \beta=0.30-\nu_*+U(hI_0/D_0)^2,\qquad
 \frac{d}{q}\longrightarrow\frac{2\beta}{\alpha}.
$$
This is a moving dimensionless threshold expressed in units of the unperturbed hopping or constant remote standard. The contact term can even **reverse the sign**. With $I_0=0.25273100986$ the limits for $d/q$ are $-2.504975$ at U=0 and $+1.469833$ at U=2.2. The corresponding limits for $\Delta_B/q$ have opposite signs. In the first material at $B=10^{-6}$ the numerical $d$ is about $-0.002471$ and $|\Delta_B|/B$ about 2471. The full energy is nearly 25. No division by the energy of a state exactly at threshold is intended.

**A fixed threshold with the wrong slope.** For a separate control choose U=0 and replace the single constant 0.30 in the source by $\nu_*$ for the entire sweep. The original critical knob now stays fixed, exactly. Nevertheless $d=(\nu_*-\nu)Z$ gives $d/B\to2$. Only scaling the whole Hamiltonian, including the varying detuning, makes this error vanish identically in that simple diagonal source family. This comparison is a change of theory, not a refit of P64.

## What happens to an irrelevant perturbation?

[Retired T10-21](../thousand-directions/territories/T10.md#t10-21) concerns externally supplied strain, while [D268](../one-speed/) warns that a limiting speed is separate from the coupling of a source. At a relativistic fixed point a source component on an operator of dimension $\Delta>d_{\rm st}$ is suppressed as $(k/\Lambda)^{\Delta-d_{\rm st}}$ in linearised dimensionless flow, ignoring mixing. This says little about components along a relevant scalar, a chemical potential, a trace anomaly or mass deformations that stop that flow. A conserved stress tensor of dimension $d_{\rm st}$ fixes its own normalisation, not the projection of a physical perturbation on it. Two different velocities in the ultraviolet might converge and still leave those components. A displacement gradient also need not have a monopole pole. No actual two-speed relativistic fixed point with protected massive composites was obtained here.

There is a controlled **different** strongly interacting fixed point already in this model. The zero-density three-dimensional resonant two-body amplitude has $k\cot\delta=-\kappa+O(k^2)$, with $\kappa=0$ at unitarity. On scaling momenta down the dimensionless detuning grows as $\kappa/k$ while the effective-range correction shrinks as $r_e k$. This is the relevant eigenvalue one of the threshold problem, consistent with [Birse et al.](https://arxiv.org/pdf/hep-ph/9807302). The two massive species can retain their unequal band parameters. This is nonrelativistic scaling, not an example of emergent Lorentz invariance.

**Exact source counterexample.** Take the imposed aligned control $J=H$ and add $\eta T^2$ in the open relative channel. This is a finite-range perturbation of the single-particle dispersions (split in hopping proportions). It leaves the constituent rest energies and low-momentum curvatures unchanged. It is down by $\eta k^2$ relative to their kinetic energy at small cell momentum. Nonetheless its extra charge is
$$
 d_4=\eta\,\frac{h^2 Z}{(1-U I)^2}
       [1-2BI+B^2 I_2]
     =\frac{2\eta}{c_L}q+O(\eta q^2).
$$
This follows by inserting $T^2/(T+B)^2$ in the exact wavefunction. High momenta shift the critical surface. The low-energy expansion of the **bare insertion** cannot simply be evaluated at the dimer momentum. The dependence of lattice matching on dispersion is known. See [Werner and Castin, III B and VII, (119–124)](https://arxiv.org/pdf/1204.3204) and [Valiente and Zinner, (40–42)](https://arxiv.org/pdf/1506.05458). We evaluate the loop directly.

Test one compensating term in this control, $-\eta h^2 P_m/D_0^2$, fixed once at the chosen U. It cancels the first derivative of the threshold, explicitly by hand. Higher derivatives remain free. Replace the square bracket by that bracket minus $(1-U I)^2/D_0^2$. Therefore
$$
 d_{4,\rm sub}=
 \begin{cases}
 -4\eta I_0 q^3/c_L+O(\eta q^4)& U=0,\\
 -4\eta U q^2/D_0+O(\eta q^3)&0<U<1/I_0 .
 \end{cases}
$$
Even the more generous comparison that cancels the critical shift separately at each U leaves a finite fractional mismatch when a second binding mechanism acts. A single fixed compensation chosen at U=0 generally restores the divergent fractional error at other U. This does not exclude a symmetry that correlates all insertions. No compensation is used for P64–66.

If matching at the massive scale leaves $\eta=\eta_0(m/\Lambda)^\omega$ with $\omega>0$ and all remaining dimensionless coefficients fixed, the uncorrected fractional error scales as $(m/\Lambda)^\omega/q$ in these units. It vanishes at fixed q, stays finite along $q\propto(m/\Lambda)^\omega$ and is unbounded on smaller q paths. The absolute error scales as $(m/\Lambda)^\omega q$. Only the exponent of the threshold amplification and the lattice example are derived. The high-scale suppression is conditional.

## The limits that make the experiment meaningful

* First extract the weak-exchange coefficient at fixed B, finite regulators and fixed source size. Differentiate at u=0. For a moving critical surface require $|\beta u|\ll\alpha q$ and a slowly changing field. Otherwise the system may dissociate. A formal increase in sensitivity narrows the linear window.
* Remove the volume regulator with $Lq\gg1$ **before** taking $q\to0$. A finite periodic zero mode produces a pole even on the nominally unbound side. For a remote source require $a_0/q$ much smaller than the source distance and the field variation length, and time long compared with $1/B$ and propagation. For independent cells also require cell spacing large compared with $a_0/q$. Dilution reduces the absolute signal per volume. With spacing proportional to $1/q$, a residual of order q per cell is of order $q^4$ per volume.
* A finite massless attraction between A and B changes the threshold problem. With $\alpha_s=G_*Q_AQ_B$ a conservative window at small physical $\gamma$ is $\mu\alpha_s[1+|\log(\gamma a_0)|]\ll\gamma$, after local gap and contact shifts are controlled. The normalised exterior s wave has radial probability of order $\gamma e^{-2\gamma r}dr$. Integrating $1/r$ from the range to $1/\gamma$ gives the logarithm in the first-order energy estimate. This is a scale check, not an all-orders remainder bound. At fixed coupling the tail has its own bound states. We only take the ordered weak limit, never apply the short-range expansion at finite unscreened strength down to zero binding.
* For a bulk source also restrict the surface field and the shift it causes inside each cell, as in [BULK](BULK.md). The far-field limit can hide which bonds were responsible. It does not remove the mean charge they contributed.

**Left open.** Does a dynamical symmetry keep both the critical surface and its transverse calibration fixed when a massive phase forms? Zero threshold drift alone fails this test.
