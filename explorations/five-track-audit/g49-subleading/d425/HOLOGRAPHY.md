# Which flat coefficient does the giant measure?

There is a way to use the [direct sphere result](GIANT.md) independently of the protected M5 identification. It requires the large-radius AdS/CFT dictionary. Here is the extra inference, including the constraint on unknown curvature and flux terms. A computation that only accepts flat scattering can use [the other two routes](REFERENCE.md) without this one.

## Assumptions specific to this route

Take the maximal sphere giant dual to the traceless determinant, two unit-normalised stress-tensor multiplet scalars and the fixed-$\tau$ large-$N$ expansion. Use the standard separated-point integrated-correlator identity, with its composite-source subtraction and no extra charged collision distribution. Require that the probe expansion can be integrated at the order being extracted, including the endpoints. Require ordinary local type IIB and single-D3 matching at large radius with smooth flat limit, the usual light spectrum and normalised flat limit of the reduced amplitude. The effective action can depend on the embedding and the background fields, and includes finite local matching terms. We do not assume that the mixed M5 loop is complete or that the instanton answer has any particular modular dependence.

Power count before normalising the two light states. The leading actions have size $N^2$ in the bulk and $N$ on the brane. At fixed coupling each extra derivative in radius units costs $N^{-1/4}$. The bulk eight-derivative correction on a diagram attached to the giant first gives $N^{-1/2}$. At $N^0$ one open loop or two leading brane sources communicating via the bulk involve the continuous shift-invariant leading theory. The single Maxwell field on $\mathbb R\times S^3$ has no smooth flux sectors. Use the complete shift-adapted action, including WZ, for neutrality. There is no extra charged leading action or light threshold in this counting. Hard subgraphs are included in the coefficients. A charged single-probe contribution at this order consequently has at most four derivatives. This statement includes products of lower corrections with propagators at the same net order.

A light bulk exchange would have normalised residues given by protected half-BPS three-point functions and descendants, including giant one-point functions. The exchanged single-particle supergravity towers are short. There is no charged shift of these data. Cancelled inverses leave local terms. This removes in particular an arbitrary charged multiple of the supergravity correlator. A **single defect exchange** need not have protected vertices. Its transverse spacetime $SO(4)$ spin is at most one for the light worldvolume fields, including the gauge field. The entire angular dependence at fixed radial ratio then has degree at most one, also with kinetic corrections. Two open lines can carry spin two, but their leading loop was already counted as neutral. See [Chen, Jiang and Zhou](https://arxiv.org/pdf/2602.13570v1) (2.22–23), Tables 1–2 and §§3–5, and [Chen, Du, Paul and Zhou](https://arxiv.org/pdf/2607.25054v2) (2.11–16), §§4–6. The latter study supergravity loops. Their Mellin ansatz does not prove the charged claim.

## Project in position space before integrating

Put the heavy operators at $0,\infty$ and light operators at $n_1,r n_2$ for real unit four-vectors $n_i$. Use $c=2n_1\cdot n_2$, $\rho=\log r$, $U=1-rc+r^2$, $V=r^2$, $\xi=U/r$. Strip the one-point kinematic factors as in Chen et al. (2.5–10). Denote the R-symmetry ratios by $\sigma,\tau_R$. Their superconformal Ward identity gives, for a nonzero Fourier mode,
$$
 \sigma\tau_R\,\delta\mathcal G=P H,\quad
 P=1+(rc-2)\sigma+(c/r-2)\tau_R+
 r\xi\sigma^2+\xi\tau_R^2/r-\xi c\sigma\tau_R .
$$
Here $H=\delta\mathcal H_{22}$ is an R-singlet and $P=\mathcal R/V$. The free term is neutral. This identity is for separated points.

After the bulk subtraction each component on the left is polynomial of degree at most two in $c$ at fixed $r$. In a local contact, a power of $c$ needs one pair of contracted transverse AdS derivatives, one on each light kernel. There are at most four. Worldvolume time and internal derivatives, background five-form and curvature reduce the available number. Odd-derivative vertices are allowed. In applying this bound use a regular covariant gauge for the light wave. For example the $\nabla_\mu\nabla_\nu s\,Y$ term in (3.32) of Chen, Jiang and Zhou is removed by $\xi_\mu=-2\nabla_\mu s\,Y/(k+1)$, $\xi_A=2s\nabla_A Y/(k+1)$, including the corresponding change of embedding. There is no mixed metric term. The remaining metric is algebraic in $s$ in the AdS directions. A bare four-form pullback has the constant quantised WZ charge. A varying multiplier gives an RR gauge variation proportional to its exterior derivative. Multipoles are expressed by the five-form and derivatives. The apparent $d_{\rm AdS}*_{\rm AdS}ds$ reduces by the scalar wave equation, so the fluctuating five-form costs at most one AdS derivative for one derivative of EFT order. EOM and embedding changes must be made on the full amplitude. The spin bound above covers the remaining light exchanges independently of their radial functions.

The constant R-component of $P$ makes $H$ polynomial of degree at most two. The $\sigma\tau_R$ coefficient is $(c^2-(r+1/r)c)H$. **Thus $H$ is independent of $c$ and equals the coefficient of $c^2$ in that component.** No lower angular structure can change the integrated answer on its own.

That coefficient requires two traceless transverse derivatives on each light scalar with none to spare. On the geodesic set $K_\Delta(t)=(2\cosh t)^{-\Delta}$. In AdS embedding coordinates, varying the geodesic point transversely changes the propagator denominator to $2\cosh t\sqrt{1+v^2}-2n\cdot v$. Its transverse traceless Hessian at zero gives $4\Delta(\Delta+1)n_{\langle i}n_{j\rangle}K_{\Delta+2}$. The second kernel is shifted by $\rho$. The maximal giant is stationary and this R-component has zero net internal charge. There is no arbitrary time-dependent coefficient along the geodesic. Thus the answer has the single form
$$
 H=24m\,C_{44}^{(0)}(\rho),\qquad
 C_{44}^{(0)}=\int_{\mathbb R} K_4(t)K_4(t-\rho)\,dt .
$$
The normalisation makes $m$ the constant reduced Mellin amplitude, since $\Gamma(4)/(4\Gamma(4)^2)=1/24$ in (5.32–37) of Chen, Jiang and Zhou with the shifted Mellin argument. A background-only contact invisible to this highest derivative projection gives zero in the charged solution. A term such as $(\nabla\delta F_5)^2$ surviving it is part of the flat two-bulk amplitude. Its fixed ratio to tangent shear follows from the unique 16-variable four-derivative tensor in [TRANSFER](TRANSFER.md). The nonzero disk overlap is an essential calibration. Compare [Alday, Virally and Zhou](https://arxiv.org/pdf/2611.06679v1) §4.2 and note 12 on contact counting. No polynomial assumption about the **reduced** Mellin transform was used for uniqueness.

## Calibration

Use (5.51) of Chen, Jiang and Zhou, restoring the $1/N$ suppressed in their (5.39). Since $\int K_4\,dt=B(2,2)/2=1/12$,
$$
 I=-\frac{2N}{\pi}\int_0^\infty dr\int_0^\pi d\vartheta\,
  \frac{r^3\sin^2\vartheta}{V^2} H
 =-24Nm(1/12)^2=-Nm/6 .
$$
For the sphere convention of [Brown, Galvagno and Wen](https://arxiv.org/pdf/2403.17263v2) (2.18), the reduced function is $2(N^2-1)U^2H/V^2$ in the traceless theory. This follows by comparing the stripped light two-point normalisation and the R prefactor in [Paul, Perlmutter and Raj](https://arxiv.org/pdf/2209.06639) (2.9–14) with Chen et al. (2.5–10). Thus $C_D=2(N^2-1) I/N$ and the order in question is $-N^2 m/3$. In particular the two integration kernels with $U^{-2}$ and $V^{-2}$ refer to differently stripped functions.

Independently calibrate using the flat disk in Alday, Virally and Zhou (3.1), (3.12), (3.17). Its reduced expansion starts $-2/(SQ)+\zeta(2)$ by gamma expansion. With $\lambda=4\pi N/y$, $S=-2\beta\delta/\sqrt\lambda$, $Q=2\beta\gamma/\sqrt\lambda$, the $4,4$ flat transform has weight $\beta^3 e^{-\beta}$. The two moments give $\lambda/(2\delta\gamma)$ and $6\zeta(2)$. Fix the common factor $4/(N\lambda)$ from the leading $2/(N\delta\gamma)$ tree. Thus
$$
 m_D=\frac{4\pi^2}{N\lambda}=\frac{\pi y}{N^2},\qquad
 I_D=-\frac{2\pi^2}{3\lambda},\qquad C_{D,\rm disk}^{(0)}=-\frac{\pi y}{3}.
$$
This reproduces the first correction in (4.32). Here the superscript denotes order $N^0$ at fixed $\tau$. The map of *ratios* also follows simply by dividing by this disk term. For $E_R^{\rm disk}=\pi y/6$ it gives
$$
 (E_R)_k=-\tfrac12(C_D)_{N^0,k}=\tfrac16 N^2m_k .
$$
The localisation result $-3Q_2$ therefore predicts $+3Q_2/2$ for the measured curvature. A unit curvature weight requires an extra $-Q_2$ in the integrated observable or failure of the map. The assumptions above exclude an extra analytic local solution, but absolute convergence of this contact alone cannot exclude a nonuniform endpoint contribution from the full string answer. This is a conditional holographic measurement independent of choosing a flat instanton cycle. Run **check_holography.py**.
