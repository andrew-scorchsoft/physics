# Direct two-graviton curvature calibration, no soft background derivative

[Bachas–Bain–Green, hep-th/9903210v2](https://arxiv.org/pdf/hep-th/9903210) §4 (4.5–11) directly calculate the nonzero parity-even two-graviton coupling on the wrapped M5 with eight saturated worldvolume fermion zero modes. The on-shell tensor matches the D3 two-graviton disk (2.6–8). This is a *brane* amplitude, not the bulk R⁴ coefficient. The Poisson-resummed nonzero winding/KK term with area V, y=Im τ, $w,\ell\ne0$, has proper-time integral

$$\int_0^\infty dt\,t^{-3/2}\exp[-\pi y(Vw^2/t+\ell^2t/V)]
=\frac{e^{-2\pi y|w\ell|}}{\sqrt{y V}|w|}.$$

Including its explicit $\sqrt{y/V}$ prefactor gives $e^{-2\pi y|w\ell|}/(V|w|)$. Finite divisor pairing sets Fourier charge k; after torus volume normalization the result is proportional to $\sigma_{-1}(|k|)e^{-2\pi |k|y+2\pi ikx}$, with no algebraic fluctuation (known exactly since 1999). This is $K_{1/2}$, not the $K_1$ of a bulk R⁴ amplitude. The divergent/threshold zero-winding piece is separate. Independent quadrature of the proper-time integral (several y,V,w,l) agrees. The direct D(-1)/D3 leading tensor also appears in [Green–Gutperle hep-th/0002011](https://arxiv.org/pdf/hep-th/0002011) §7 (7.10–13); it fixes the leading tensor identification but is not a calculation of the correction.

To avoid mistaking a vanishing special kinematic projection for a calibration, use tangent traceless shear polarizations $h_{12}$ with bulk parallel momenta $\pm(E,0,0,0)$ and nonzero transverse spacelike momenta of magnitude E, no torus polarization/momentum. Then trace against D is zero and momenta are annihilated by the polarization. BBG tensor (2.6–8) has $q^2=-E^2$, $a_1=2q^2\mathrm{tr}(\epsilon_1\epsilon_2)$, $a_2=0$ and $K=4q^4\mathrm{tr}(\epsilon_1\epsilon_2)\ne0$. All momenta purely tangent null would instead give zero. Match the complete physical curvature combination, not isolated topological Euler or CP-odd anomaly coefficients.

## Modern independent normalization

[Compagnin, Kim, Schachner and Schreyer, 2612.27028](https://arxiv.org/html/2612.27028) (16 Dec 2026), already used extensively in D358 etc., §3.2, (3.57–62), (4.6–7),(4.18), Appendix C provides the same direct brane two-graviton calculation in newer conventions. Their weight-zero function is
$$E_0=\pi y/6-\tfrac12\log y+\sum_{k\ge1}\sigma_{-1}(k)(q^k+\overline q^k),\quad q=e^{2\pi i\tau}.$$
App C fixes the universal prefactor by the tree amplitude, not by fitting instanton fluctuations. The curvature term in the conventions $\mathcal L/(T_{D3}\sqrt{-g_E})$ is
$$-\pi\alpha'^2E_0/8\,[R_{\alpha\beta\gamma\delta}^2-R_{\alpha\beta ab}^2-2(\widehat R_{\alpha\beta}^2-\widehat R_{ab}^2)]$$
up to ambient Ricci and the constant-background Gauss–Bonnet density. The tree coefficient is $-\pi^2\alpha'^2 y/48$, k=1 coefficient $-\pi\alpha'^2q/8$. An allowed $\tau$-independent finite shift of $E_0$ only affects k=0. Frame conversion by a fixed monomial in y multiplies both leading and correction alike, leaving relative half-order zero. An arbitrary charge-dependent finite hard scheme change or a nonlinear physical source-map error is not that frame conversion.

The paper also directly computes charged bulk **D3-local** $RG_3^2$, $(\nabla F_5)G_3^2$ and $G_3^4$ components of the protected four-derivative multiplet. Writing $z=2\pi ky$, $k>0$, $\sigma=\sigma_{-1}(k)$, their charge-positive coefficients at weights 0,1,2 are
$$\sigma q^k,\quad -2z\sigma q^k,\quad 4z(z-1)\sigma q^k.$$
They are independently calculated from the lattice tensor numerator, not merely a differentiation assumption; these expressions also follow from modular raising (3.68). This is a valuable non-scalar physical reference for brane-local bulk couplings. Neither the older gravity loop nor the new computation is an external D3 open-photon amplitude; the new authors explicitly restrict to external bulk states and leave extensions beyond the leading low-energy truncation open. The charged terms do not determine the mixed reference $\rho_1$. 

**Decision:** $\rho_0=0$ is independently supported by a direct non-scalar M-theory amplitude within the standard protected physical identification and common hard subtraction. The parity-even special kinematics are enough to calibrate the projected nonzero $R^2$ amplitude. A formal classification of every local normal-bundle, nonlinear field-redefinition and source-fixed microscopic contribution is not supplied by the dual calculation. No novelty claim.