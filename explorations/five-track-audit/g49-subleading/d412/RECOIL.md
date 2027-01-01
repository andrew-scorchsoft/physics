# Exact leading transverse recoil and its derivative-order limitation

[SWY v1](https://arxiv.org/html/2602.21281v1) (2.27),(3.3), the leading saturated W⁴, w radial W dW, transverse Gaussian W⁻³ and $2n$ photons W^{2n} give r=√a W radial density
$$p_n(r)=\frac{2r^{2n+2}e^{-r^2}}{\Gamma(n+3/2)}.$$
For a physical transverse plane wave, Gaussian χ integration gives the exact recoil factor $F_n(z)=\int_0^\infty p_n(r)e^{-z/r}dr$, $z=(\sqrt\pi/4)\alpha' k_\perp^2\sqrt{g_B}$ in D390 conventions (nonnegative Euclidean transverse invariant, continue afterwards). Its Mellin transform is $\Gamma(s)\Gamma((2n+3+s)/2)/\Gamma(n+3/2)$. Write $m=2n+3$ odd. Shifting the contour past simple moment poles and the first double pole at $s=-m$ yields
$$F_n(z)=\sum_{j=0}^{m-1}\frac{(-z)^j\Gamma((m-j)/2)}{j!\Gamma(m/2)}
+\frac{z^m(2\log z-2H_m+3\gamma)}{m!\Gamma(m/2)}
+O(z^{m+1}).$$
For n=1,
$$F_1(z)=1-\frac{4z}{3\sqrt\pi}+\frac{z^2}{3}-\frac{2z^3}{9\sqrt\pi}+\frac{z^4}{18}
+\frac{z^5(2\log z-137/30+3\gamma)}{90\sqrt\pi}-\frac{z^6}{270}+\cdots.$$
The first logarithms for n=0,1,2 thus occur only at transverse momentum powers 6,10,14. Independent Simpson and adaptive quadrature verify the coefficients and leading log sign. At very small z high-order numerical remainder subtraction loses precision; do not infer an extra term from this.

D313 RF2 §§2–4 directly calculates the leading physical charge-one mixed amplitude, obtaining local/elementary ratio $\pi g_B Q^2/4=\pi t_E^2$, $Q=\alpha' k_\perp^2$, $t_E=\sqrt{g_B}Q/2$. This fixes the leading local $f_1=\pi$ in LSWY's convention, independently of their soft-background determination of its full modular dependence. In that regular projected leading charge-one product the lower $f_{-1},f_0$ residues are absent (momentum degree/homogeneity and no hard massless pole in the theta-bottom kernel; complete local matching still matters). The abelian three-photon exchange is absent and the tested scalar channel is ruled out by transverse symmetry. One must not multiply the charge-zero ordinary tree term by a charge-one position factor.

Indeed writing the physical bottom-scalar photon component as $\langle12\rangle^2(f_{-1}+t_E f_0+t_E^2f_1+\cdots)$, the recoil would formally shift $f_1$ by $-4\beta f_0/(3\sqrt\pi)+\beta^2 f_{-1}/3$ for $z=\beta t_E$. The leading charge-one result starts at $t_E^2$, so recoil changes higher derivative terms, not its minimal coefficient. This statement is about the actual directly computed leading charge-one row, not an independent proof of global $f_0=0$ throughout an arbitrary dynamical background (LSWY's proof uses the soft identification).

A stronger uniform bound applies to local corrected radial densities: if $\int p_n |f|/r<\infty$, then
$$\left|\int p_n f(r)(e^{-z/r}-1)dr\right|\le z\int p_n|f|/r\,dr.$$
The ordinary local polynomial half-order shapes $r,r^3,1/r$ in D367/D390 meet this criterion for n=0,1,2. Gaussian χ² insertions add $(3-z/r)W^{-1}e^{-z/r}$; the extra z/r factors can be bounded in the same regular integrable class. Thus no nonuniform leak from these recoil factors into the minimal derivative coefficients. Other local density/leg corrections at z=0 or singular nonuniform string regions are distinct; the physical value of $\rho_1$ remains open independently of its published protection argument.