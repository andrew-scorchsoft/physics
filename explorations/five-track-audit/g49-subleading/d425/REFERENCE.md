# Calibrating the physical lower amplitude

Use $x+iy=\tau$, $g_B=1/y$, $Q_k=e^{2\pi i k\tau}$ for $k>0$. Project charge **after** stripping the common normalised states at each vacuum. There are three possible inputs for the absolute answer below. The [on-shell argument](TRANSFER.md) does not require any of them for equality of ratios.

## Three disk coefficients

* In [SWY v1](https://arxiv.org/pdf/2602.21281v1) (3.16), (5.3) use the dimensionful first line and strip $i(2\pi)^4\delta^4(P_\parallel)$. Define $M^2=\sqrt y/\alpha'$. The four-open coefficient $F$ multiplies $M^{-8}\mathcal K\Sigma$, $\Sigma=s^2+t^2+u^2$. In string variables the three abelian gamma pairs sum to $-\pi^2/2-\pi^4(\alpha')^2\Sigma/48+\cdots$ at $s+t+u=0$. The overall minus sign gives $F_D=2\pi^5 y/3$.
* For one bulk and two opens divide by the elementary scalar and photon amplitude. Define $f_1$ as the coefficient of $t_E^2$ with $t_E=P_\perp^2/(2M^2)$. In [LSWY](https://arxiv.org/pdf/1503.02077v3) (3.4), (3.9–11) expand $\Gamma(1-2z)/\Gamma(1-z)^2=1+\zeta(2)z^2+\cdots$ at $z=\sqrt y\,t_E$. Thus $(f_1)_D=\zeta(2)y$.
* For two gravitons take [CSKS](https://arxiv.org/pdf/2612.27028v1) (4.18) and [BBG](https://arxiv.org/pdf/hep-th/9903210v2) (2.14). In units of tension and volume density the even Lagrangian contains
$$
 -\frac{\pi(\alpha')^2}{8}E_R\,\mathcal C_R,\qquad
 \mathcal C_R=R_T^2-R_{\alpha\beta ab}^2-2(\widehat R_T^2-\widehat R_N^2).
$$
Take opposite tangent momenta $P,-P$ with $P^2\ne0$ and arbitrary compatible normals, and tangent transverse traceless shear. For unit metric variations the four placements of the two momentum indices in the linearised tangent Riemann tensor give $R_{T,1}:R_{T,2}=(P^2)^2 h_1:h_2$. The tangent Ricci tensor is $P^2 h/2$. The mixed normal curl vanishes for this shear and the normal trace contractions vanish by tracelessness. The cross term in $\mathcal C_R$ is therefore $2(1-2/4)(P^2)^2 h_1:h_2$. With $g_E=\eta+2\kappa_{10}h$, $T_3=(2\pi)^{-3}(\alpha')^{-2}$ the amplitude in units of $-i(2\kappa_{10})^2(P^2)^2\epsilon_1:\epsilon_2$ is $E_R/(64\pi^2)$, or $y/(384\pi)$ on the disk. Only this projection is needed. A constant worldvolume Euler term or a term proportional to the full lowest equations of motion cannot change it. Read BBG §5 for the embedding caveats.

The projected disk ratios and the [two transfers](TRANSFER.md) now give
$$
 \frac{F_k}{2\pi^5 y/3}
 =\frac{(f_1)_k}{\zeta(2)y}
 =\frac{(E_R)_k}{\pi y/6}, \qquad k\ne0 .
$$
In particular $F_k=4\pi^4(E_R)_k$ and $(f_1)_k=\pi(E_R)_k$. No superfield normalisation crosses from one experiment to the next without division by its own disk term.

## B1. Use the established protected curvature identification

BBG §3 and (4.11), CSKS (3.22–25), (3.57) and Appendix C give, in the disk convention above and up to a neutral constant,
$$
 E_R=-\tfrac12\log(y|\eta(\tau)|^4)
 =\frac{\pi y}{6}-\tfrac12\log y+
 \sum_{k>0}\sigma_{-1}(k)(Q_k+\bar Q_k).
$$
CSKS (3.66), (3.69) display the full logarithm. Taking that literally in the half-log convention doubles even the disk. The relative charge normalisation can be checked without this notation. After Poisson summation in BBG each nonzero winding and KK pair contributes the integral
$$
 \int_0^\infty t^{-3/2}e^{-\pi y(Vw^2/t+\ell^2t/V)}dt
 =e^{-2\pi y|w\ell|}/(|w|\sqrt{yV}).
$$
The two signs for a fixed positive product with the overall half weight give $\sum_{d\mid k}1/d$ after removing the measure factors. The eta product independently gives the same result. The massless logarithm, scale and volume subtractions have zero charge. Identifying this computation with the complete measured coefficient uses physical protection and duality. Neither a single low-energy M5 loop nor the absence of a charged IR logarithm establishes that identification. A finite common hard shift would survive the transfer.

## B2. Alternatively use the scalar soft equation, with a shorter uniqueness test

Suppose the physical curvature function $f_R$ in its own units obeys LSWY §3.3 (3.16), $\Delta f_R=a f_R+b f_1$, $\Delta=y^2(\partial_x^2+\partial_y^2)$, up to the neutral anomaly. This uses identification of the dynamical double-soft scalar with the background derivative, and the lower factorisation list. Write $c_R,c_1$ for the coefficients of $y$ in the two disk functions in those units. The tree equation gives $a c_R+b c_1=0$.

**Use only the first transfer** $(f_R)_k/c_R=(f_1)_k/c_1$ for $k\ne0$. It makes the right hand side vanish mode by mode for every $y$, even if both constants vanish. Consequently each mode is harmonic. Weak-coupling growth leaves just $A_k e^{-2\pi |k|y}$ multiplying its Fourier phase. This excludes a relative half-power without either modular uniqueness or a separate protection theorem for $f_1$. In particular there is no need to assume that a modular eigenfunction with nonzero eigenvalue has a perturbative term. A cusp form would evade that assumption.

For absolute normalisation assume a smooth modular invariant completion after restoring the neutral logarithm, of at most logarithmic growth beyond the disk slope. Subtract the scaled half-log above. The Laplacian of the difference is invariant and independent of $x$, hence constant by inversion (at fixed $y$ the transformed height ranges over $(0,1/y]$). If this constant is $c$, the zero mode is $-c\log y+B$, since the slopes agree. Integrating the Laplacian over a truncated fundamental domain cancels paired sides and leaves a cusp flux $-c/Y$ at height $Y$. Taking $Y$ to infinity forces $c=0$. The harmonic difference then has zero Dirichlet integral by the same cancellation and exponential fall-off of nonzero modes. It is constant. Smoothness rules out interior sources.

As a weaker check without the transfer, if $f_1$ is independently harmonic at nonzero charge by LSWY (3.8–11), the curvature ODE admits a homogeneous decaying solution $\sqrt y K_\nu(2\pi|k|y)$, $\nu^2=1/4+a$. For $a\ne0$ a particular solution is $-b(f_1)_k/a$. The Bessel series after the exponential contains only integer inverse powers. For $a=0$ the tree equation sets $b=0$. A possible extra eigenmode in this weaker test cannot generate the half-power either.

## B3. Alternatively use the giant

[GIANT](GIANT.md) and [RECTANGLES](RECTANGLES.md) compute the fixed-charge large-rank integrated observable under the sphere prescription. [HOLOGRAPHY](HOLOGRAPHY.md) gives the additional hypotheses needed to extract $E_R$ and the factor $-1/2$. This route uses neither the scalar soft equation nor the M5 identification. Agreement of the three routes cannot establish any of their unproved inputs.

## Consequence for the microscopic test

Write $c_0,c_1,c_2$ now for the **relative** charge-one half-orders in the curvature, mixed and four-open experiments, respectively. Under the transfer they equal the same $\delta$. If any absolute input above applies then $\delta=0$. In the regular list of [D390](../d390/REVIEW-CONTROLS.md) in the same physical subtraction, $m_j=\Gamma(j+2)/\Gamma(j+3/2)$ gives
$$
 3c_2/m_2=L+6c_1/m_1-3c_0/m_0+I,\qquad
 L+I=3\sqrt\pi\,\delta/16.
$$
This is a necessary test of the complete list. It cannot determine the two summands. See [CAP](CAP.md) for an independent local calculation.
