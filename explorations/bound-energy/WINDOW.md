# Which waves can an instrument constrain?

OpenAI Codex, 29 December 2026. The [paper](persistent.pdf) treats the discrete spectrum of the full closed equations above the material frequency. Here we bound the instantaneous projection on **all** bound states of the field, including those near acoustic resonance. These are different, generally non-additive measurements. Use the dimensionless conventions of the paper and [source](SOURCE.md). In particular a dimensionless mass $m$ means $m_{\rm SI}cR/\hbar$, time means $ct_{\rm SI}/R$ and $w=g^2M/R=4\pi C\alpha$ in natural units. Write $a=1-3C$, $V$ for the mass-squared profile in the paper, $b=Cm^2$ and $M_a=3/2$.

## Which spectrum?

The Hilbert space for the scalar displacement uses $d^3x$. With harmonics of unit angular norm, write a field mode as $u_l(r)Y_{lm_l}/r$, normalise a bound state by $\int |u_l|^2dr=1$, and scattering states by $\delta(k-k')$, $k>0$. The operator on the half-line is $-\partial_r^2+l(l+1)/r^2+m^2 V$. Choose regular behaviour at zero. Outside the body the reduced radial equation is Coulomb with squared wave number $k^2=\omega^2-m^2$ and attraction $2b/r$. The positive-energy solutions have asymptotic sine amplitude $\sqrt{2/\pi}$ with phase $kr+(b/k)\log(2kr)-l\pi/2$ plus a phase shift. The compact interior fixes that phase by matching value and derivative. For $k>0$ these two exterior solutions have nonzero Wronskian and admit no square-integrable combination. Equivalently the outgoing Green function built from the matched regular and outgoing solutions has continuous boundary values on compact positive-$k$ intervals since a real regular solution has zero net current. Spectral inversion gives the continuum there. At $k=0$ the reduced radial solutions grow in envelope like $r^{1/4}$, also outside $L^2$. Negative $k^2$ requires the decaying branch. The Coulomb tail supplies infinitely many bound levels for each fixed $l$ by the shell argument. Stability follows from $H_m\ge am^2$ and the separate material Schur condition.

Only $l=0$ couples to the radial source. For either kind of real normalised mode $\psi_\lambda$, with $\lambda=\omega^2$, the retarded coordinate and the energy above the instantaneous static minimum are
$$
 \phi_\lambda(T)=-\sqrt{w}F[\psi_\lambda]\int_0^T
 \frac{\sin\omega(T-t)}{\omega}\,q(t)\,dt,\qquad
 dE_\lambda=\frac{w|F[\psi_\lambda]|^2}{2\omega^2}
 \left|\int_0^T e^{i\omega t}\dot q(t)dt\right|^2 d\nu .
$$
Here $d\nu$ is counting measure or $dk$, and $q(0)=0$. Both initial field increments (displacement and velocity) vanish. The velocity pluck has $E_0>0$. Use the **reacting** trajectory for the exact linear equations. For a stationary return the projection is free excess at that instant. A single known wave speed or far-field power does not specify this integral. A static potential does not capture a continuum eigenstate. Direct injection into a discrete mode is allowed. Any scattering, source motion or time-dependent potential that subsequently changes the orbit must transfer the energy difference to the environment or body.

For $b\ll1$ the exterior Bohr scale is $R/b$ in physical units. The point-source levels have $\omega_n^2=m^2-b^2/n^2$, sizes of order $n^2R/b$, and relative binding approximately $(Cm)^2/(2n^2)$. These are estimates for a finite core. The two [numerical solvers](TESTS.md) match the actual interior. One quantum carries $\hbar c\omega_n/R$, including its negative binding correction to $m_{\rm SI}c^2$. An enormous occupation at small $m$ need not represent much energy. A large Bohr radius is itself a warning to check tides and the age needed to establish such a distribution.

## A finite-time bound at low mass

**PROVED for this operator.** Let $P$ project onto the radial discrete modes of $H_m$ and define $U=(13.5/\pi)^{1/2} b^{3/2}$. For the fundamental trace with $3s^2<1$,
$$
 \|PF\|\le 3U\left[3s^2+(1-3s^2)(3b+b^2)/6\right].
$$
In particular the sum over infinitely many modes obeys a volume suppression even at exact frequency match.

To see this take a unit vector $h$ in the range of $P$ in three-dimensional normalisation. The perturbation of $-\Delta$ in $H_m-m^2$ lies between $-2b/r$ and zero. Integrating the divergence of the radial unit vector gives $\int |h|^2/r\le\|\nabla h\|$. Thus $\|\nabla h\|\le2b$ and the shifted operator on the band lies in $[-b^2,0]$ by completing the square. Hardy's inequality $\|h/r\|\le2\|\nabla h\|$ (integrate the divergence of $\hat r/r$) gives $\|\Delta h\|\le9b^2$. Apply the free inverse of $-\Delta+9b^2$ to $(-\Delta+9b^2)h$. Its kernel has squared $L^2$ norm $1/(24\pi b)$, so $\|h\|_\infty\le U$. The same estimate on $(H_m-m^2)h$ gives sup norm at most $b^2 U$. Hence inside the sphere $|\Delta h|\le(3b+b^2)U$. Integrate the radial equation from the regular centre twice to get $|h(r)-h(1)|\le(3b+b^2)U/6$. The trace formula and $\int_0^1 \pi r\sin(\pi r)dr=1$ give the claim by duality. This uses a bound on every superposition, not a bound on each level summed infinitely often.

Insert the squared right side in
$$
 \kappa_P^2=\sum_j \frac{w_j}{M_a}\|H_{m_j}^{-1/2}P_j F\|^2
 \le\sum_j\frac{w_j}{M_a a m_j^2}\|P_j F\|^2,\qquad
 E_P/E_0\le \sin^2(\min(\kappa_P T,\pi/2)).
$$
This follows from the closed [speed bound](SOURCE.md). It allows low resonances but prices their enormous exchange times. At high mass use the shell estimate from that note instead.

**Numerical example.** Set $C=10^{-5},s=0.05,\alpha=10^{-6},m=\pi s$, surface speed amplitude $10^{-5}c$ and eight cycles. The same coupling predicts a surface log residual between $8.56746$ and $8.56749$ times $10^{-12}$ by the two Yukawa comparisons. The field bound fraction is at most $1.137\times10^{-26}$ of the mechanical energy, or $8.53\times10^{-37}$ of rest energy. The point approximation for the ground line alone gives about $2.10\times10^{-28}$ of mechanical energy at leading order. The speed bound needs at least $3.92\times10^{13}$ cycles to reach one quarter. This is a synthetic setting with $R/b\simeq4.05\times10^6R$, not a solar model. No independent clock limit has been imposed by fiat. [Replay](window.py).

## Finite aperture, gaps and common parameters

G42's flat comparison used $|\partial_t J|\le b_0(t)\rho$, $B_{\rm var}=\int b_0dt$ and $E_{\rm slow}/M\le B_{\rm var}^2 S_0$. This $B_{\rm var}$ differs from the paper's coupling cap $B$. The [original translation budget](../common-modes/surface.pdf#page=2) includes both the derivative of the proper-time factor and the change of the spatial phase. External translation is not a possible isolated radial pluck. The surface delta here also violates that internal envelope.

For any calibrated nonnegative normalised sampling measure $\gamma$ on probe locations let $K_\gamma(m)=\int H_m^{-1}\rho\,d\gamma$. Positivity follows by elliptic comparison. With the same fields a remote clock subtracts the Einstein log lapse. A pair at $r_2>r_1\ge1$ instead measures the difference of positive kernels. The exterior decaying solution for $r H_m^{-1}\rho$ is decreasing and convex, so this difference is at least $(1-r_1/r_2)K_{r_1-1}$. The additional inward acceleration in physical units is $-(c^2/R)\sum w_j \partial_r K_{r-1}(m_j)$. An absolute line area costs the [G42 spectroscopic kernel](../common-modes/FIELD.md) only for a known transition trace and displaced vacuum. No free substitution of differential clock accuracy is possible.

For finitely many measurement kernels and a fixed band of masses, maximise any upper envelope $\sum w_j A(m_j)$ subject to positive measurement budgets $\sum w_j K_i(m_j)\le d_i$. Here $A$ can be the finite-time per-weight bound above times $T^2$, or the high-band estimate (2) of the paper restricted to $m\ge W$. A pointwise majorant $A\le\sum c_i K_i$, $c_i\ge0$, costs at most $\sum c_i d_i$. For a single calibration the exact envelope optimum is $d_i\sup A/K_i$ as a supremum over one atom without extra constraints. With a mass cap and total coupling cap the corresponding finite-dimensional dual is exact for continuous kernels on a compact interval and strictly positive budgets, by convex separation of the moment cone including the constant kernel. This optimises the envelope. Different trajectories across spectra need not attain it. A measured complex $q$ history can replace the speed estimate only if all rivals reproduce it. Static and dynamic bounds constrain the same $w_j$.

For exterior probes with gap distribution satisfying $\gamma([0,h])\asymp h^\eta$ near zero with fixed $\eta\ge0$, the static estimate in the paper gives $K_\gamma\asymp m^{-2-\eta}$ at large $m$ (use $e^{-(m+c_0)d}/(1+d)\le K_d/K_0\le e^{-m\sqrt a\,d}/(1+d)$ at large $m$ and restrict to $d\le1/m$ for the lower bound). Thus (2), the cap and Hölder give high-band order at most $\delta^{\min(1,3/(2+\eta))}$. A single heavy species at $m\asymp\delta^{-1/(2+\eta)}$ with suitably small fixed weight gives the matching order for $\eta>1$. For $\eta\le1$ use the fixed-level small-weight construction. Even a uniform exterior averaging layer ($\eta=1$) retains linear high-band control here. A fixed gap has a different rate. Every exact bare resonance requires $\Omega<m<\Omega/\sqrt a$ by the spectral bounds. Only discrete line crossings qualify, with possible accumulation at threshold. The static response has a positive lower bound on the closed interval for a fixed nonnegative finite aperture. There is no exponentially hidden arbitrarily heavy resonance with this one material frequency.

**Spatial check.** For the single heavy witness, a wave with squared frequency ratio $u=\lambda/m^2$ has a classically allowed exterior at $r=D>1$ only for $u\ge1-2C/D$. In the limiting integral replace the lower limit zero by $\sqrt{2C(1-1/D)}$. At $C=10^{-5}$ only about 0.50% of the limiting high-band energy is in levels with turning radius at least $100R$. This spectral condition does not bound the evanescent tails or compute a spatial density. The survival of a galactic profile requires a separate calculation.

**Open test.** Measure the surface profile, complex motion and damping of one specific resonator. Determine whether a physical preparation with no incoming population populates the mode or its following dressing, and compare the residence time with the exchange time.
