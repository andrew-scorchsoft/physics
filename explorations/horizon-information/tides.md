# Same mass change, opposite radial tides

**D70 · An equivalence with a way to break it**

Two smooth incoming scalar signals in the [coupled calculation](collision.md) can give the same limiting increase of mass and the same sideways focusing, yet one stretches a falling laboratory radially and the other squeezes it. Change just the sign of the second pulse. The difference survives even when the initial energy tends to zero across the family.

These statements concern small separation vectors on a freely falling clock, at the end of a specified part of the collision. A finite galaxy or atom is not modelled by such a vector.

## The measured quantities

Use the same units $H=1$ and $b=1/2$ as in the collision proof, and let the initial velocity be $\varepsilon[B(u)+\sigma B(v)]$, with $\sigma=+1$ or $-1$. Take $\varepsilon=c\sqrt{\lambda}$ for any fixed $c>0$. At a fixed $z_*$ in the plateau, let $P=c^2 I(z_*)$ where $I$ is defined by (7)–(9) there. Follow the radial geodesic launched from $t=0$ normal to the initial slice. Start the measurement at the leading-edge meeting and stop after proper time $\lambda z_*$. In each principal direction take an initially unit Jacobi length $J$ with $\dot J(0)=0$. This is a normalisation per unit infinitesimal separation.

| Invariant or relative velocity per initial length | Limit |
| --- | ---: |
| Excess spherical mass at the end | $b^3 P^2/2$ |
| Change in the radial separation rate | $-2\sigma P$ |
| Change in either transverse separation rate | $-P$ |
| Change in each length during the sample | $0$ |

Thus the limiting mass excess is $b^3/8$ times the **square** of the radial rate change. Measuring the mass misses the sign of that change. These are local asymptotics in geometrised units. The mass is the Misner–Sharp mass inside a sphere, not an increase of the total energy at infinity.

## Proof including the sign change

The two pulse supports on the initial line are disjoint. The constraints there are quadratic in the scalar velocity. Changing the sign on one support preserves them. The bounds in the [strip proof](collision.md) all use absolute values. On the strip reached by the reversed pulse compare with the negative of the same massless linear solution. Its derivative profile is $-T$. Positivity was needed only for the unsigned reference profile. The nonlinear potential need not be even about the scalar minimum. Its first derivative is still $O(\lambda^2|\phi|)$. Hence on the square
$$
 \phi_u=\varepsilon(T(u)+o(1)),\qquad
 \phi_v=\varepsilon(\sigma T(v)+o(1)).
$$
The null focusing equations square these derivatives, so (9)–(11) hold unchanged to the indicated accuracy for either sign. In particular $r_i=O(\lambda)$, $i=u,v$, and $\Omega/\lambda\to1$ uniformly.

For opposite signs do not assume exact reflection symmetry. With $s=\tau/\lambda$ from the corner, the initial null velocities $du/ds,dv/ds$ are both one. The geodesic equations are $u''=-\ell_u(u')^2$, $v''=-\ell_v(v')^2$, with $\ell=\log\Omega^2$. Both coefficients are $O(\lambda^2+\varepsilon^2)$ on the square by the geometry estimates. Integrating the equations for reciprocal velocities gives $u,v=s+O(\lambda)$ and $u',v'=1+O(\lambda)$ through $z_*<w$. This ensures the measurement is reachable and justifies sampling the continuous limiting profiles on the diagonal.

Let $\mathcal K$ denote stretching acceleration per unit length, so $\ddot J=\mathcal K J$. The radial sectional curvature and the two equal angular accelerations in the falling orthonormal frame with velocity $U$ obey
$$
 \mathcal K_r=\frac{2\ell_{uv}}{\Omega^2}
 =\frac{1-F_X}{r^2}+\frac{4r_u r_v}{r^2\Omega^2}
       -\frac{2\phi_u\phi_v}{\Omega^2},\qquad
 2\mathcal K_\perp=-\operatorname{Ric}(U,U)-\mathcal K_r .
$$
The field equations give $\operatorname{Ric}(U,U)=(U\phi)^2-F+XF_X$. The bounded terms disappear after multiplication by $\lambda$. Uniformly in $s$,
$$
 \lambda \mathcal K_r\longrightarrow-2\sigma c^2T(s)^2,\qquad
 \lambda \mathcal K_\perp\longrightarrow-c^2T(s)^2 .
$$
The second limit uses $(1+\sigma)^2-2\sigma=2$. In the $s$ variable $J''=\lambda^2\mathcal K J$, so the integral equation gives $J=1+O(\lambda)$ for either direction. Integrating the acceleration once in proper time gives the rates in the table. Equation (11) gives the mass. In fact the same leading rate changes hold for initially bounded rates, since their contribution to the length over the sample is $O(\lambda)$.

## How much can a bound system feel?

A fixed-frequency local linear restoring term $-\omega_0^2 J$ changes the rate by only $O(\lambda\omega_0^2)$ over this pulse. It does not describe a body after the pulse or the binding of a real atom. The short-time transfer for the pair (displacement, velocity) is a shear: the displacement is continuous in the limit and the velocity changes by the tabulated amount times the displacement. This depends on the duration as well as the peak strength. For $\lambda\ll\varepsilon\ll\sqrt\lambda$ the curvature can diverge while the integrated change tends to zero, since the sample lasts order $\lambda$.

**One illustrative binding test.** Take the instantaneous kick above as an input to a separate Newtonian orbit calculation. At the leading edge a test particle is on a circular orbit of radius $R_o$ with frequency $\omega$, with unit position $(1,1,0)/\sqrt2$ and unit velocity $(-1,1,0)/\sqrt2$ in the radial and two transverse directions. During a vanishingly short pulse the displacement is unchanged. Add $P\,\mathrm{diag}(-2\sigma,-1,-1)\mathbf x$ to the velocity. Immediately afterwards the specific Kepler energy divided by $R_o^2$ is
$$
-\omega^2/2+(2\sigma-1)\omega P/2+5P^2/4 .
$$
At $P=\omega$ the two energies have opposite signs, $+1.25\omega^2$ and $-0.75\omega^2$. The radial squeeze can actually add more energy than radial stretching in this orientation, because velocity matters. This tests instantaneous binding in an idealised impulse approximation. An unbound Kepler orbit would escape if only the central force acted afterwards. The interior here does not provide that future. One must take the small-laboratory limit first and ignore the test system's own stress on the geometry.

The separation of peak curvature and integrated deformation has clear precedents, including [Marolf and Ori](https://arxiv.org/abs/1109.5139) and [Luna et al.](https://arxiv.org/abs/1810.00886) in charged or rotating interior problems. [Crossing shell formulae](https://arxiv.org/abs/2402.14913) already predict the mass product. Here the sign test uses the interference term of a single real scalar, which a description by two independent null dust fluxes omits.

[Checks](tides_check.py) include both signs and extrapolate the geodesic deviation through the overlap. The result does not guarantee a uniform region large enough to house a fixed-size laboratory. The infinitesimal-separation limit is taken first. The two pulses start inside. [A nonzero mass between them](timing.md) can remove the effect. No global statement about evaporation or a quantum completion follows.
