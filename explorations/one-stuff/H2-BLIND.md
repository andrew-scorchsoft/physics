# Preferred-frame effects of a slow dark-energy scalar: blind derivation

D263 · 29 December 2026 · Claude Code agent, blind deriver. No specialist has checked this.

Scripts: `h2_solver.py`, `h2_limits.py`. No other agent's file was read.

## Setup

Signature $(-+++)$, $c=1$, $M^{-2}=8\pi G$. Background $\phi_0=qt$, fluctuation $\pi$. Let $A'/A=\beta/M$, $Z=P_X$, $c_s^2=P_X/(P_X+2XP_{XX})$, $\alpha^2\equiv 2\beta^2/Z$ and $\epsilon\equiv c_s^{-2}-1$. Then

$$L=\tfrac Z2\left[\dot\pi^2/c_s^2-(\nabla\pi)^2\right]+\tfrac{\beta}{M}\pi T .$$

In a frame moving at $\mathbf w$, this gives $[\nabla^2-\epsilon(\mathbf w\cdot\nabla)^2]\pi=\beta\rho/(ZM)$ for bodies at rest, to $O(w^2)$. The Fourier transform of $k_ik_j/k^4$ is $(\delta_{ij}-n_in_j)/8\pi r$. Adding the standard spin-2 exchange, with all velocities relative to the background:

$$L_{12}=\frac{Gm_1m_2}{r}\Big[1+\alpha^2+\tfrac{3-\alpha^2}{2}(v_1^2+v_2^2)-\tfrac{7-\alpha^2/c_s^2}{2}\mathbf v_1\cdot\mathbf v_2-\tfrac{1+\alpha^2/c_s^2}{2}(\mathbf n\cdot\mathbf v_1)(\mathbf n\cdot\mathbf v_2)\Big].$$

Matched to Will's metric (1403.7377, sec. 3.2), for $P(X,\phi)$:

$$\boxed{\gamma=\frac{1-\alpha^2}{1+\alpha^2},\quad \alpha_1=0,\quad \alpha_2=\frac{\alpha^2}{1+\alpha^2}\left(c_s^{-2}-1\right)}$$

PROVED at linear order in the field, under the conditions below. I did not derive $\beta_{\rm PPN}$, $\xi$ or self-gravity corrections.

**With braiding** (cubic term $G_3(X)\Box\phi$), the leading mixing is $b\,[\tfrac12h_{00}\Box\pi-\dot\pi\,\delta\Gamma^0]$, with $b=q^2G_{3X}$. Set $Z=M=1$, $a=\beta$, $D=1+2a^2+2ab$. The sound speed $c_s$ is the physical one, after mixing. The solver gives (computer algebra):

$$\gamma=\frac{1-2a^2}{D},\quad \alpha_1=-\frac{4b(2a+b)}{D},\quad \alpha_2=\frac{(2a+b)^2}{2D}\left(c_s^{-2}-1\right).$$

Only $\alpha_2$ grows as $c_s^{-2}$. Everything cancels at $b=-2a$, so there is an unconstrained direction at this order.

## Tests against published answers

- Brans-Dicke ($c_s=1$): $\gamma$ matches and $\alpha_1=\alpha_2=0$.
- Khronometric gravity: the same code reproduces $\alpha_1,\alpha_2$ in Yagi et al. 1311.7144, eqs (48)-(49), exactly.
- The exact moving-source potential $1/\sqrt{x^2+(1-w^2/c_s^2)\rho_\perp^2}$ expands to the $\alpha_2$ form.

## Conditions

| Issue | Result |
|---|---|
| $w\ll c_s$ | Corrections are $O(w^2/c_s^2)$: 1.5% at $c_s=0.01$. Orbital speeds need the same. |
| Background gradient $q\mathbf w$ in the moving frame | Uniform, universal acceleration; drops out between weakly bound bodies |
| Background-gravity mixing | Relative size $\sim w\sqrt{3\Omega(1+w_{de})}\,Hr/(\sqrt2\,\alpha c_s^2)\sim10^{-14}/\alpha$ at 1 AU, $c_s=0.01$: negligible |
| Varying $G$ | $\dot G/G\simeq\sqrt2\,\alpha\sqrt{3\Omega(1+w_{de})}\,H$, if $\alpha$ itself is steady. Separate from $\alpha_2$. |
| Coupling $A(\phi,X)$ | Adds a source $s\,T\dot\pi/q$, with $s=q^2\partial_X\ln A$. This is a $1/r^3$ velocity force, outside the PPN form. Estimated at $s^2v^2/[3\Omega(1+w_{de})H^2r^2]$ of Newton's force, so large unless $s$ is minute. |
| Non-minimal terms | $f(\phi)R$ is already included, as $A(\phi)$. Terms that change the graviton speed were not done. |

## Formal limits on $\alpha^2$

Inputs:
- Cassini: Will quotes $(1+\gamma)/2$ within 0.0012% of 1.
- Solar spin: $|\alpha_2|<2.4\times10^{-7}$ (Nordtvedt, as quoted in 1307.2552 in Will's convention; original not opened).
- Solitary pulsars: $|\hat\alpha_2|<1.6\times10^{-9}$ (1307.2552). This is a strong-field parameter.
- Double pulsar decay: agrees with GR to $1.3\times10^{-4}$ (2112.06795). I derived the scalar/tensor quadrupole power ratio as $\alpha^2/(6c_s^5)$ for circular orbits, ignoring sensitivities.

| $c_s$ | Cassini | Sun's spin | Pulsar spin | Orbital decay |
|---|---|---|---|---|
| 1 | 1.2e-5 | none | none | 8e-4 |
| 0.9 | 1.2e-5 | 1.0e-6 | 7e-9 | 5e-4 |
| 0.5 | 1.2e-5 | 8e-8 | 5e-10 | 2e-5 |
| 0.1 | 1.2e-5 | 2.4e-9 | 1.6e-11 | 8e-9 |
| 0.03 | 1.2e-5 | 2.2e-10 | 1.4e-12 | 2e-11 |
| 0.01 | 1.2e-5 | 2.4e-11 | 1.6e-13 | 8e-14 |

The $\alpha_1$ limit ($-0.4^{+3.7}_{-3.1}\times10^{-5}$, 1209.5171) says nothing about $P(X)$. It bounds $b(2a+b)$ to about $10^{-5}$.

Lunar ranging gives $\dot G/G=(-5.0\pm9.6)\times10^{-15}$/yr (2012.12032). At about $2\sigma$, $\alpha^2(1+w_{de})<3\times10^{-8}$, at any $c_s$.

## Where it breaks: before any of these $\alpha_2$ limits apply

The scalar's kinetic energy is fixed: $2XP_X=(1+w_{de})\rho_{de}$. So $c_s\neq1$ fixes $P_{XX}$. A static gradient shifts $X$ by $-\tfrac12(\nabla\pi)^2$, and changes the stiffness by $\delta\ln P_X=-N$ at first order:

$$\boxed{N=\frac{\alpha^2(c_s^{-2}-1)}{3\Omega_{de}(1+w_{de})}\left(\frac{g}{cH_0}\right)^2\simeq\frac{\alpha_2}{3\Omega_{de}(1+w_{de})}\left(\frac{g}{cH_0}\right)^2}$$

Here $g$ is the local Newtonian acceleration. PROVED (substitute $Z(\nabla\pi)^2=2\alpha^2M^2g^2$); one explicit $P$ agrees numerically. The linear theory needs $N\ll1$.

| Place | Largest $\alpha_2/(1+w_{de})$ with $N<1$ |
|---|---|
| Neptune's orbit | 2e-8 |
| 1 AU | 2.5e-14 |
| Sun's surface | 1.2e-23 |
| Neutron star surface | 2.5e-43 |

So "unscreened" and "$\alpha_2$ large enough to see" contradict each other. At the solar-spin limit, $N\sim10^{16}$ at the Sun's surface. The table above is therefore not a valid exclusion for this dark energy.

What happens instead depends on $P$ at large negative $X$, which cosmology does not probe. Brax and Valageas (1509.00611) make the same sign point for K-mouflage. For $c_s<1$ the first change weakens $P_X$, so the force grows. In my example $P_X\propto e^{\epsilon X/2X_0}$, static solutions stop at linear $N\approx0.2$. Other functions can behave better.

Braiding has the same problem. Its cubic term is of relative size $|\alpha_1|\,g/[6\Omega(1+w_{de})H^2r]$, about $2\times10^{21}|\alpha_1|/(1+w_{de})$ at 1 AU.

Khronometric theories escape this argument, because their clock's stiffness is set by $M^2$, not by $\rho_{de}$.

## If $w>c_s$ (below $c_s\approx0.0012$)

The post-Newtonian expansion fails and $\alpha_2$ has no meaning. The static equation becomes a wave equation along $\mathbf w$. The field sits in a Mach cone behind each body, and bodies feel Cherenkov drag. In linear theory

$$F\simeq\tfrac12G\alpha^2m^2k_{\max}^2\,(c_s/w)^2,\qquad k_{\max}\sim1/R .$$

This is linear only, so $N$ limits it too.

## Leaves open

- For which $P(X)$ with $c_s<1$ today does a static solution exist around the Sun, and what frame-dependent force remains? The leftover should enter through the cross term $q\,\mathbf w\cdot\nabla\pi$, odd in $\mathbf w$ (CONJECTURE).
- Does any dark energy with $c_s\ll1$ avoid $N\gg1$ without khronon-like stiffness?

**Verdict:** the formula is alive as linear theory; the $\alpha_2$ route to limiting $P(X)$ dark energy is dead. I did not do a full literature search; two short searches found no paper with this formula.
**Chance a further round gives something specialists would use:** 25/100.
**Best next calculation:** solve the moving Sun nonlinearly for stable $P(X)$ models with $c_s<1$.
**What would change my mind:** an error in $N$, or a healthy model whose $c_s\neq1$ does not come from $P_{XX}$ or $G_{3X}$ at density $\rho_{de}$.
