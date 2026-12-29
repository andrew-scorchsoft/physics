# Where does a static 1/r field come from?

D259 · 29 December 2026 · Claude Code agent, quantum field theorist (track B). No specialist or referee has checked this. Scripts: [pole_spectral.py](pole_spectral.py), [pole_large_n.py](pole_large_n.py), [pole_soliton.py](pole_soliton.py). Units $\hbar=c=1$ unless shown.

## Answer

- Fast internal motion cannot make a $1/r$ tail. That needs a massless one-particle state, a zero-frequency pole. Loops of fast matter **can** make such a pole when a symmetry is broken. They then fix its stiffness.
- The charge on the pole is $\partial M/\partial\phi_\infty$. For an ordinary internal symmetry it is **zero** in every stationary state. For broken scale symmetry it is $M/f$, the **total energy**, whatever moves inside.
- So in the scale case internal frequencies drop out at fixed $M$. This closes the loophole that looked most promising, rather than opening it.
- Its remaining defects: the massless mode needs exact scale symmetry, light does not bend, and the light cone is an input. It is not a theory of gravity.

## 1. Five things that get mixed up

Two bodies couple weakly to a mediator by $H_{\rm int}=\int J\,O$, in internal states $n$ with energies $E_n$. No incoming quanta. Write $D(\omega,k)$ for the vacuum response of $O$.

| Quantity | Uses | Static distance law | Needs internal frequencies? |
|---|---|---|---|
| Mean field of one body | $\langle n|J|n\rangle\,D(0,k)$ | set by the singularity of $D(0,k)$ | no, only the diagonal charge |
| Virtual exchange, both states unchanged | product of diagonal charges | the same | no |
| Internal fluctuations $\langle J(t)J(0)\rangle_c$ | $J_{nm}$, $\omega_{mn}=E_m-E_n$ | no mean field at first order | yes |
| Induced polarisation | $\chi_n(0)=2\sum_m|J_{nm}|^2/\omega_{mn}$ | second order: $1/r^2$ for a scalar monopole, faster for neutral bodies | yes |
| Real radiation | open channels, $\omega>0$ on shell | flux, power $\propto1/r^2$ | yes |

A stationary state has a constant $\langle J\rangle$, so oscillating matrix elements never enter its mean field. An excited state differs from the ground state through $J_{nn}$, resonant signs in $\chi_n$ and decay. If one body is excited and two identical bodies share the excitation coherently, exchange gives $\mp|J_{eg}|^2\cos(\omega r)/(4\pi r)$ for a massless scalar. This is $1/r$ when $\omega r\ll1$, but it needs the massless field already and changes sign with the relative phase. It is not a universal force.

**Integrating out matter.** With heavy matter gapped at $m_*$, the effective action for a mediator $\phi$ is $\frac12\phi(-k)\Gamma(\omega,k)\phi(k)$ with $\Gamma=\Gamma_{\rm bare}-\Pi$. For $k,\omega\ll m_*$, $\Pi$ is analytic: $\Pi=\Pi_0+\Pi_1(k^2-\omega^2)+\dots$. Hence fast matter gives a **local** correction. A $1/k^2$ can come only from a bare massless term or from the exact cancellation $\Gamma(0,0)=0$. The rest of this note asks when that cancellation is forced.

## 2. What the spectrum allows

**Statement 1. PROVED** (the ingredients are textbook). Assume a Lorentz-invariant theory in 3+1 dimensions with a unique vacuum and positive norm, a scalar local operator $O$ with $\langle O\rangle$ subtracted, and two fixed weak sources $g_1,g_2$ at distance $r$. Then with the Källén–Lehmann measure $\rho\ge0$,
$$V(r)=-\frac{g_1g_2}{4\pi r}F(r),\qquad F(r)=\int_{[0,\infty)}d\rho(\mu^2)\,e^{-\mu r},\qquad \lim_{r\to\infty}F(r)=\rho(\{0\}).$$
A true $1/r$ tail exists **if and only if** $O$ creates a massless one-particle state from the vacuum.

*Proof.* The static limit of $\int d\rho/(k^2+\mu^2-\omega^2)$ is $\int d\rho/(k^2+\mu^2)$. Subtractions are polynomials in $k$, supported at $r=0$. Fourier transform each mass. The measure is tempered, so $F$ is finite for $r>0$. For $r\ge r_0$ the integrand is below $e^{-\mu r_0}$, which is integrable, and tends to the indicator of $\mu=0$. Dominated convergence gives the limit. An atom at $\mu^2=0$ is a normalisable-in-mass massless multiplet with $\langle0|O|k\rangle\ne0$. $\square$

Three corollaries, each one line.

- **Gap.** If $\rho$ vanishes below $m_0^2$, then $F(r)\le e^{-m_0(r-r_0)}F(r_0)$.
- **Continua.** $d\rho\propto\mu^{2\Delta-4}d\mu^2$ gives $V\propto r^{1-2\Delta}$. Two massless scalars ($\Delta=2$) give $r^{-3}$. Two massless neutrinos give $r^{-5}$ (KNOWN, [hep-ph/9211301v1](https://arxiv.org/abs/hep-ph/9211301v1), Eq. 7). Two photons through $F^2$ ($\Delta=4$) give $r^{-7}$.
- **Imitation.** A gapless continuum can look like $1/r$ for a while. If $F(R)\ge(1-\epsilon)F(r)$, the share of $e^{-\mu r}\rho$ above $\mu=1/(R-r)$ is at most $1.6\,\epsilon$ (Markov's inequality on $1-e^{-\mu(R-r)}$). So the imitators must be softer than $1/R$. They are not fast. A 25 kHz quantum has range 1.9 km, a 1 eV quantum 0.2 µm.

The script confirms exponents 3 and 7 numerically, and a continuum below $\mu=10^{-3}$ that reads 1.007 at $r=10$ but 3 at $r=10^5$.

**Statement 2, no Lorentz symmetry.** For a quantum spin system with short-range interactions and a gap $\gamma$, Nachtergaele and Sims prove $|\langle A\tau_{ib}(B)\rangle|\le c\,e^{-\mu d(1+\gamma^2b^2/4\mu^2d^2)}$ for $0\le\gamma b\le2\mu d$ ([math-ph/0506030v3](https://arxiv.org/abs/math-ph/0506030v3), Theorem 2; $P_0B\Omega=P_0B^*\Omega=0$, $A$ on one site). The static response is $\chi_{AB}=2\,{\rm Re}\int_0^\infty db\,\langle A\tau_{ib}(B)\rangle$. Split at $b_*=2\mu d/\gamma$ and use the gap beyond it. Then, **PROVED given their theorem**,
$$|\chi_{AB}|\le\frac{2}{\gamma}e^{-\mu d}\left(2\mu d\,c+\|A\|\|B\|e^{-\mu d}\right).$$
Finite density is allowed. The hypothesis excludes long-range microscopic forces. If a Coulomb term is put in, its $1/r$ is put in too.

**Order of limits.** For one massless pole $D=1/[k^2-(\omega+i0)^2]$:

| Order | Result |
|---|---|
| $\omega\to0$, then $k\to0$ | $1/k^2$, the static $1/r$ |
| $k\to0$, then $\omega\to0$ | $-1/\omega^2$. A uniform source drives runaway growth $t^2/2$, no static state |
| source switched on at $t=0$ | zero for $r>t$, exactly static inside. Radius first, then time, gives no tail |
| finite box $L$ | the zero mode is separate and levels are spaced by about $1/L$. Take $L\to\infty$ before $r\to\infty$. The symmetry-breaking field goes to zero after $L\to\infty$ |
| mass $m\to0$ | $e^{-mr}/r$, so $m\to0$ and $r\to\infty$ do not commute |

## 3. Making the pole without putting it in

**Four-fermion model at large $N$, 3+1 dimensions (KNOWN mechanism, NUMERICAL check).** The action has $(\bar\psi\psi)^2+(\bar\psi i\gamma_5\psi)^2$ and no mediator. The auxiliary fields $\sigma,\pi$ have no kinetic term. The gap equation is $1/g=\int_q1/(s^2+m^2)$, with $s_\mu=\sin q_\mu$ on a lattice. Substituting it in the pion kernel gives
$$\Gamma_\pi(k)=\frac12\int_q\frac{[s(q)-s(q+k)]^2}{[s(q)^2+m^2][s(q+k)^2+m^2]}\ \ge0,\qquad\Gamma_\pi(0)=0.$$
So once the condensate exists the pole is exact, at any coupling above critical. On $48^4$ sites with $m=0.4$, $\Gamma_\pi/k^2=0.1286$ at the smallest $k$, while $\Gamma_\sigma(0)=0.121$ stays gapped. The loops fix the stiffness: it is $0.2005$, $0.1286$, $0.0588$ for $m=0.2,0.4,0.8$ (the first still has visible volume and $k$ dependence).

**Broken scale symmetry at large $N$, 2+1 dimensions (KNOWN model).** Take $\frac12(\partial\vec\phi)^2+\lambda(\vec\phi^2)^3/(6N^2)$ at $\lambda=(4\pi)^2$. With $\rho=\langle\vec\phi^2\rangle/N=-m/4\pi$ after subtraction, the gap equation $m^2=\lambda\rho^2$ holds for **any** $m$. The kernel for $\delta\rho$ is $\frac N2K$, where
$$K(p)=\frac1{2B(p)}+\lambda\rho,\quad B=\frac{\arctan(p/2m)}{4\pi p},\qquad K=4\pi m-4\pi m+\frac{\pi p^2}{3m}+O(p^4).$$
Loops alone supply the kinetic term. Writing $m\to me^{\tau}$ gives $\frac12F^2(\partial\tau)^2$ with $F^2=Nm/48\pi$. A direct loop integral agrees with $B$ to $10^{-15}$. The residue agrees with the propagator of [2502.07880v2](https://arxiv.org/abs/2502.07880v2), Eq. 83. In two space dimensions the static law is $\ln r$, not $1/r$.

*It does not survive corrections.* The $1/N$ correction gives a tachyon ([1605.00750v1](https://arxiv.org/abs/1605.00750v1), Eq. 48), or removes the broken phase altogether (2502.07880v2, §IV.B). Moving the coupling by 5% already removes the pole. Four-dimensional escapes keep a flat direction by supersymmetry, tuning, or a regulator that itself respects scale symmetry ([0809.3406v3](https://arxiv.org/abs/0809.3406v3), abstract). [1306.4601v2](https://arxiv.org/abs/1306.4601v2) discusses light, not massless, dilatons.

**A pole in a susceptibility is not a universal force.** $\langle\pi\pi\rangle\sim1/k^2$ says how the vacuum responds if something pushes on $\pi$. It does not say that ordinary matter pushes, that every body pushes in proportion to its mass, or that clocks and light respond alike.

## 4. What fixes the charge

**Statement 3. PROVED** for classical (or mean-field) actions. Let $\phi$ be canonically normalised and massless far away, with the vacuum energy zero for all $\phi_\infty$ near its value. Let a localised stationary body have energy $M(\phi_\infty)$ at fixed conserved numbers, and $\phi=\phi_\infty-q/r+\dots$. Then
$$4\pi q=\frac{\partial M}{\partial\phi_\infty}\bigg|_{N}.$$
*Proof.* A stationary body extremises $E-\sum\omega_iN_i$ at fixed boundary value. Move the boundary value by $\delta\phi_\infty$. The bulk variation vanishes, leaving $\oint\partial_r\phi\,\delta\phi\,dS=4\pi q\,\delta\phi_\infty$, and $\delta N_i=0$. $\square$ The relation itself is KNOWN: [gr-qc/9602056v1](https://arxiv.org/abs/gr-qc/9602056v1), Eq. 2.3, and with gravity [hep-th/9607108v2](https://arxiv.org/abs/hep-th/9607108v2), Eq. 3. All binding, pressure and self-field energy is inside $M$.

| Origin of the massless mode | $\partial M/\partial\phi_\infty$ | Consequence at fixed $M$ |
|---|---|---|
| Internal symmetry, exact including the source | **0** | no $1/r$ from any stationary state, ground or excited. The conserved current's flux is $-\dot Q=0$ |
| Broken translations in a solid | 0 | displacement $1/r$ needs a net force. Internal stresses have none |
| Broken scale symmetry, no other scale, $\phi_\infty=f$ | $M/f$ | $1/r$ fixed by total energy alone |
| Scale symmetry with its own extra scale $\Lambda$ | $(M-\Lambda\partial_\Lambda M)/f$ | depends on composition |
| Gauge field | conserved charge | set by a constraint, not by motion |
| Massless spin 2 | total energy-momentum | the spin-2 state is an input here |

The third row is dimensional analysis: $M=f\,e(N,\text{couplings})$. The first row is the classical face of the KNOWN theorem that Goldstone exchange gives only a spin-dependent force ([hep-ph/9807516v1](https://arxiv.org/abs/hep-ph/9807516v1), text at Eqs. 230–233). For dilatons, [2112.11363v4](https://arxiv.org/abs/2112.11363v4), Eq. 2.7, has the matching hadron coupling $2m^2/F_D$. We claim no priority.

**Moving parts.** Suppose the body breathes and radiation is neglected. Then the dilatation current $D^\mu=x_\nu T^{\mu\nu}+\sum\varphi\,\partial^\mu\varphi$ gives $\frac{d}{dt}(tM+G)=4\pi f\,q(t)$ with $G$ bounded. So the time average of $q$ is $M/4\pi f$. Oscillation enters only as a zero-mean ripple. Use the canonical tensor. The improved one shifts the energy of a $1/r$ tail by a surface term.

**Check on a closed-form case.** The BPS monopole has mass $4\pi f/e$ and Higgs tail $f-1/(er)$. Hence $4\pi qf=M$. (Textbook solution, quoted without a source opened.)

**NUMERICAL, all at the same total energy.** A complex cloud $\chi=e^{-i\omega t}u$ makes its own binding through $\phi$, with $M=13f$ and unit coupling. "Repulsion" is an extra $|\chi|^4$ term.

| Source | $\omega/f$ | $N$ | $4\pi q$ |
|---|---:|---:|---:|
| ground cloud | 0.86218 | 13.7162 | 13.0000000 |
| repulsion 1 | 0.87445 | 13.6690 | 13.0000000 |
| repulsion 5 | 0.89995 | 13.5591 | 13.0000000 |
| excited cloud, one node | 0.96868 | 13.1412 | 13.0000000 |
| control: $\chi$ has its own mass $0.5f$ | 1.03748 | 11.9451 | **10.1215841** |

The first four agree to $10^{-12}$ while the internal frequency varies by 12%. Outside the cloud $\phi=f-q/r$ exactly, so a clock whose frequency scales as $\phi$ cannot tell them apart. The control obeys $4\pi qf=M-\mu\,\partial_\mu M$ to $10^{-12}$. These are different conserved numbers or couplings at one energy. We did not test stability to small disturbances.

## 5. Does it make gravity?

The scalar gives attraction, $V=-M_1M_2/(4\pi f^2r)$, equal charge per unit energy and equal clock slowing. Matching Newton's constant would need $f=3.4\times10^{18}$ GeV. But the shift multiplies the flat metric, so light in classical vacuum is neither bent nor delayed ([G45 GEOMETRY](../oscillating-phase/GEOMETRY.md)). It fails as gravity. Placed **inside** exactly scale-symmetric gravity, only ratios such as $M/M_{\rm Planck}$ matter. They do not depend on the mode, so by Statement 3 its charge is zero. This matches "no fifth force" in [1612.03157v1](https://arxiv.org/abs/1612.03157v1), §I.

| Item | Input | Set by fast matter |
|---|---|---|
| Flat space, light cone, three dimensions | yes | no |
| Symmetry that forces the pole | yes | no. Matter decides only whether it breaks |
| Stiffness $f^2$ | | yes, by loops |
| Charge of a body | symmetry | only through the total $M$ |

## 6. What would change at fixed energy?

For slow, reversible changes $M=M_0(\phi)+\sum n_i\hbar\omega_i(\phi)$. Hence $4\pi\,\delta q=\sum n_i\hbar\,\partial_\phi\omega_i+\delta(\partial_\phi M_0)$. A frequency never appears by itself. Move energy $E$ into a mode at fixed $M$ and
$$\frac{\delta q}{q}=\frac{E}{M}\,\frac{\partial_\phi\ln\omega-\partial_\phi\ln M_{\rm donor}}{\partial_\phi\ln M}.$$
This is a composition effect of the type in [1007.2792v2](https://arxiv.org/abs/1007.2792v2). For the benchmark $E/Mc^2=8.3\times10^{-22}$, further reduced by the small ratio of a scalar's strength to gravity's.

What **does** depend on internal frequencies is the polarisability. A strontium clock 0.1 m from a wall shifts by $-4.9\times10^{-33}$ at zero temperature (perfect mirror, [0902.3586v1](https://arxiv.org/abs/0902.3586v1), Eq. 410, with the measured polarisability difference in [1208.2848v2](https://arxiv.org/abs/1208.2848v2)). Its thermal limit at 300 K, derived from Eq. 409, is $-1.3\times10^{-28}$. These are upper-scale guides for a 0.1 m sphere, and the change on altering internal frequencies is smaller still. The target redshift difference is $1.9\times10^{-26}$. The effect falls faster than $1/r$, differs between clocks and can be shielded. It is electromagnetism, not the rate of time.

## 7. Escapes and open points

1. A positive-norm scalar pole is required by Statement 1. Emergent spin 2 evades it only by breaking a hypothesis: no Lorentz-covariant conserved stress tensor, or a changed space. See the Weinberg–Witten review in [0804.4672v3](https://arxiv.org/abs/0804.4672v3), §§2–3. We did not test one.
2. Exact row-one zeros need the source to respect the symmetry. Explicit breaking, pumping ($\dot Q\ne0$) or a coupling to a topological density escapes.
3. Rectification: outgoing waves with energy density $\propto1/r^2$ can feed a second massless field. That assumes the massless field and spends real radiation.
4. **Not proved:** Statement 3 for a fully interacting quantum body. It needs exact scale symmetry in the quantum theory and an infrared-safe definition of $M(f)$.

**The calculation that would change this answer.** Find a consistent quantum theory with a loop-made massless mode that bends light and whose charge per unit energy is *not* fixed by a symmetry identity. Without that, internal frequencies have no role in the $1/r$ field.
