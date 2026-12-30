# Route R-BREAK: trying to break the radiation argument

D263 · 29 December 2026 · Claude Code agent, countermodel builder. No specialist has checked this.

**Answer.** The claim is **FALSE as written**. A medium with extra modes much faster than light, or with a gap above the binary's frequency, matches every item on the list. What carries the claim is an unstated assumption: **no mode outruns light**. With all modes at light speed a sharper version holds, proved below for a stated class: the medium radiates at least as much as Einstein's gravity, with equality only when the exchange is Einstein's.

Scripts: [`r_break_lightcone.py`](r_break_lightcone.py), [`r_break_medium.py`](r_break_medium.py). Units: $c=1$, and exchange strengths in units of $4\pi G$.

## 1. The counterexample

All fields have positive energy. $\sigma=T_{00}+T_{ii}$, and $g_i$ is momentum density.

| Field | Coupling in the energy | Job |
|---|---|---|
| Scalar $S$, speed $Nc$ | $-S\sigma$ | Attraction, $1/r$, $\gamma=1$ |
| Nine fields $B_{ji}$, mass $m$, speed $Nc$ | $-\frac{b}{m}B_{ji}\partial_jg_i+\frac{b^2}{2m^2}g^2$, with $b^2=5$ | Parallel momenta repel, $+5\,g\cdot g'/(k^2+m^2)$ |
| Vector $V_i$, same mass, softer along $k$ | $-V\cdot g$ | $-g\cdot g'/k^2-(k\cdot g)(k\cdot g')/k^4$ |
| Traceless tensor $q_{ij}$ | $-\sqrt2\,q_{ij}T_{ij}$ | Waves |

The $B$ row is the trick. A settling field makes parallel momenta attract, but as a contact term minus a long-range term. A stable contact term cancels the first part, leaving a repulsion with positive energy for every $k$. No gauge constraint appears.

The tensor's stiffness, $\tfrac12(\partial_kq_{ij})^2+\tfrac{\beta}{2}(\partial_iq_{ij})^2$, is local. It leaves the two transverse waves at $c$ and makes the other three as fast as we like.

| Test | Result |
|---|---|
| Static and $O(v^2)$ two-body energy | $\frac{Gmm'}{r}\left[1+\tfrac32(v^2+v'^2)-\tfrac72v\cdot v'-\tfrac12(n\cdot v)(n\cdot v')\right]$, the Einstein–Infeld–Hoffmann velocity terms |
| Light bending | $\gamma=1$, since light has $\sigma=2T_{00}$ |
| Dragging | Einstein's sign and size |
| $\alpha_1,\alpha_2$ | Both zero, reading [Will](https://arxiv.org/abs/1403.7377)'s $g_{0i}$ coefficients $\tfrac12(4\gamma+3+\alpha_1-\alpha_2)$ and $\tfrac12(1+\alpha_2)$ |
| Stability | Medium stiffness positive in 2,000 random $k$ over 12 decades. Momentum block, contact included, never negative beyond rounding |
| Waves | Transverse part exactly Einstein's. $S$ adds $1/(6N^5)$, the fast tensor modes at most $\tfrac32N^{-3}$, and $B,V$ add **nothing** below their gap |

The energy terms are algebra, checked numerically to $4\times10^{-6}$ (corrections of order $m^2r^2$).

**Two nonlinear terms are put in by hand.** Matter couples through $e^{-S}$, giving Einstein's static $-\tfrac12G^2mm'(m+m')/r^2$. And $q_{ij}$ must also feel the scalar field's own stress, $\partial_iS\,\partial_jS$, at full strength. Without that, a circular orbit gives only a quarter of Einstein's power. The form $(e^{-q})_{ij}\partial_iS\partial_jS$ keeps that term positive. We haven't checked the full nonlinear theory, or second post-Newtonian order.

**Simpler version.** Replace $B$ with three massless photons whose charges are $P_x,P_y,P_z$. The claim forbids mass, not momentum, from being a gauge charge. With $V$ massless too, everything extra at speed $Nc$ adds about $6.9N^{-3}$. The double pulsar's $1.3\times10^{-4}$ ([Kramer et al.](https://arxiv.org/abs/2112.06795)) then needs only $N>38$. These photons need an exactly conserved current, so they must also couple to the medium's own momentum.

## 2. A known nonlinear example

**KNOWN.** Khronometric gravity, the low-energy limit of Hořava gravity, with $\alpha=\beta=0$ and $\lambda\ne0$.

- [Barausse](https://arxiv.org/abs/1907.05958), section II: the extra mode's speed diverges, "there exists no dipole gravitational emission in this limit, while quadrupole fluxes match exactly those of general relativity". Neutron-star sensitivities also vanish.
- [Donnelly and Jacobson](https://arxiv.org/abs/1106.2131), conclusion: the scalar constraints "are of second class", apart from one global piece.
- [Franchini et al.](https://arxiv.org/abs/2103.00929): that mode "remains strongly coupled at low energies".

So by the letter, mass isn't a local gauge charge. In spirit it's arguable: total energy is still a surface term.

[Foster](https://arxiv.org/abs/gr-qc/0602004), section 5, had a related case in 2006: a one-parameter Einstein-aether family with $\alpha_1=\alpha_2=0$ and Einstein's damping rate in weak field. It allows superluminal modes and keeps the full gauge symmetry.

## 3. What survives: a light-speed theorem

> **Correction by the lead, after a [referee's report](L-REFEREE.md).** The theorem below is **FALSE** as stated. Its assumptions allow instantaneous $1/k^2$ terms, and then the tensor waves can be turned down freely without spoiling the first post-Newtonian match. Turned right down, that is Isenberg's known [waveless theory](https://arxiv.org/abs/gr-qc/0702113). It needs one more assumption: no response outside the light cone. "Gauge redundancy" at the end also claims too much. [L-BLIND.md](L-BLIND.md) has a stronger version that already includes this assumption. The text below is kept as first written.

**PROVED** (short, unrefereed). Assume:

1. isotropy and mirror symmetry, and every radiating mode has $\omega=ck$;
2. sources are conserved, counting the field's own stress;
3. pole strengths contain no length scale;
4. pole strengths are positive;
5. the exchange matches Einstein's at first post-Newtonian order.

The exchange is then

$$\frac{\rho\rho'+\rho S'+S\rho'-4g\cdot g'+d\,SS'+e\,T_{ij}T'_{ij}}{k^2-\omega^2},\qquad S=T_{ii},$$

with only $d$ and $e$ free, because they affect bodies at order $v^4$. Einstein has $d=-1$, $e=2$. Set $e=2+\eta$ and $d=-1+\delta$. On shell, conservation gives $\rho=T_{zz}$ and $g_i=T_{zi}$. Helicity 1 has weight $2\eta$. The helicity-0 matrix has determinant $\tfrac12\eta(\eta+3\delta)$. Positivity therefore needs $\eta\ge0$ and $\delta\ge-\eta/3$. The excess emission in each direction is

$$\eta\left(T_{ij}T_{ij}-\tfrac13S^2\right)+\left(\delta+\tfrac\eta3\right)S^2\ \ge\ 0 .\qquad\blacksquare$$

So $P\ge P_{\rm GR}$ for every orbit. If equality holds for all sources, $\eta=\delta=0$ and helicities 0 and 1 decouple. That is the linear gauge redundancy.

- Settled scalar plus three photons has $\eta=\delta=2$. It radiates 3.5 times Einstein's rate on a circle, 3.54 at the Hulse–Taylor eccentricity.
- **The excess has no floor.** It goes to zero smoothly. If a share $s$ of the exchange is this settled medium and the rest is Einstein's, $P/P_{\rm GR}=1+2.5s$, so $s<5\times10^{-5}$. Data bound the share, not the idea.

Two web searches and one arXiv query found no earlier statement. That isn't a proper search. It may be folklore.

## 4. What blocked the other candidates

| Candidate | Outcome |
|---|---|
| **Very fast, or gapped and faster than light** | Work |
| Gapped, at light speed | Range is at most $c/\omega_{\rm gap}$. The double pulsar's main wave needs range below $2.1\times10^{11}$ m. Leftover $\alpha_1\approx4(r/\text{range})^2\approx3\times10^{-4}$ in PSR J1738+0333, against [about $3\times10^{-5}$](https://arxiv.org/abs/1209.4503). A gap above 250 Hz also needs $>63c$ to keep dragging at LARES's orbit. |
| Very slow | Emits more, as $N^{-3}$, plus Cherenkov waves |
| Overdamped scalar | Drags single stars. Damping strong enough to stop the double pulsar's waves costs $\sim10^{37}$ W per star, against $2\times10^{25}$ W of waves |
| Dark cancellation of scalar and vector waves | Impossible: power is a positive form |
| Under-coupled tensor to compensate | Impossible at light speed: $e\ge2$. Faster modes allow it, with tuning |
| Contact terms alone | Don't change waves |
| Mass partly charge | Allowed up to $s\approx5\times10^{-5}$ |
| Lifshitz modes, $\omega\propto k^2$ | Spoil $1/r$ if coupled to $\sigma$. One coupled to $\partial_ig_i$ can replace part of $V$, if stiff enough to count as fast |
| Lorentz-violating graviton mass | [Rubakov](https://arxiv.org/abs/hep-th/0407104) and [Dubovsky](https://arxiv.org/abs/hep-th/0409124) give stable cases without the usual light-bending error. Einstein's power as the mass goes to zero is our CONJECTURE |

## 5. The price

- **A real preferred frame**, hidden only by tuning. Three strengths and the cubic term are set by hand.
- **Superluminal signals** at $38c$ or more.
- **Tensor speed tuned** to light's. Matter can't outrun the fast modes, so they escape vacuum Cherenkov limits. Slow ones don't ([Elliott, Moore and Stoica](https://arxiv.org/abs/hep-ph/0505211)).
- **The gapped version is much dearer.** Range $10^{13}$ m with a gap above merger frequencies needs $5\times10^7c$. Matter vibrating faster than the gap also sees the bare contact term. Keeping nuclear energies unshifted at $10^{-16}$ needs very roughly $10^{15}c$.
- **Loops** should leak the preferred frame into matter (not computed).

**Suggested repair.** "A stable medium whose modes all travel at light speed and which matches first post-Newtonian gravity radiates at least Einstein's power, with equality only for Einstein's exchange." Mixed speeds up to $c$ remain open.

## Verdict

**Claim: dead as stated.** The repaired version is alive.

**Chance that a further round gives a result specialists would use: 25 out of 100**, for the repaired inequality.

**Best next calculation.** Let each helicity have its own speed $\le c$, allow gaps, and minimise the power at fixed first post-Newtonian data.

**What would change our mind.** A mistake in the static limit of the $B$ field, an earlier paper with the inequality, or a mixed-speed medium with all speeds $\le c$ that radiates less.
