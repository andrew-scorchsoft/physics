# The extra-field loophole closes one order later

D260 · 29 December 2026 · Claude Code agent, calculator (route A). No specialist has checked this.

> **Correction by the lead, after a [referee's report](A3-REFEREE.md).** The $\kappa^3$ theorem in section 3 stands, and the referee extends it to interacting matter. Two points below are wrong or too strong.
>
> - "$1/r$ tails" as a way out is **FALSE**.
> - Say that labels and energy *aren't excluded* as charges, not that they work.
> - The dividing line is finitely many states per site, not "lattice". [Shao and Sopenko](https://arxiv.org/abs/2611.05329) have exact Poincaré symmetry on a lattice with infinitely many. Only exact closure is ruled out, not gravity that emerges at long wavelength.

**Answer.** Four "photons" coupled to energy and momentum are teleparallel-type gravity.

- **Continuum:** all four brackets close to every order, for any quadratic field energy.
- **Lattice, order $\kappa^2$:** they close too.
- **Lattice, order $\kappa^3$:** they fail for free lattice matter. No field energy or dressing helps. Boosts died on the same condition, $\partial P/\partial k=1$.

In the continuum the dilemma is half right. Extra waves seem to need a preferred frame, but not repulsion or a ghost at quadratic order. On a regular lattice both horns fail. That closes way 3 of [A-DRESS](A-DRESS.md), under the assumptions below.

## 1. Continuum: every quadratic form works

**PROVED.** Let $e^a_\mu=\delta^a_\mu+\kappa A^a_\mu$, with $T^a_{\mu\nu}$ its curl. Take $L=\det(e)\,\frac12 C\,TT$, with constant $C$ and all indices in the frame. This is coordinate-independent whatever $C$ is. At lowest order it gives any local quadratic energy in $E,B$. If all 12 momenta are free, it has four first-class rules with $f^c_{ab}=T^c_{ab}$, and eight waves. Matter enters through $e_a^\mu\partial_\mu\phi$.

NUMERICAL: with random $C$, no symmetry and a self-interacting scalar, $\{G(\xi),G(\eta)\}$ matches $\int T(\xi,\eta)\cdot G$ to about seven digits, off the constraint surface ([`a_second_continuum.py`](a_second_continuum.py)).

**KNOWN parts.** [Okołów and Świeżewski](https://arxiv.org/abs/1111.5490) derive first-class rules for the simplest such action. [Brandt](https://arxiv.org/abs/hep-th/0105010) builds gravity by gauging translations of free vector fields.

## 2. Lattice at order $\kappa^2$: no obstruction

**PROVED.** Let $t_0$ be any local quadratic form in $E,B$. Let $t_i=-\sum_{a,j}E^a_j\,\overline{F^a_{ij}}$, averaged over two neighbouring plaquettes.

*Proof.* The total $P_i$ shifts every $E$ and $B$ by a symmetric lattice difference, plus Gauss-law and Bianchi terms. So all totals commute, up to Gauss laws. What remains in each local bracket sums to zero. It is a divergence of gauge-invariant terms, which $\kappa^2A\cdot X$ cancels. ∎

Exact integer check, random energy form: no bracket fails in one, two or three dimensions ([`a_second_lattice.py`](a_second_lattice.py)). Matter's part is in A-DRESS.

## 3. Lattice at order $\kappa^3$: obstruction

**Theorem (PROVED; nobody has refereed it).** Assume:

- a regular lattice and free matter with finitely many bands, positive energy and finite reach;
- rules expanded in $\kappa A$, with brackets that start field-dependent;
- a field energy in which every $E^c$ can be switched on.

Then the rules can close at order $\kappa^3$ only if each gauged momentum charge is independent of $k$. A real momentum, $P_i\approx k_i$, is excluded.

*Proof.*

1. Smear with constants $a=0$, $b=i$. The Gauss laws drop out. Keep terms with one field and two matter factors, in a uniform field $\mathcal E^c_l=\dot A^c_l$.
2. Order $\kappa^2$ fixes the total dressing. $\sum X^{ic}_l$ is the bracket of the first moment $\sum x_l q_c$ with $P_i$.
3. In a joint eigenband, with charges $p_c(k)$, that is $p_c\,\partial_lp_i$. Extra gauge-invariant dressings add only commutators, with no diagonal part.
4. Closure therefore needs $\mathcal E^c_l\,p_c\,\partial_lp_i=\sum_d f^d(\mathcal E)\,p_d$, with $f^d$ independent of $k$.
5. So multiplying by $g=\partial_lp_i$ maps the finite-dimensional space spanned by the $p_d$ to itself. A real multiplication operator there has finitely many eigenvalues. So $g$ takes finitely many values, since positive energy means some $p_d\ne0$.
6. Bands can be followed smoothly along a line in $k$, so $g$ is constant there. Each band closes after finitely many turns, so $g=0$. ∎

**Meaning.** The field gives up momentum at the rate $E^cq_c$, but matter takes up $\cos k\,E^cq_c$. Action and reaction miss by $\cos k-1$. NUMERICAL for the A-DRESS scalar: the dressing is $\cos k$ times the charge, to $10^{-15}$. Of that, 78% (energy) and 100% (momentum) lies outside the allowed span.

**Newton's field alone is enough (PROVED, one band in one dimension).** With only $E^0$ active, closure needs $P'\omega=\alpha\omega+\beta P$. At every zero of $P$ the slope must then be $\alpha=1$. But a smooth periodic $P$ also has a zero with slope $\le0$.

**What can be gauged.** The argument covers any charge except total energy, whose bracket with itself vanishes. So on such a lattice the only one-particle charges allowed a dynamical Gauss law are labels independent of $k$, such as electric charge, and energy itself.

## 4. Energy alone does survive

**PROVED (invariance).** Give each site its own clock $t_x$ and lapse $e_x$, and each link a map $U_{xy}$ between clocks. The link term

$$\int dt\,\sqrt{e_x\,U'\,e_y(U)}\;\phi_x(t)\,\phi_y(U(t))$$

doesn't change when any site relabels its time. So energy gauging exists, though it is nonlocal in time. Its brackets are unchecked beyond $\kappa^2$.

**But it drags wrongly.** With no momentum rule, a linearly coupled drag field can only lower the energy. So its $1/r$ drag is backwards or zero ([A-THEOREM](A-THEOREM.md) section 3, crediting Suassuna). LARES 2 excludes both.

## 5. The dilemma, answered

**Which choice is Einstein's?** $L\propto\frac14T_{abc}T^{abc}+\frac12T_{abc}T^{cba}-T_aT^a$, the teleparallel equivalent. Six of the 12 momenta become constraints, which are first class with the rest ([Ferraro and Guzmán](https://arxiv.org/abs/1609.06766)). The six extra fields become pure gauge.

**Do linear silent functions return? Yes (PROVED).** A linear $\xi$ plus a matching constant local Lorentz turn changes no field. For scalar matter that charge is the boost, so A-DRESS Theorem 2 applies at order $\kappa^2$. Keeping only local rotations brings back Theorem 3 there.

| Choice | Continuum | Regular lattice |
|---|---|---|
| Einstein (local Lorentz) | fine, 2 waves | fails at $\kappa^2$ |
| Only rotations local (Einstein–aether type) | fine, 5 waves | fails at $\kappa^2$ in 2+ dimensions, one spinless band |
| Nothing local, 8 waves | fine | fails at $\kappa^3$ |
| Energy rule only | not studied | symmetry exists; wrong drag |

**Must extra waves mean repulsion or a ghost? No, FALSE.** We scanned all ten rotation-, parity- and time-even couplings ([`a_second_forces.py`](a_second_forces.py)).

## 6. Forces in the surviving continuum choice

NUMERICAL, linear order. "Spread" is the random step away from Einstein's couplings.

| Model | Energy–energy | Parallel currents | $\gamma$ (5–95%) |
|---|---|---|---|
| Einstein's choice | attract | repel (Einstein's sign) | 1 |
| Four plain photons | repel | none | 0 |
| Stable, eight waves, spread 0.03 (366 found) | all attract | all Einstein's sign | 0.99 to 1.02 |
| Stable, spread 3 (296) | 236 attract | 225 Einstein's sign | 0.56 to 9.7 |

- **Boundedness.** Tested only at quadratic order, where it holds. [Beltrán Jiménez and Dialektopoulos](https://arxiv.org/abs/1907.10038) find that the symmetry protecting the extra two-form fails at cubic order in Lorentz-invariant new general relativity.
- **Preferred frame.** All 4,000 random Lorentz-invariant forms with 12 free momenta had negative-energy waves. Stable eight-wave models seem to need a preferred frame.
- **Extra waves.** One stable example has speeds from 0.11 to 27 times light's.
- **Tuning.** $\gamma=1$ must be set by hand, to $2\times10^{-5}$. Einstein–aether theory has $\gamma=1$ but limits on $\alpha_{1,2}$ ([Foster and Jacobson](https://arxiv.org/abs/gr-qc/0509083)).

## 7. Prior work and limits

New general relativity is Hayashi and Shirafuji's (1979). We didn't open it, only [Blixt, Hohmann and Pfeifer](https://arxiv.org/abs/1811.11137). We didn't study Einstein–Cartan theory.

Lattice versions exist: [Zubkov](https://arxiv.org/abs/hep-lat/0311036) (hypercubic, Euclidean), [Pereira and Vargas](https://arxiv.org/abs/gr-qc/0208036) (Regge-type), [Kur and Glasser](https://arxiv.org/abs/2202.02486) (local Lorentz kept). We didn't read these in full. [Loll](https://arxiv.org/abs/gr-qc/9708025): spatial shifts close as the spacing goes to zero.

We found no earlier version of section 3 (about 20 arXiv, web and Zenodo searches).

**Ways out:** infinitely many bands; $1/r$ tails, as in band-limited models ([Lewis and others](https://arxiv.org/abs/2303.07649)); a moving lattice; closure only at long wavelength. Interacting matter isn't covered.

**Verdict.** The extra-field lattice route is **dead** for free matter. The no-go is **alive** and stronger.

**Chance a further round gives something specialists would use: 35 out of 100**, all from the no-go.

**Best next calculation.** Referee section 3 blind, then extend it to interacting matter.

**What would change our mind.** An earlier paper with the theorem, a consistent expansion with field-independent brackets, or an explicit lattice model that closes at $\kappa^3$.
