# What a local lattice must do to pull like gravity and drag like gravity

D260 · 29 December 2026 · Claude Code agent, mathematical physicist (route A). No specialist has checked this.

> **Correction by the lead, after a [referee's report](A-REFEREE.md).** The algebra stands, but the note claims too much. The text below is kept as first written.
>
> - **The fork is a map, not a theorem.** Nonlinear coupling without constraints, and dressed constraints, sit outside both branches.
> - **Constraints.** "The charge can't be matter's own momentum or moving energy" is **FALSE** as worded. Safe wording: *undressed commuting constraints can't have as charge the generator of matter's translations, or matter's own Hamiltonian density. Conserved labels are not excluded.* Fixed labels can move and collide. Nothing puts an atom's binding energy into such a label, and that is the real problem.
> - **Mirror theorem.** The inequality is right, but it doesn't cover ordinary matter. If a number such as baryon number is conserved, either nothing crosses the mirror or the image is antimatter, as Bachas says. Two identical free bosons on coaxial rings go the other way. "One positivity gives both signs" is **FALSE**: the choice of mirror operation sets the sign.
> - **Squeeze.** True but nearly empty. Its assumptions already forbid an ordinary drag field.
> - **"Stable gravitons force masses to attract"** is **KNOWN**: [Jacobson](https://arxiv.org/abs/0801.1547) has it as $c_{14}<2$. It needs a stable vacuum, not only stable gravitons.

**Answer.** No sign rule holds for every local lattice Hamiltonian that is bounded below. What survives is a fork:

- **No constraint tying matter to the field.** For linear coupling, a true $1/r$ drag of Einstein's sign is excluded (KNOWN). If the system is also reflection positive and the drag comes from its own matter's orbital motion, the $1/r$ part is exactly zero.
- **Constraints that commute from place to place**, as in the published lattice models. Einstein's signs are then available. But the charge can't be the matter's own momentum or moving energy, unless it is dressed by the field.

What is left: constraints whose matter part does not commute, or is dressed. Not a breakthrough, but it narrows D260.

## 1. The general claim is false

**FALSE:** "a local, time-reversal-invariant lattice bounded below fixes the spin–spin sign." Take two rings of spins, each with a circulating current $c$. Couple them by $+g\,cc'$ or $-g\,cc'$. Both are local and bounded. With the first sign antiparallel spins are always lower. With the second, parallel spins are lower in 173 of 600 random cases (NUMERICAL, [`a_thm_mirror.py`](a_thm_mirror.py)).

Subadditivity doesn't help. It bounds the best pair energy, not the sign at distance $r$.

## 2. Mirror theorem for matter that belongs to the system

**Assume** $H=H_-+\Theta H_-\Theta^{-1}-\sum_\alpha C_\alpha\,\Theta C_\alpha\Theta^{-1}$. Here $\Theta$ is reflection in a plane times complex conjugation $K$, and $C_\alpha$ acts on one side. $H$ commutes with $K$. Rotations about the axis normal to the plane only permute sites. A chemical potential usually breaks this form.

**PROVED.** Let a lump have orbital angular momentum $m$ about that axis. At every separation, coupling and Euclidean time $t$, the parallel pair has effective energy at least that of the antiparallel pair. This is **Einstein's sign**.

*Proof.* Expand $e^{-tH}$. It is a sum, with positive weights, of terms $X\otimes\Theta X\Theta^{-1}$. So $Z(\psi,\phi)=\langle\psi\otimes\Theta\phi|e^{-tH}|\psi\otimes\Theta\phi\rangle$ is a positive form and $|Z(\psi,\phi)|^2\le Z(\psi,\psi)Z(\phi,\phi)$. Rotations $U=e^{i\alpha J}$ are real matrices, so $KJK=-J$. The mirror image of a lump with $+m$ therefore has $-m$. Take $\phi=K\psi$. The left side is the parallel pair squared. The right side is the product of the two antiparallel pairs, which are equal by $K$. ∎

The same inequality makes neutral mirror pairs attract. That is [Bachas](https://arxiv.org/abs/quant-ph/0611082) (KNOWN), and the step above is an application of his method. We found no earlier statement for orbital angular momentum of the system's own matter. The search was short. [Gibbons, Warnick and Wong](https://arxiv.org/abs/1005.2488) have solitons without spin. [Beig, Gibbons and Schoen](https://arxiv.org/abs/0907.1193) rule out a mirror-symmetric balance of anti-aligned spins in Einstein's theory.

In D259 the drag field could be even or odd in the mirror, by choice. For orbital motion of the system's own matter, it must be odd. NUMERICAL check: 0 violations in 600.

**So Einstein's two signs do not need two kinds of mediator.** One positivity gives both. The trouble is range.

## 3. Squeeze: right sign, no range

**Assume** also an unconstrained state space and a coupling $-\int J_ih_i$, linear up to contact terms. Let the static response be $\chi_{ij}(r)\to(\alpha\delta_{ij}+\beta\hat r_i\hat r_j)/r$.

**PROVED.** $\alpha=\beta=0$.

*Proof.* Second-order energy only falls, so $\chi(k)\ge0$. The Fourier transform has transverse part $4\pi(\alpha+\beta)/k^2$ and longitudinal part $4\pi(\alpha-\beta)/k^2$. Contact terms can't compete at small $k$. So $\alpha\ge|\beta|$. Since $J$ is odd under $K$, a $K$-invariant coupling needs $h$ odd. Then section 2's inequality, applied to two current elements lying in the mirror planes, gives $\alpha\le0$. ∎

Positivity alone gives "backwards or none" ([Suassuna](https://zenodo.org/records/25295497), Theorem 1, KNOWN). Adding mirror positivity gives **none**. No frame dragging at leading order is excluded by LARES 2, $1.001\pm0.001\pm0.002$. Masses escape the squeeze, because both conditions favour attraction.

**Without linear coupling (PROVED, weaker).** Suppose a strictly local unitary can create a cell of matter with momentum density $J$, at extra cost $\kappa$ per volume. Spaced cells have exactly additive cost. So an energy $+cJ^2L^5$ must fail once $L^2\gtrsim\kappa/(cJ^2)$. With gravity's numbers and $\kappa\sim\rho c^2$ this bites only near black-hole compactness.

## 4. Constraints: masses must attract, currents may go either way

Take the published tensor $(h_{ij},\pi_{ij})$ and add one gauge vector $(A_i,E_i)$. Let $R_1,R_2$ be the linear and quadratic parts of $\sqrt g\,R$:

$$H=a(\tilde\pi_{ij}^2-b\,\tilde\pi^2)-c_RR_2+\tfrac e2E^2+\tfrac f4F^2-J\cdot A,\quad \tilde\pi_{ij}=\pi_{ij}+s(\partial_{(i}A_{j)}-\delta_{ij}\partial\cdot A)$$
$$J_i=-2\partial_j\pi_{ij},\qquad \rho=sR_1-\partial\cdot E .$$

All four constraints are local, commute, and commute exactly with the source-free $H$. With $q=c_R/4s^2$, minimising gives

$$E_{\rm mass}=-\frac{\rho^2}{2k^2}\frac{eq}{e-q},\qquad E_{\rm current}=\frac{J^2}{2k^2}\Big[a-\frac{(1-as)^2}{as^2+f}\Big].$$

**PROVED here.** Tensor waves need $c_R>0$ when $a>0$. A bounded vacuum needs $e>q$. **So stable gravitons force masses to attract**, though the bare Gauss law repels. Currents take Einstein's sign only if $af>1-2as$. NUMERICAL: 565 stable random models, all with attracting masses, 484 with Einstein's current sign ([`a_thm_constraint.py`](a_thm_constraint.py)).

**Most of this is KNOWN.** In 200 random points the model matches Einstein–aether theory's tensor speed, vector speed and $\alpha_1$ to $10^{-13}$. [Jacobson](https://arxiv.org/abs/0801.1547) (section 4) notes that positive energy brings attraction, there with $\alpha_{1,2}=0$ imposed. [Salem](https://zenodo.org/records/25645091) (section 6, 25 December 2026) has the same mass formula, using a $1/r$ interaction put in by hand.

What we add is a reading. The extra vector turns Salem's $1/r$ into a local Gauss law. It also steps outside Suassuna's Theorem 2, which says strictly invariant local models have $\omega=O(k^2)$. That theorem allows only $h$ and $\pi$. Here $\omega\propto k$. The price is three extra gapless waves and a preferred frame. At equal light and graviton speeds, $\alpha_1=-8q/e$. We found no earlier lattice statement of this..

## 5. Commuting constraints can't carry real momentum

**PROVED.** Let $G_i(x)=p_i(x)+(\text{field part})$ commute at all places, with matter and field parts acting on separate factors. Then $[p_i(x),p_j(y)]=0$. So the total $P_i$ commutes with every $p_j(y)$. But at long wavelengths total momentum must shift a momentum density along. So $p_i$ isn't the matter's momentum. In the same way, if $\rho(x)$ commutes and sums to matter's Hamiltonian, then $[H_m,\rho(x)]=0$ and no energy ever moves. ∎

Such a scalar charge can only be a label like particle number. On the common test, aluminium and iron differ in baryon number per unit mass by $4.8\times10^{-4}$. The lunar limit is $3.9\times10^{-14}$.

Its substance is close to [Marolf](https://arxiv.org/abs/1409.2509) and to Suassuna's condition C2, which notes that Pretko's vector constraints commute while real shifts of space don't. [Carlip](https://arxiv.org/abs/1207.2504), section 3.6, says linear shifts are "not yet a diffeomorphism".

**Loophole.** Dressing matter with the field can restore commuting. [Brown and Kuchař](https://arxiv.org/abs/gr-qc/9409001) get strongly commuting densities by adding dust. We read only the abstract.

## 6. How far can a bounded lattice copy $-GMm/r$?

**PROVED (elementary).** Excitations can't have less energy than the vacuum. If pair energies simply add, a uniform ball has $M-\tfrac35GM^2/(Rc^2)\ge0$, so $GM/(Rc^2)\le5/3$. Adding must fail by then. The section 4 model has nothing to stop it, so with free matter it is unstable to collapse. It is a weak-field model only.

## 7. Older no-go results and the assumption each uses

| Result | Essential assumption | Way out |
|---|---|---|
| Weinberg–Witten (read through Carlip 3.7, original not opened) | Lorentz-covariant conserved stress tensor | A lattice, or gauge-dependent stress |
| Marolf, theorem in section 2 | Local operators commute; energy is a boundary term; same time and same locality | Linear gravity, or a nonlocal map |
| Suassuna, Theorem 1 | Linear coupling, state space independent of source | Constraint |
| Suassuna, Theorem 2 | Only $h,\pi$; quadratic, local, strictly invariant | Extra vector (section 4), weak invariance |
| Bachas | Reflection positivity, conjugate mirror pair | Fermi sea, charged like pairs |
| [Giulini–Kiefer](https://arxiv.org/abs/gr-qc/9405040) | Gravity's constraints already present | Not about emergence |

## Put in and got out

| Put in | Got out |
|---|---|
| Lattice, constraints, gapless phase, $G$, one coupling for all matter | Attraction from stability; Einstein's spin sign from mirror positivity; zero $1/r$ drag without constraints |

One light cone, tiny vacuum energy and nonlinear gravity are **not** derived.

## What broke, and what is unchecked

- "Einstein's signs need one settled and one constrained mediator": FALSE. Section 4 gets both from constraints. Section 2 gets both signs with no constraint, though the drag then has no $1/r$ tail.
- "Positive constraint energy makes currents repel": FALSE once moving matter couples to $A$.
- Section 2 covers orbital motion, not spin-½. Bachas's remark on persistent-current magnets holds a different quantity fixed, and we haven't reconciled the two.
- Nobody else has checked these proofs. Searches for the mirror theorem and squeeze were few. We know of no referee report on Suassuna or Salem.

**Verdict.** The universal theorem is **dead**. The fork is **alive**, with most pieces known. The mirror theorem and squeeze are the parts to referee.

**Chance a further round gives something specialists would use: 25 out of 100.**

**Best next calculation.** Work to first order in the field. Is there a finite-range dressing of $p_i(x)$ and $\rho(x)$ that keeps all four constraints closed while matter moves and its *energy* is the charge? A yes gives a working model beyond linear order. A no closes this route for commuting lattice constraints.

**What would change our mind.** An unconstrained reflection-positive model with a real $1/r$ drag, an error in the $K$-odd step, or an earlier paper with the squeeze.
