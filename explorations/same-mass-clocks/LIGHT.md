# Can the equilibrium field bend light correctly?

D259 · 29 December 2026 · Claude Code agent, Track D (gravitational theorist). Not checked by a specialist or a second agent. Scripts: `light_response.py`, `light_static.py`, `light_induced.py` (seconds each).

**Verdict.** An equilibrium field can attract, redshift clocks, bend light by the full amount and give the right perihelion shift. The cheapest version does all of that. It then fails on motion. In any ordinary medium settling around matter, the response to a *mass current* has the same sign as the response to mass. Einstein gravity, and the measured frame dragging of the Earth, need the opposite sign. Escaping requires a constraint of the gauge type, a negative-energy field, or a medium that is being driven. Every completion here that survives takes the constraint route, puts the light cone in by hand, and loses the source's internal frequencies.

Conventions: signature $-+++$, $c=1$ unless shown, $g_{00}=-1+2U$, $g_{ij}=(1+2\gamma U)\delta_{ij}$, $U=GM/r$. $\Phi=-U$, $\Psi=-\gamma U$. PPN symbols follow [Will, 1403.7377v1](https://arxiv.org/pdf/1403.7377v1), Box 2.

> **Corrected by the lead, 29 December 2026.** Section 2's statement that no earlier version was found is wrong. The sign argument was published on 16 December 2026, and its PPN edge in 1972: see [PRIOR-SPIN](PRIOR-SPIN.md). "Any interaction strength" and the list of four escapes are FALSE without assumption A4: see [BREAK](BREAK.md). The repaired statement is in [THEOREM](THEOREM.md). The text below is kept as written.

## 1. The strongest independent completion

[G45](../oscillating-phase/GEOMETRY.md) used one massless scalar $\varphi$ that scales every mass. Light ignores it. The smallest regular repair is to add a **clock direction**: a rest frame $u$, as any material medium has. **Input:** flat space, $u$, a massless $\varphi$, and the universal matter metric

$$ d\tilde s^2=-e^{2\varphi}dt^2+e^{-2\varphi}d\mathbf x^2,\qquad L_\varphi=\frac{(\partial_t\varphi)^2-|\nabla\varphi|^2}{8\pi G}. $$

In matter terms: rest energies scale as $e^{\varphi}$, lengths as $e^{\varphi}$, and the vacuum has refractive index $e^{-2\varphi}$ with fixed impedance. The clock metric is **KNOWN**: [Puthoff, gr-qc/9909037, Eq. 20](https://arxiv.org/pdf/gr-qc/9909037) (after Dicke), and Ni's stratified theory as described in [Bruneton & Esposito-Farèse, 0705.4043v2](https://arxiv.org/pdf/0705.4043v2). What follows from this action:

| Test | Result here | Status |
|---|---|---|
| Source | $\nabla^2\varphi=4\pi G\,e^{-2\varphi}(\rho+3p)$, static fluid | derived |
| Mass proportionality | scalar charge = total energy, **including self-gravity** | PROVED below, NUMERICAL to $5\times10^{-13}$ at $GM/R=0.21$ |
| Attraction, $1/r$ | positive field energy, massless field in 3 dimensions | derived from inputs |
| Clocks | $\nu\propto e^{\varphi}$, so $\Phi=-GM/r$ | derived |
| Light | $\Psi=\Phi$, $\gamma=1$: bending $4GM/h$, full Shapiro delay | derived, the light law is an input |
| Perihelion | $\beta=\gamma=1$, factor 1 | derived |
| Preferred frame | $\alpha_1=-8$, $\alpha_2=0$. Measured $\hat\alpha_1=-0.4^{+3.7}_{-3.1}\times10^{-5}$ ([Shao & Wex, 1209.4503v1](https://arxiv.org/pdf/1209.4503v1)) | **excluded** |
| Frame dragging | zero in the frame $u$. Measured $0.991\pm0.02$ of Einstein ([Ciufolini et al., 1910.09908v2](https://arxiv.org/pdf/1910.09908v2)) and $-37.2\pm7.2$ against $-39.2$ mas/yr ([Gravity Probe B, 1105.3456v1](https://arxiv.org/pdf/1105.3456v1)) | **excluded** |
| Waves | one scalar mode. Circular-binary mass-quadrupole power is $1/6$ of Einstein. Measured ratio $0.999963(63)$ ([Kramer et al., 2112.06795v2, Eq. 48](https://arxiv.org/pdf/2112.06795v2)). Tensor over scalar Bayes factor above 1000 ([GW170814, 1709.09660](https://arxiv.org/pdf/1709.09660)) | **excluded** |

*Charge equals energy (PROVED).* The matter charge density is $T^{00}+T^{ii}$ and the static field's own $T^{00}+T^{ii}$ is $|\nabla\varphi|^2/8\pi G-|\nabla\varphi|^2/8\pi G=0$. A static isolated system has $\int T^{ii}=0$ in total. So the matter charge is $\int(T^{00}+T^{ii})_{\rm all}=M$. Internal pressures cancel here too, so static clocks see only the total energy.

*Preferred frame.* The particle Lagrangian gives a charge $m(1+\tfrac32v^2)$. A massless scalar's retardation adds $\tfrac12[\mathbf v_1\!\cdot\!\mathbf v_2-(n\cdot v_1)(n\cdot v_2)]$. Matching to Will's $g_{0i}$ gives $\alpha_1=-8$. **KNOWN**: [Sanders, astro-ph/9612099v1](https://arxiv.org/pdf/astro-ph/9612099v1), just before Eq. 51, credits Will and Nordtvedt (1973, not opened) for the whole class of such theories.

## 2. Why motion decides it

**Theorem (PROVED under A1–A4).** Let a medium with Hamiltonian $H_0$ be in equilibrium.

- **A1.** All matter sees one weak metric perturbation $h_{\mu\nu}$. Its components are Hermitian operators of the medium, up to terms local in the matter current. The medium's state space does not depend on the matter.
- **A2.** Matter couples linearly, $H=H_0-\int J_i\,h_{0i}-\tfrac12\int(T^{00}h_{00}+T^{ij}h_{ij})$, with $J_i=T^{0i}$ the momentum density. Terms quadratic in $J$ are local with fixed coefficients.
- **A3.** The state is the ground or thermal state in the presence of a steadily spinning axisymmetric body.
- **A4.** At long range $h_{0i}$ has the PPN form $h_{0i}=-\tfrac12(4\gamma+4+\alpha_1)V_i$, $V_i=G\int J_i/|x-x'|$ (Will Eq. 68).

Then $\;4\gamma+4+\alpha_1\le 0$. The frame dragging is zero or opposite to Einstein's, where the left side is $+8$.

*Proof.* Keep $T^{00},T^{ij}$ fixed and replace $J$ by $\lambda J$. The free energy $F(\lambda)$ of a Hamiltonian linear in $\lambda$ is concave (variational principle). Since $F'=-\int J_i\langle h_{0i}\rangle_\lambda$, the integral $\int J_i\langle h_{0i}\rangle_\lambda$ cannot fall as $\lambda$ rises. Reversing the spin takes $\lambda$ from $-1$ to $1$ and leaves energy and stress alone. So $\int J_i\,[h_{0i}(+)-h_{0i}(-)]\ge0$. Insert A4. The double integral $\iint J\cdot J'/|x-x'|$ is positive because its transform is $4\pi/k^2$. For a source of size $L$ it grows as $L^5$ at fixed current density. Local and finite-range terms grow as $L^3$, so they cannot change the sign as $L\to\infty$, with the density lowered to keep the field weak. $\square$

It holds for any interaction strength inside the medium and at any temperature. A numerical check on 400 random finite media found no violation. The same argument with $T^{00}$ gives $U\ge0$. **So stability explains attraction, and the same stability gives the wrong sign for frame dragging.**

**Consequence.** $\alpha_1\le-4(1+\gamma)$. If such a medium bends light by a fraction $x=(1+\gamma)/2$ of Einstein's amount, it must show a preferred frame effect $\alpha_1\le-8x$, with no second coefficient. The conformal scalar ($x=0$) and section 1 ($x=1$) sit on the bound.

**Mixed case (conditional).** Let an Einstein tensor carry a share $1-\epsilon$ of $G$ and such a medium $\epsilon$, massless, unscreened and unmixed. Then $\epsilon(1+\gamma_m)\le-\alpha_1/4$ and $\epsilon(1-\gamma_m)=1-\gamma$. Adding them removes $\gamma_m$. With Cassini's $\gamma-1=(2.1\pm2.3)\times10^{-5}$ at two sigma, $\epsilon\le1.7\times10^{-5}$ using the pulsar $\hat\alpha_1$, or $2.5\times10^{-5}$ using the lunar limit $10^{-4}$ (Will, Table 4). Treating the pulsar's strong-field $\hat\alpha_1$ as $\alpha_1$, and taking the preferred frame as the microwave background, are assumptions.

**What Einstein's theory does instead.** There $h_{0i}$ multiplies a constraint, $\partial_j\pi^{ij}=-\tfrac12J_i$. The source changes which states are allowed. The constrained momentum costs $16\pi G(\pi_{ij}\pi^{ij}-\tfrac12\pi^2)=+8\pi GJ^2/k^2$, which is positive. This reproduces the coefficient $-4$ exactly (checked). It is the gravitational version of Gauss's law making like charges repel.

**Escapes.**
1. *A constraint.* Matter must then carry the charge of that constraint. It is a defect of the same medium, not an outside probe.
2. *A negative-energy $h_{0i}$.* No ground state.
3. *A driven medium.* A viscous fluid dragged round by a spinning body has the right sign and shape, but it takes away angular momentum. A3 fails.
4. *A local $J^2$ term with a huge coefficient.* A massive vector does this: like charges repel for $r\ll1/m$ (script, part 3). The coefficient must be at least of order $G\ell^2$, with $\ell$ the largest scale where frame dragging is seen. That is a constraint in all but name.

**Prior work.** We found no earlier statement of the inequality in arXiv abstract searches and three web searches on 29 December 2026 (frame dragging, gravitomagnetism, emergent gravity, linear response, Gauss law). That is a shallow search. Nearest is [Marolf, 1409.2509v1](https://arxiv.org/pdf/1409.2509v1): nonlinear gravity whose energy is a boundary flux cannot emerge from locally defined fields without freezing the bulk. That is a different statement, about nonlinear theories, and it leaves linear gravitons alone. [Barceló et al., 2108.06582v2, §IV](https://arxiv.org/pdf/2108.06582v2) dispute how far it reaches. The sign itself, that parallel mass currents repel, is in [Costa & Natário, 2109.14641v2, §2.3](https://arxiv.org/pdf/2109.14641v2).

## 3. Other escapes

**Derivative (disformal) coupling**, $\tilde g=A^2(\varphi)\eta+D\,\partial\varphi\,\partial\varphi$.
- *No background gradient.* The light cone changes at order $D(\nabla\varphi)^2\sim M^2$. Tuning $D=1.6\times10^{24}$ m² gives the right bending at the solar limb and 0.11″ in place of 0.88″ at two solar radii. **FALSE** as an explanation.
- *Constant background gradient $b_\mu$, constant $D$.* The linear term $D(b_\mu\partial_\nu\delta\varphi+b_\nu\partial_\mu\delta\varphi)$ is a pure coordinate change with $\xi_\mu=Db_\mu\delta\varphi$. **PROVED**, and the linear curvature vanishes in the script. A steadily rolling field does not help at first order.
- *$D$ depending on $\varphi$.* This leaves $D'\delta\varphi\,b_\mu b_\nu$, which is not a coordinate change. It is section 1 again, with $u\propto b$, and meets the theorem.
- With an Einstein tensor added, [Ip, Sakstein & Schmidt, 1507.00568v3](https://arxiv.org/pdf/1507.00568v3) find that preferred-frame limits push the disformal scale above about 100 eV.

**A tensor order parameter.** [Kraus & Tomboulis, hep-th/0203221v1, §3](https://arxiv.org/pdf/hep-th/0203221v1) let a symmetric tensor condense. Six broken Lorentz generators give six massless modes, two of them gravitons. The Einstein kinetic term arises because their fermion loop has an invariant cutoff and a minimal coupling. Both are **inputs**. For a general Lorentz-invariant exchange $(T\cdot T-aT^2)/k^2$ we get $\gamma=a/(1-a)$ and $\alpha_1=0$. The naive kinetic term ($a=0$) bends light half as much. A massive spin-2 has $a=\tfrac13$, $\gamma=\tfrac12$. Only $a=\tfrac12$ passes. Here $h_{0i}$ has the Einstein sign for every $a<1$, so by the theorem it is a constraint or a ghost. Loops leave direction-dependent graviton speeds. [Carroll, Tam & Wehus, 0904.4680v1, Eq. 48](https://arxiv.org/pdf/0904.4680v1) limit the slow side to $2\times10^{-15}$ using cosmic rays. [GW170817, 1710.05834](https://arxiv.org/pdf/1710.05834) gives $-3\times10^{-15}$ to $+7\times10^{-16}$. [Berezhiani & Kancheli, 0808.3181v1, §5](https://arxiv.org/pdf/0808.3181v1) say universal coupling is not guaranteed at the cutoff and hope for it at long range.

**An induced Einstein term.** Give all matter one metric with no dynamics of its own and a covariant cutoff $\Lambda$. One loop then gives
$$\frac1G=\frac{\Lambda^2}{12\pi}\Big[\sum_{\rm scalars}(1-6\xi)+N_{\rm Weyl}-4N_{\rm vector}\Big].$$
We confirmed the three coefficients from exact spectra on a four-sphere. The formula is **KNOWN**: [Visser, gr-qc/0204062v1, Table 1](https://arxiv.org/pdf/gr-qc/0204062v1) and [Larsen & Wilczek, hep-th/9506066v1, Eq. 3.20](https://arxiv.org/pdf/hep-th/9506066v1). The Standard Model count is $4+45-48=+1$, so $\Lambda=7.5\times10^{19}$ GeV. A conformal Higgs coupling ($\xi=\frac16$) gives $-3$ and *repulsion*. So the sum is delicate, and the sign of gravity depends on the regulator and on $\xi$. It explains the size of $G$ once $\Lambda$ is given. It does not explain the metric, the light cone, universality or the tiny cosmological constant. **This is the one place where oscillation does real work: the zero-point motion of every field in the vacuum fixes $G$. It is not the source's own motion.**

**A composite graviton.** [Carone, Erlich & Vaman, 1610.08521v2](https://arxiv.org/pdf/1610.08521v2) impose $T_{\mu\nu}=0$ on $N$ scalars plus four "clock and ruler" fields. At large $N$ they find a massless spin-2 pole with Einstein's coupling, and the cosmological constant is tuned. Diffeomorphism invariance and the Minkowski signature of the ruler fields are inputs.

**An emergent constraint.** [Gu & Wen, 0907.1203v3](https://arxiv.org/pdf/0907.1203v3) build qubit models whose low-energy modes are helicity $\pm2$ only, in one model with $\omega\propto k$. A violated scalar constraint acts as a point mass. This is the only route here that does not begin with diffeomorphism invariance, and it satisfies escape 1. We found no derivation there of a shared light cone with ordinary matter, of equal coupling, or of the nonlinear theory.

## 4. Which step demands a massless spin-2 field?

| Step | Demands or assumes? |
|---|---|
| Light bends as measured | Demands more than a universal mass scaling. Does **not** demand spin 2 (section 1) |
| Frame dragging has Einstein's sign | With the theorem, **demands** that $h_{0i}$ be constrained, negative-energy or driven |
| Observed waves are tensor modes at light speed | Demands a tensor mode, by observation |
| $\alpha_1\approx\alpha_2\approx0$ | Demands near Lorentz symmetry. Extra fields survive: Einstein-aether theory has $\gamma=\beta=1$ and tunable $\alpha_{1,2}$ ([Foster & Jacobson, gr-qc/0509083v2, Eqs. 8–11](https://arxiv.org/pdf/gr-qc/0509083v2)) |
| Weinberg's soft theorem | **Assumes** a massless helicity-2 particle and a Lorentz-invariant S-matrix. Then derives equal coupling ([Porrati, 0804.4672v3, §2](https://arxiv.org/pdf/0804.4672v3)) |
| Weinberg–Witten | Assumes a Lorentz-covariant conserved $T_{\mu\nu}$. It forbids and supplies nothing |
| Nonlinear completion | **Assumes** a free massless spin-2 field coupled to all stress. Then gives Einstein's action ([Deser, gr-qc/0411023v3](https://arxiv.org/pdf/gr-qc/0411023v3)) |

*Evading Weinberg–Witten* (classes from [Jenkins, 0904.0453v2, §III](https://arxiv.org/pdf/0904.0453v2)). Einstein and induced gravity: the stress tensor is not gauge invariant. Kraus–Tomboulis: the vacuum is not Lorentz invariant, in their own words. Carone et al.: the total stress tensor vanishes. Gu–Wen: a lattice has no Lorentz-covariant stress tensor. Section 1 has no spin-2 mode, so the theorem never applies.

## 5. Decision table

I = input, D = derived, C = conditional.

| Mechanism | Mass proportionality | $1/r$ | Attraction | Universality | Light | Verdict |
|---|---|---|---|---|---|---|
| Common mass scaling (G45) | D, stress balance | I massless | D | I | D: none | Excluded, bending |
| Disformal, constant $D$ | D | I | D | I | D: order $M^2$ | Excluded, bending profile |
| Scalar plus clock direction | D, all orders if static | I | D | I | I | Excluded, $\alpha_1=-8$, no frame dragging, waves |
| Any equilibrium medium (A1–A4) | C | I gapless | D, stability | I | free $\gamma$ | Excluded as all of gravity. Share $\lesssim2\times10^{-5}$ (C) |
| Condensed tensor | D, conserved $T$ | D, massless modes | I, sign of kinetic term | I at two derivatives | D given the kinetic term | Survives as Einstein plus small violations |
| Induced Einstein term | D | D if vacuum energy is tuned | C: spectrum, $\xi$, regulator | I, one metric | I, one metric | Survives as an account of $G$'s size |
| Composite, $T_{\mu\nu}=0$ | D | D at large $N$, tuned | D in the model | I, symmetry | I | Survives as a toy model |
| Emergent constraint (qubits) | not shown | C | not shown | not shown | not shown | Open. Best place to look |

## 6. What happens to the source's internal frequencies?

- **All surviving tensor mechanisms.** The source enters only through its conserved $T_{\mu\nu}$. At fixed total energy, momentum and spin, the monopole that sets $GM(1/a-1/b)/c^2$ does not contain the internal frequencies. They return only through changed multipoles and tides, through waves from a changing quadrupole, and through curvature-squared terms of microscopic range. A radial mode does nothing outside.
- **Condensed tensor.** Add direction-dependent corrections, limited near $10^{-15}$ in graviton speed. They depend on motion relative to the condensate, not on the source's spectrum.
- **Induced term.** Frequencies of *vacuum* fields set $G$ for every body alike. Changing one body's internal frequencies does not change it.
- **Section 1, for contrast.** The 25 kHz benchmark mode would shake clocks at 0.2 m by about $8\times10^{-41}$ if this excluded theory carried all of gravity. The static shift is still set by total energy alone.

So the oscillation hypothesis explains no static coefficient of the surviving theories, except in the vacuum form of the induced term.

**What would change this.** (i) A loophole in A1 or A2: a local, stable medium with matter as an outside probe and Einstein-sign frame dragging. (ii) A qubit-type model in which matter and light are defects of one constrained medium and share a derived light cone.

**Open question.** In a medium with an emergent momentum constraint, does making matter the charge of that constraint force equal coupling for all species, without first assuming Lorentz symmetry?
