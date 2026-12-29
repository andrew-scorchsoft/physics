# Trying to break the frame-dragging inequality

D259 · 29 December 2026 · Claude Code agent, hostile referee and model builder. No specialist has checked this.

**Order of work.** I made all the attacks in sections 1 and 2 and ran the scripts before opening `LIGHT.md`. I then read it (section 3). Scripts: `break_linear.py`, `break_flip.py`, `break_aether.py`.

**Verdict.** The algebra of the inequality stands, given its assumption A4. The headline does not. "Whatever the interactions inside the medium" is **FALSE**: a stable, local, isotropic medium with matter as an outside probe and a $1/r$ field gave Einstein-sign dragging of a small gyroscope by a big body. The list of four escapes is also **FALSE** as a complete list. The PPN form is doing the work that the headline gives to stability. The exclusion survives if it is restated and uses more than frame dragging data.

Sign convention: $E_{\rm int}=-\tfrac12\int J\chi J$ with $\chi\ge0$. "Wrong sign" means the claim's sign. "Einstein sign" is the opposite one.

## 1. Countermodels

### 1a. The flipping medium (broke it)

$$E=\tfrac12|\nabla\sigma|^2+\tfrac\lambda4(\sigma^2-1)^2-\delta\,\sigma+\tfrac12\sum_i|\nabla A_i|^2+\varepsilon\rho\,\sigma-\sigma A_iJ_i .$$

Here $h_{0i}=\sigma A_i$ and $h_{00}\ni-2\varepsilon\sigma$. Both are operators of the medium, and matter couples linearly to both. All kinetic terms are positive. The energy is bounded below, because $\sigma^2$ from integrating out $A$ loses to $\sigma^4$.

A dense body of radius above about $3T/2(\varepsilon\rho-\delta)$, with $T$ the wall tension, flips $\sigma$ to near $-1$ inside itself. That is the true ground state, not a metastable one. A small gyroscope cannot flip it. So a big body sources $-A$ and a small probe reads $+A$. **NUMERICAL**, spin energy over its value in an ordinary medium (model units, $48^3$ lattice):

| Pair | $\sigma$ inside each, ground state | Spin energy / ordinary |
|---|---|---|
| big source, small probe | $-1.14$, $+0.81$ | $-0.69$ (Einstein sign) |
| two small probes | $+0.81$, $+0.81$ | $+0.88$ |
| two big bodies | $-1.14$, $-1.14$ | $+0.55$ |

The magnitude is a free coupling. The shift of clocks inside the big body, $2\varepsilon$, can be tiny, because a larger body needs a smaller push to flip.

*What it cannot do.* Its long-range charge is a product $s_as_b$ with $s=\pm1$. Like bodies always get the wrong sign. Among any three bodies, two are alike. So Sun, Earth and Moon cannot all be Einstein-like, nor can two neutron stars. A like pair behaves as $\alpha_1=-16$. In [Will, 1403.7377v1](https://arxiv.org/pdf/1403.7377v1), Eq. 64, the term $\tfrac16(2\alpha_1)\eta$ then changes the periastron factor from $1$ to $-0.33$ for equal masses. That is a weak-field estimate for the double pulsar, not a fit.

### 1b. An anisotropic medium (broke the Gravity Probe B inference)

Take $E=\tfrac12\sum_i[(\partial_xA_i)^2+(\partial_zA_i)^2+s(\partial_yA_i)^2]-A\cdot J$. It is linear, stable, gapless and falls exactly as $1/r$. Put the Earth's spin along $z$ and a polar orbit in the $xz$ plane.

**PROVED.** The Green function is $1/(4\pi\sqrt s\sqrt{x^2+z^2+y^2/s})$. The orbit average of $-(\partial_x^2+\partial_y^2)$ on it, over its $s=1$ value, is
$$\frac{2}{s^{3/2}}-\frac1{\sqrt s}\;<0\quad\text{for } s>2 .$$
It is $-0.19$ at $s=3$ and $-0.27$ at $s=6$, with a separate Fourier check giving the same sign. So one polar orbit cannot decide the sign without assuming isotropy. Averaged over node direction, the LAGEOS and LARES node rates keep the wrong sign in this model (+0.27 to +0.69 for $s=3$ to $12$). The satellites therefore kill it. I did not prove that no anisotropic medium passes both.

### 1c. A co-rotating cloud (broke it, unless equilibrium is defined more tightly)

Equilibrium beside a spinning body that can exchange angular momentum is $e^{-\beta(H-\Omega L)}$, not $e^{-\beta H}$ with a frozen current. Let a bound layer of the medium co-rotate and carry opposite charge under $A$. Its momentum density is $\eta J$ and its relative charge is $-\kappa$. The outside field is $(1-\eta\kappa)$ times the bare one. For $\eta\kappa>1$ a bare probe sees Einstein's sign, with an exact $1/r$ tail and no dissipation. Dressed on dressed gives $(1-\eta\kappa)^2\ge0$: like pairs again have the wrong sign.

The dragged viscous version has $v=\Omega\times r\,(R/r)^3$ and torque $8\pi\eta_vR^3\Omega$. The torque can be as small as we like while the profile stays the same, for a light medium. So "driven" does not mean "visibly dissipating".

### 1d. A curl coupling (a healthy, explicit form of the contact escape)

Let $h_{0i}=g(\nabla\times B)_i$, with $B_i$ positive fields of mass $m$. Then
$$\chi_T=\frac{g^2k^2}{k^2+m^2}=g^2-\frac{g^2m^2}{k^2+m^2}\ge0 .$$
Outside the body only the second term remains. It is a Yukawa field with Einstein's sign (**PROVED**; lattice $-0.79$ against exact $-0.76$ for $mr=0.5$). There is no constraint, gauge symmetry or ghost here, and it is second order and local.

*Cost.* Positivity needs a contact term $C\ge c/m^2$, where $c=16\pi G/c_0^2$ is Einstein's size and $c_0$ is light speed. That raises a body's inertia by the fraction $C\rho$. For $1/m=1.2\times10^7$ m this is $3\times10^{-8}$ at the Earth's density. Platinum and titanium would differ by about $8\times10^{-8}$. [MICROSCOPE, 2209.15487](https://arxiv.org/pdf/2209.15487) finds $[-1.5\pm2.3\pm1.5]\times10^{-15}$. So this escape is excluded by seven orders of magnitude, unless another term is tuned to cancel it (estimate, not a full model).

### 1e. A conserved charge that is not a gauge constraint (breaks the list)

Take $L=\tfrac12(\nabla\dot\varphi_i)^2+J_i\dot\varphi_i$ with $h_{0i}=\dot\varphi_i$. The equation of motion conserves $Q_i=J_i-\nabla^2\dot\varphi_i$ at each point. Start with $Q=0$ and spin the body up slowly. Then $\nabla^2h=J$, so $h=-\int J/4\pi r$: Einstein's sign, $1/r$, field energy $\tfrac12(\nabla h)^2\ge0$ (**PROVED**).

Matter enters linearly in the *Lagrangian*, the medium's states do not depend on matter, and $Q$ never relaxes. The lowest state over all $Q$ has $h=0$, so the claim's "ground state" fails. So does Hamiltonian linearity: $H$ contains a non-local $J^2$ term. The model is built by hand, and it is close in spirit to a constraint.

## 2. Attacks, one by one

| Attack | Result |
|---|---|
| Quadratic coupling, canonical against kinetic momentum | **Failed.** With $H=(p-mh)^2/2m$, the field obeys $Kh=J_{\rm kin}$ with $K\ge0$ the empty medium's stiffness. Same sign |
| $\rho v^2$ and $T^{ij}$ from spin | **Failed.** They are even in spin and drop out of the reversal |
| Broken time reversal, chirality, static flow | **Failed** for the reversible part. They add an $h_{0i}$ independent of spin, and a parity-odd part of $\chi$ that $\chi\ge0$ bounds |
| Meissner or topological response | **Failed.** Total static $\chi$ stays positive |
| Metastable state followed smoothly | **Failed.** A local minimum also has $\chi\ge0$. A stored current can have either sign, but nothing ties it to the spin |
| Gauge choice of $h_{0i}$ | **Failed** for steady currents. Curl of $h_{0i}$ is what gyroscopes see |
| Nonlinear medium | **Broke it** (1a) |
| Anisotropy | **Broke it** for one orbit (1b) |
| Medium co-rotating | **Needs an assumption** (1c) |
| Contact term | Listed escape, but wrongly described (1d) |
| "Only these four" | **Broke it** (1a, 1b, 1e) |
| Einstein plus medium | **Broke it** if they mix (below) |

**Mixed case.** For a separate medium simply added to Einstein's field, $\alpha_1\le4(1-\gamma)$ holds. It fails when the medium mixes with the metric. In Einstein-aether theory $\gamma=\beta=1$ and $\alpha_1=-8(c_3^2+c_1c_4)/(2c_1-c_1^2+c_3^2)$ ([Foster & Jacobson, gr-qc/0509083](https://arxiv.org/pdf/gr-qc/0509083), Eqs. 8, 10). Mode speeds and energy signs are in [Jacobson, 0801.1547v2](https://arxiv.org/pdf/0801.1547v2), Eqs. 4.1–4.3 and the text after 4.6. The point $c_i=(0.1,0.1,0,-0.09)$ has all squared speeds above 1, positive mode energies and $\alpha_1=+0.38$. In a uniform scan of $|c_i|<1$, 38% of the points passing these linear tests had $\alpha_1>0$. So **no general mixed inequality survives**.

One restricted form does. If tensor waves travel at light speed, $c_{13}=0$, then $\alpha_1=-4c_{14}<0$ for every healthy point. The formula is KNOWN ([Oost et al., 1802.04303](https://arxiv.org/pdf/1802.04303), Eq. 3.12). GW170817 gives $|c_{13}|\lesssim10^{-15}$. Whether this is general beyond aether theory is a question, not a result.

## 3. The proof in LIGHT.md, section 2

- **The concavity step is right.** I found no error in it.
- **A4 carries the conclusion.** The last step takes the source size $L\to\infty$ at low density with *the same* coefficient. That assumes one coefficient for all sizes, densities, pairs and directions. Model 1a breaks it: a dilute body does not flip. Model 1b breaks its isotropy. So "it holds for any interaction strength" is true only together with A4, and should say so.
- **A3 is ambiguous.** It should say: equilibrium of $H$ at frozen current, with no co-rotating part of the medium.
- **"A constraint in all but name" is FALSE** for escape 4. Model 1d has none.
- **The mixed bound** correctly says "unmixed". It must not be quoted for aether-type theories.

## 4. Is the data used fairly?

- [Gravity Probe B, 1105.3456](https://arxiv.org/pdf/1105.3456): $-37.2\pm7.2$ against $-39.2$ mas/yr. The sign is secure at five sigma, for one source, one spin axis and one orbital plane.
- [LARES and LAGEOS, 1910.09908](https://arxiv.org/pdf/1910.09908): $0.991\pm0.02$, with systematics quoted up to $0.04$. This fits one multiplier of Einstein's shape. It is a test of size given the shape.
- Both have the Earth as the only source and small probes. Neither tests like pairs, which is where the theorem is strong.
- If PPN form is granted, frame dragging is not the sharpest test. The bound needs $\alpha_1\le-8$ at $\gamma=1$. Lunar ranging gives $(-0.7\pm1.8)\times10^{-4}$ ([Shao & Wex, 1209.4503](https://arxiv.org/pdf/1209.4503), Eq. 1). That limit assumes a preferred frame. Dragging does not, so the two are complementary.
- [Murphy, Nordtvedt & Turyshev, gr-qc/0702028](https://arxiv.org/pdf/gr-qc/0702028) say the lunar orbit tests the same term to 0.1%. The Moon data should be cited with the satellites.

## 5. Strongest repaired statement

> Let $h_{\mu\nu}$ be operators of a separate stable medium, linear in the Hamiltonian, in equilibrium at frozen matter current. Suppose its long-range response is isotropic and has **one PPN coefficient for all bodies**. Then $4\gamma+4+\alpha_1\le0$, unless a contact term of at least $16\pi G\ell^2/c^2$ accompanies a $1/r$ law that ends at range $\ell$. Without the one-coefficient assumption, only like pairs are constrained: exchange of massless positive-energy fields gives two copies of the same dressed body the wrong sign.

The first sentence is **PROVED** in `LIGHT.md`, given A4. The like-pair sentence is proved here only for linear massless fields outside the bodies. There the charge matrix is $\sum_ng^n_ag^n_b$, which has non-negative diagonal entries.

For the data sentence I would write: "Frame dragging, preferred-frame limits, and lunar and binary pulsar orbits together exclude this class as the whole of gravity, if it has PPN form." Replace "every such equilibrium mechanism".

**Left open.** Can a body-dependent medium pass lunar ranging with Sun, Earth and Moon, where at least one pair must be alike? A fit would close 1a and 1c. I expect it to fail, but nobody has done it.
