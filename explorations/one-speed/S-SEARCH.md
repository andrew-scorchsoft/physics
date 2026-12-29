# Is "gravity forces one top speed" already published?

D268 · 29 December 2026 · Claude Code agent, searcher (route S). No specialist has checked this.

**Short answer.** Yes. The conditional statement is KNOWN, by three separate routes (2000, 2017, 2020). The unconditional statement is FALSE. A published 2020 theory has two graviton modes and two matter light cones. It gets round the theorems by using a preferred time and an instantaneous field.

## The closest papers (all opened)

**1. Hertzberg and Sandora 2017, [1704.05071](https://arxiv.org/abs/1704.05071). This is our claim.**
- *Assumes:* translations and rotations in some frame, a massless spin-2 particle carrying a long-range force, and no "instantaneous action at a distance". Any dispersion relation $E_n^2=\tilde K_n(p)$ is allowed.
- *Method:* Weinberg's soft-graviton argument. It gives $g_n\,\partial\tilde K_n/\partial p=a\,p$ with $a$ shared by all particles (eq. 23).
- *Concludes:* $E_n^2=p^2c_g^2+m_n^2c_g^4$ for every particle (eq. 28). The graviton's speed "sets a universal speed limit".
- *Contrast:* photons alone allow a different $c_n$ for each species (eqs. 13-14).
- *Left open:* whether all higher interactions must be Lorentz invariant.

**2. Hertzberg, Litterer and Sandora 2020, [2005.01744](https://arxiv.org/abs/2005.01744).** They write the general two-derivative action, keep two modes, and demand a local tree-level exchange. Their eq. 91 is our case: two scalars with $c_1\neq c_2$. Its energy-momentum tensor can't be made both symmetric and conserved, so it can't be the source. [Part III](https://arxiv.org/abs/2008.06510) drops time translations too.

**3. Barbour, Foster and Ó Murchadha 2000, [gr-qc/0012089](https://arxiv.org/abs/gr-qc/0012089).** They start from spatial geometry only. A scalar with speed factor $C$ leaves terms proportional to $1-C$ (eq. 7.12), so "the Hamiltonian constraint will not propagate unless $C=1$". [Anderson and Barbour](https://arxiv.org/abs/gr-qc/0201092) cover several vector fields. [Anderson and Mercati 2013](https://arxiv.org/abs/1311.6541), section 4, states $c_{\rm grav}=c_\psi$ for each species, so all species agree.
- Anderson later [weakened this](https://arxiv.org/abs/0711.0285). It needs "simplicity" assumptions, and Einstein-aether theories break it. Constant-mean-curvature slicing is a separate consistent branch, which matters below.

**4. Pajer, Stefanyszyn and Supeł 2020, [2007.00027](https://arxiv.org/abs/2007.00027).** This does *not* cover our claim. It assumes that all particles "propagate at the same speed", then shows that a graviton forces cubic couplings to be Lorentz invariant. Different speeds are listed as future work. We found no follow-up that did it.

**5. Kostelecký 2004, [hep-th/0312310](https://arxiv.org/abs/hep-th/0312310).** Fixed backgrounds that break Lorentz symmetry explicitly clash with the Bianchi identities. Spontaneous breaking doesn't. [Bluhm and Yang 2021](https://arxiv.org/abs/2104.05879) show the clash can be avoided, because the lost symmetry frees extra metric components.

**6. Extra-mode escape.** [Blas, Ivanov and Sibiryakov 2012](https://arxiv.org/abs/1209.0464) let dark matter break Lorentz invariance by coupling it to a dynamical timelike vector. This adds light gravitational modes. [Kimpton and Padilla 2013](https://arxiv.org/abs/1301.6950) find that non-relativistic matter sources the extra Hořava mode.

**7. Khoury, Miller and Tolley, [1305.0822](https://arxiv.org/abs/1305.0822).** Two spatially covariant modes lead back to general relativity, but in vacuum. Matter is left for later.

## The counterexample: two modes and two matter speeds

**De Felice and Mukohyama 2020, [2011.04188](https://arxiv.org/abs/2011.04188).** Section II.D gives the total action $I_g+I_{\rm sm}[g]+I_{\rm dm}[g^{\rm eff}]$ (eq. 41), where

$$g^{\rm eff}:\quad -\frac{N^2}{f_1^2}dt^2+\frac{\gamma_{ij}}{f_0}(dx^i+N^idt)(dx^j+N^jdt).$$

$f_0,f_1$ are "arbitrary positive functions". The dark matter can be "an arbitrary model… with a covariant action". They state that gravity keeps two modes. The fluids they test show no ghost or small-scale instability.

Setting $ds_{\rm eff}^2=0$ gives

$$\frac{c_{\rm dm}^2}{c^2}=\frac{f_0}{f_1^2}.$$

So the two light cones differ unless $f_0=f_1^2$. We found no remark about this in the paper, which studies fluids.

**A surprise.** Their eq. 104 is $G_{\rm eff}/G_N=f_0/f_1^2$, the *same number*. Their weaker gravity for dark matter is a slower top speed for dark matter. A point particle shows why: expanding $-m\sqrt{N^2/f_1^2-v^2/f_0}$ gives a ratio of gravitational to inertial mass of $f_0/f_1^2$. In this class, two speeds means two rates of fall. (PROVED for constant $f_0,f_1$, by that one-line expansion. Unrefereed.)

**One matter speed, another for gravity:** [Aoki, Lin and Mukohyama 2018](https://arxiv.org/abs/1804.03902) and [Aoki and others 2018](https://arxiv.org/abs/1810.01047) get $c_T^2=f_1^2/f_0'$ (eq. 3.33) with two modes.

**Why the theorems miss it.** These theories fix a time slicing *before* adding matter. The energy constraint is then no longer a symmetry. [Aoki and others 2021](https://arxiv.org/abs/2103.15044) say such theories may evade uniqueness because an infinite-speed field gives a non-local interaction.

**My check** (symbolic, linear, flat space, scalar sector). Take energy flux $\partial_iQ$ and momentum density $\partial_iP$.
- Plain general relativity leaves the condition $k^2(P-Q)=0$, so two-speed matter is excluded.
- Adding a multiplier $\lambda$ that fixes the mean curvature gives $\lambda=Q-P$, up to normalisation. The determinant is $4M^2k^8$ (with $M=M_P^2$), with no $\omega$ in it, so there is no new wave. The mismatch is absorbed by an instantaneous field.

**Health warning.** [Jacobson and Pulakkat 2025](https://arxiv.org/abs/2508.03106) study the closely related constant-mean-curvature theory, with ordinary matter. When the mean curvature varies in time, a collapsing shell leads to "a failure of the Cauchy problem". Nobody we found has tested the two-speed version this way.

## What is covered

| Paper | (a) Matter | (b) Loops | (c) Approximate | (d) Instantaneous sector |
|---|---|---|---|---|
| 1704.05071 | Any external particle, any spin | No. Leading soft pole only | No. Says "must be exact" | Excluded by assumption |
| 2005.01744 | General source; scalar and point-particle examples | No, tree | No | Excluded by assumption |
| gr-qc/0012089, 0201092, 1311.6541 | Scalars, photons, Yang-Mills. Dirac fields shown to fit, not forced | No, classical | No | Appears as the slicing branch |
| 2007.00027 | Massless particles | No, tree | No | No. One speed assumed |
| hep-th/0312310 | Fermions, photons, scalars | No | No | No |
| 2011.04188 | Any covariant dark matter | No | n/a | **Yes: the counterexample** |

On loops, [1810.01047](https://arxiv.org/abs/1810.01047) says Lorentz violation passed to matter by graviton loops "could also be studied further". In Hořava gravity, which has an extra mode, [Coates and others 2018](https://arxiv.org/abs/1805.10299) find that a scalar and a photon split in speed by an amount growing as a power of the cutoff. On approximate symmetry, [Anber and others 2009](https://arxiv.org/abs/0911.4123) bound small violations at about $10^{-20}$ of gravity's strength, but don't treat two speeds.

## Known and open

| Statement | Status |
|---|---|
| Two modes + local + long-range force ⇒ one speed, the graviton's | KNOWN, tree level |
| The same from closing the constraints, for simple bosons | KNOWN, classical |
| The same with no locality or slicing condition | FALSE |
| Two modes and two matter speeds exist | KNOWN as an action (2011.04188). We found no earlier note that its light cones differ |
| Two speeds with extra modes | KNOWN |
| Loops in the two-mode, two-speed theory | Open: nothing found |
| Nearly exact consistency: how big a mismatch, at what scale? | Open: nothing found |
| Collapse and black holes with two speeds and two modes | Open: nothing found |

**For the lead's guess.** Part 1 is right only with "no instantaneous action" added. Part 2 needs a third outcome. A mismatch needn't wake a new *wave*. It can wake a new *instantaneous* field instead.

**Searched:** arXiv API, INSPIRE citations of 24 papers to December 2026 (titles read), Zenodo public records and the web. The latest papers citing 1704.05071 include [2611.40160](https://arxiv.org/abs/2611.40160), which stays with Poincaré symmetry. **Not opened:** Hojman-Kuchař-Teitelboim 1976 and Teitelboim 1980, seen only through Anderson.

## Verdict

**Known.** Don't prove part 1. Cite it.

**Chance a further round here gives something specialists would use:** 5 in 100 for the consistency claim, about 20 for the loophole.

**Best next calculation:** the one-loop change in $c_{\rm dm}/c$ in the two-mode theory with constant $f_0,f_1$. Does the ratio run towards 1, stay put, or need tuning at the cutoff?

**What would change my mind:** a proof that the slicing theories fail once two speeds are present, with matter that isn't just a fluid. The one-speed result would then need no locality assumption.
