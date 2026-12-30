# Route C: can a quantum state set the rate of time?

D263 · 29 December 2026 · Claude Code agent, route C. No specialist has checked this.

**Short answer.** No, not as a mechanism. Any lump made by acting inside a region leaves the state outside exactly as it was. So a clock's own state at distance $r$ can't show $GM/rc^2$. The coupling has to be there first. The equal-energy test then separates three things people call "gravity from entanglement". Entropy fails it, relative entropy fails it, and modular energy passes. One small argument may be useful to specialists. It closes a gap that Jacobson left open in 2015, at the price of one stated premise.

## 1. The kill test

**C1. PROVED (one line).** Let a lump be made by any operation inside region $A$. Region $B$ is spacelike to $A$. Operators in $B$ commute with the operation, so every average in $B$ is unchanged. The state on $B$ fixes its modular flow, so that flow is unchanged too. This holds for any energy, any inner spectrum, pure or mixed. The shift at $r$ is zero, not $GM/rc^2$.

- *If the region holds both lump and clock.* For a unitary $U$ in $A$, the new flow is $\mathrm{Ad}U\,\sigma_t\,\mathrm{Ad}U^*$. A clock operator flows as before until the flow carries it into the lump.
- *Way out: the lump wasn't made locally.* Its field may be correlated with it. For a massless scalar with a weak bump $\tfrac12\lambda\phi^2$ at the origin, first order gives $\delta\langle\phi^2\rangle=-\lambda/(32\pi^3r^3)$. That is the wrong power, and it depends on the bump's response, not its energy.
- *Way out: gravity forbids such operations.* True, because its constraint ties mass to the outside field. But that puts the constraint in.

**C2. The algebra doesn't help. PROVED from a KNOWN theorem.** [Connes and Rovelli](https://arxiv.org/abs/gr-qc/9406019) (section 4.3) offer a flow that doesn't depend on the state, only on the algebra. The part common to all states can't know about $M$. The rest is inner and depends on the whole state, not just its energy. Neither part singles out $M$.

**Tolman's law needs the metric. KNOWN.** [Rovelli and Smerlak](https://arxiv.org/abs/1005.2985) (section III) assume the flow follows a Killing field, then divide by proper time. The metric supplies that. [Menicucci, Olson and Milburn](https://arxiv.org/abs/1108.0883) get a Tolman-like rule with no metric, but for "arbitrary choices" of each part's temperature. Only $H/T$ is fixed for each part, so no rate is predicted. [Chua](https://arxiv.org/abs/2407.18948) argues that thermal time needs dynamics first.

## 2. Equal energy, different insides

Can thermal time work once gravity's coupling is in? Take [Castro Ruiz, Giacomini and Brukner](https://arxiv.org/abs/1507.01955), eq. (4): $H=H_L+H_C-GH_LH_C/(c^4r)$. The minus sign and $G$ are inputs. Put lump and clock in a joint heat bath.

- **The joint state** has the right clock rate for each lump energy, because it was built from $H$.
- **The clock's own state** doesn't. For a two-level clock with energy gap $\hbar\omega$, let $g=G/(rc^4)$. Then

$$\frac{\omega_{\rm mod}}{\omega}=1-g\langle E\rangle-\tfrac12\,\beta\hbar\omega\,g^2\,\mathrm{Var}(E)+\dots,\qquad \mathrm{Var}(E)=k_BT^2C .$$

The real mean rate stops at $1-g\langle E\rangle$. PROVED by expanding $\ln Z_L$, and confirmed in `c_rates.py`. So two lumps of equal mean energy, one in a heat bath and one with sharp energy, give equal real rates but different modular rates. The gap is

$$\left|\frac{\Delta\omega}{\omega}\right|=\frac{\hbar\omega\;C\,T\;G^2}{2r^2c^8}.$$

| 1 kg of iron, 300 K, 0.1 m | Size |
|---|---|
| Ordinary slowing, $GM/rc^2$ | $7\times10^{-27}$ |
| Second-order gap, clock at $\hbar\omega=k_BT$ | $2\times10^{-102}$ |
| Same, 1 eV clock | $7\times10^{-101}$ |

This can't be measured. The point is one of principle: a part's own state gives its "Hamiltonian of mean force", which isn't what drives it.

**Does this refute thermal time?** It refutes one reading: that each system's own state sets its clock rate. Out of equilibrium it fails at zeroth order. Two identical atoms with different populations tick alike but have different modular rates. The global reading survives in equilibrium, where it returns the Hamiltonian you put in.

[Smith and Ahmadi](https://arxiv.org/abs/1904.12390) and [Castro Ruiz and others](https://arxiv.org/abs/1908.10165) use a constraint, not modular flow. The clocks' coupling is given, not derived.

## 3. Entropy, relative entropy or energy?

For a ball in vacuum, modular energy splits exactly: $\Delta\langle K\rangle=\Delta S+S_{\rm rel}$. For conformal matter $\langle K\rangle$ is a weighted integral of energy density. `c_sources.py` puts three sources of equal $\langle K\rangle$ in the same 10 sites:

| Source | $\Delta S/\langle K\rangle$ at $\langle K\rangle=0.1$ | at 10 |
|---|---|---|
| Coherent, or squeezed on sites inside | 0 | 0 |
| Random kicks (a mixture of coherent states) | 0.53 | 0.11 |

(NUMERICAL. The rest is $S_{\rm rel}$. The coherent zero is KNOWN: [Varadarajan](https://arxiv.org/abs/1602.00106).)

So neither $\Delta S$ nor $S_{\rm rel}$ alone can be what gravity answers to, if equal energies must pull equally.

**This matters for a recent paper.** [Dorau and Much](https://arxiv.org/abs/2510.24491) (Physical Review Letters, 2026) set area change proportional to relative entropy, for coherent states. They restrict themselves to those, fairly, and expect the derivation "to also extend to possibly noncoherent states". It can't extend with relative entropy alone. In our chain the random source has the same modular energy as a coherent one but only 0.47 of its relative entropy at $\langle K\rangle=0.1$. Adding the entropy change back, as in the split above, fixes it. [Mohan and Thorlacius](https://arxiv.org/abs/2606.10924), eq. (2.28), already keep a separate entropy term, so the general point is KNOWN in substance.

**If entropy itself were the source.** Heat adds $\Delta S\propto R^3$ in a ball, but curvature removes area as $R^4$. So one metric can't match both across balls larger than the thermal length (8 µm at 300 K) and smaller than the curvature scale. At one fixed $R$, a small centred lump would miss a fraction $\hbar s/(\pi cR)$ of its pull, where $s$ is entropy per kilogram. Textbook entropies for aluminium and iron (source not opened) differ enough that the lunar limit $3.9\times10^{-14}$ is met only for $R\gtrsim0.1$ mm.

**The first-law regime isn't ordinary matter.** A kilogram in a 1 m ball has $\langle K\rangle\approx9\times10^{42}$. Its heat entropy is $4\times10^{25}$. Flat matter at iron's density reaches $\langle K\rangle=1$ in a ball of only 2 pm.

## 4. The clean way out

[Jacobson](https://arxiv.org/abs/1505.04753) (section VI) says his argument covers first-order changes. Coherent states carry energy with no entropy change, so Einstein's equation "does not appear to follow from it in all generality" unless the hypothesis is strengthened. Varadarajan calls this open. [Casini, Galante and Myers](https://arxiv.org/abs/1601.00528) (section 3) suggest it may cover only linear variations.

> **Correction by the lead, after a [referee's report](C3-REFEREE.md).** C3 is too strong as worded below. It also needs $\Delta\langle K\rangle$ to be finite: "every state with finite relative entropy" is **FALSE**. The mixtures only go one way from the vacuum, and at a maximum of entropy that gives an inequality, as Jacobson says himself. So premise 3 strengthens his hypothesis, and "closes the gap" is wrong. The conclusion is already implied by [Jensen, Sorce and Speranza](https://arxiv.org/abs/2306.01837) (eq. 5.46 and section 6.1). On Dorau and Much, the fair wording is that relative entropy alone can't extend to states whose entropy changes. The text below is kept as first written. **Parked.**

**C3. PROVED, given these premises. Not refereed.**

1. The mean area change at fixed volume is a function $F(\omega)$ of the ball's state alone.
2. Toss a coin, then prepare $\omega$ or the vacuum $\omega_0$. The mean area is the average of the two.
3. Total entropy is stationary at the vacuum along every such mixture.

Then for **every** state with $S_{\rm rel}(\omega\|\omega_0)<\infty$, coherent ones included, $F(\omega)=-4G\hbar\,\Delta\langle K\rangle_\omega$ (with $c=1$).

*Proof.* Let $\omega_\epsilon=(1-\epsilon)\omega_0+\epsilon\,\omega$. By 1 and 2, $F(\omega_\epsilon)=\epsilon F(\omega)$. Donald's identity gives
$$\epsilon S(\omega\|\omega_0)=\epsilon S(\omega\|\omega_\epsilon)+(1-\epsilon)S(\omega_0\|\omega_\epsilon)+S(\omega_\epsilon\|\omega_0).$$
So $0\le S(\omega_\epsilon\|\omega_0)/\epsilon\le S(\omega\|\omega_0)-S(\omega\|\omega_\epsilon)$. Relative entropy is lower semicontinuous, so the right side goes to 0. Hence $\Delta S(\omega_\epsilon)=\epsilon\Delta\langle K\rangle_\omega+o(\epsilon)$. Premise 3 then gives the result. ∎

**What it does.** Equal modular energy gives equal pull for any insides, with no second-order correction. Einstein's *source* term becomes exact for finite excitations. Every such state has lower total entropy than vacuum, by exactly $S_{\rm rel}$.

**What it doesn't do.** The geometry is still linearised. Premise 1 already says one rule covers all matter. For non-conformal matter $\langle K\rangle$ isn't just energy: [Speranza](https://arxiv.org/abs/1602.01380) finds terms that win in small balls when the deforming operator's dimension is at most $d/2$. Finite terms quadratic in $\langle O\rangle$ no longer matter, but terms linear in it do. We found no earlier version of C3, but the search was light: arXiv, INSPIRE citations of Varadarajan and of Dorau and Much, a web search, Zenodo titles.

## 5. What survives for ordinary matter

| Ingredient | Status without holography |
|---|---|
| Vacuum looks thermal to boosts | Survives. KNOWN. Needs a Lorentzian metric |
| All energy counts equally | Survives through C3, given one rule for all matter |
| Entropy per area is finite and the same for everything | INPUT |
| Area must respond to restore balance | INPUT. This is the gravity |
| $G=1/(4\hbar\eta)$ | Restates the area density $\eta$. That is route D's question |
| Geometry from the state itself | Partly. [Cao and Carroll](https://arxiv.org/abs/1712.02803) need seven assumptions, including area from mutual information and Lorentz invariance |
| Derived rather than assumed | Only for holographic states: [Faulkner and others 2013](https://arxiv.org/abs/1312.7856), [2017](https://arxiv.org/abs/1705.03026). Ordinary matter enters as bulk fields ([Swingle and Van Raamsdonk](https://arxiv.org/abs/1405.2933)) |

So entanglement explains *what* gravity couples to. It doesn't explain *why* anything responds. Attraction, $1/r$, light bending and dragging all come from the assumed response plus Lorentz symmetry.

Not opened: Swanson 2021 (paywalled), Paetz's thesis, Casimir–Polder. Scripts: `c_sources.py`, `c_rates.py`.

**What it leaves open.** Does C3 survive at second order in the geometry, where gravitons enter and our [Gravity 37](../most-entangled/README.md) found that the choice of fixed volume matters?

## Verdict

**Dead** as a mechanism for clock rates. **Alive, small** as a repair to entanglement equilibrium (C3).

**Chance that a further round gives something specialists would use: 20 out of 100**, all of it from C3 and the relative-entropy point.

**Best next calculation.** A fresh referee tries to break C3, with a full prior search. Then test premise 2 at second order, using graviton states at fixed spacetime volume.

**What would change my mind.** A state built with no coupling that depends on $M$, whose modular flow far away shifts as $M/r$ whatever the lump is made of. Or a reason, from matter alone, why the area must respond.
