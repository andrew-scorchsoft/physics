# Can matter's real energy and momentum be dressed to fit lattice gravity?

D260 · 29 December 2026 · Claude Code agent, constructor (route A). No specialist has checked this.

> **Correction by the lead, after a [referee's report](N-REFEREE.md).** The no-go stands with narrower wording. The text below is kept as first written.
>
> - **Safe wording:** *within these assumptions, finite-range lattice gravity with Einstein's fields alone closes exactly at order $\kappa^2$ only if matter's own charges generate exact boosts. Finitely many bands of free particles with bounded energy can't.*
> - **It doesn't exclude gravity that emerges only at long wavelength**, which is what most lattice models aim for.
> - Way out 2 ($1/r$ tails) is **FALSE**. The miss then never falls with distance.
> - Lemma 1 also assumes no field–matter mixing that is linear in matter at order $\kappa$. That is a real gap. Theorem 2 needs a self-adjoint boost and stable one-particle states. Theorem 4 excludes strictly local charges only.
> - The mathematics of Theorem 2 is **KNOWN**, and its use here is implied by earlier work: [Thacker](https://arxiv.org/abs/hep-lat/9809141), [Dittrich](https://arxiv.org/abs/1201.3840) and [Marolf](https://arxiv.org/abs/1409.2509).

**Answer.** It depends on which slow stretches the field's own part of the rules ignores.

- **Einstein's fields alone: no.** Energy and momentum on a lattice can't close as gravity needs. Exponentially small tails don't help. One extra vector in the mass rule doesn't help either.
- **Extra fields in all four rules: matter's part closes.** We built the dressing exactly, reaching two sites. The field's own energy is not included yet, so this isn't gravity.
- **Matter with its own interactions** has an earlier problem. The lattice must conserve total momentum density exactly, and generic ones don't.

## Set-up

The rules are $G_a(\xi)=L_a(\xi)+\kappa Q_a(\xi)+\kappa^2(\text{field}\times\text{matter})+\dots$, for $a=0..3$ and a smearing function $\xi$. $L_a$ is linear in the fields. $Q_0$ is matter's energy density, $Q_i$ its momentum density. We want $[G,G]=\kappa f\,G$. Fields enter as $\kappa h$, as when expanding Einstein's action. That is an assumption.

$\kappa^2\sim G$. So $[Q,Q]$ enters at the same order as Newton's force.

**Call $\xi$ silent if $L(\xi)=0$.** This is the standard deformation method ([Boulanger and others](https://arxiv.org/abs/hep-th/0007220) use its covariant form).

**Lemma 1 (PROVED).** For silent $\xi,\eta$, $[Q(\xi),Q(\eta)]=Q(f(\xi,\eta))$, with $f(\xi,\eta)$ silent. *Proof.* Take the matter-only part of $[G,G]$ at order $\kappa^2$. Dressings appear as $[L(\xi),\cdot]=0$. Corrections to $f$ multiply $L$, so they carry a field. ∎

So no dressing can touch the charges of silent functions.

| Fields | Silent functions | Charges that must close exactly |
|---|---|---|
| $h,\pi$ (Einstein) | constant and linear | energy, momentum, rotations, boosts |
| Plus a vector in the mass rule only | constant; rotations | energy, momentum, rotations |
| Plus fields in all four rules | constant | energy, momentum |

Lattice differences kill linear functions exactly, so the Leibniz rule isn't what fails here.

## (a) The no-go

Assume matter has a one-particle state that all the charges keep in the one-particle space, with energy $\omega(k)$ and momentum $P(k)$, where $P\approx k$ at small $k$. Tails must fall fast enough for boosts to make sense.

**Theorem 2, boosts (PROVED).** Einstein's fields can't close. *Proof.* Low energies fix $[K,P]=iH$ and $[K,H]=iP$ along one axis. So $e^{isK}(H\pm P)e^{-isK}=e^{\mp s}(H\pm P)$. The left side has constant norm. On a lattice $H,P$ are bounded here, so $H\pm P=0$. ∎ On a regular lattice this says $P'(k)=1$, which a periodic $P$ can't obey. The norm proof needs neither translations nor a single band.

**Theorem 3, rotations (PROVED, regular lattice, two or more dimensions, one spinless band).** Rotations and momentum alone can't close. *Proof.* Closure makes $\dot k=(P_2,-P_1)$ carry $P$ round rigidly. Then $\dot P=\dot k$, so $k-P$ is constant and each orbit is a circle of radius $|P|$. Take the largest $|P|$ in a plane. Circles through nearby points outside must enclose this one, so they have larger $|P|$. Contradiction. ∎

The tails that rescue exactly agreeing clocks in [R579](../exact-agreement/clock-free/REPORT.md) don't rescue this.

**Theorem 4, interacting matter (PROVED reduction).** Constants are silent in every row. So matter alone must conserve $\sum_xp_i(x)$ exactly. With Einstein's rules that sum is the total energy current. Free fields manage it. For spin-½ XY and XYZ magnets in two or more dimensions, [Shiraishi and Tasaki](https://arxiv.org/abs/2412.18504) (Theorem 2.1) prove nothing wider than two sites is conserved, up to half the lattice. A nearest-neighbour energy current is three sites wide. Exponential tails aren't covered. NUMERICAL, eight-site rings, range up to three: tilted Ising and tilted XYZ conserve only $H$. The free Ising ring has four such charges.

**Where Leibniz bites.** If $f$ doesn't depend on the fields, a finite-range, translation-invariant bracket with one rule per site on a line is zero.

*Proof.* Write $[p_a,p_b]=g(a,b)\,p_{ab}$ with $a,b$ phases and $g$ a Laurent polynomial. Let $N>0$ be the top power of $b$, with coefficient $g_N(a)$. The $c^{2N}$ part of Jacobi's identity is $(a^N-b^N)g_N(a)g_N(b)=0$. So $N\le0$. Likewise the lowest power is $\ge0$. Then $g$ is constant and antisymmetric. ∎

For many rules per site, [Gubarev and Kolesnikov](http://semr.math.nsc.ru/v11/p759-770.pdf) (2014, in Russian, KNOWN) show every semisimple case is an on-site algebra, as in Yang–Mills theory. The older cousin is [Kato, Sakamoto and So](https://arxiv.org/abs/0803.3121): no local lattice difference obeys Leibniz with finitely many flavours.

## (b) What can be built

**First order in $\kappa$, all fields: yes (PROVED by exact identity).** Take $H=\frac12\sum[\pi^2+(\Delta\phi)^2+m^2\phi^2]$, with energy density $\rho$ shared evenly between bonds. Let $\phi_i=\Delta_i\phi$, forward from $x$. Then

$$p_i=-\tfrac12(\pi_x+\pi_{x+i})\phi_i,\qquad T_{i\ne j}=\tfrac14\big[\phi_i(x)+\phi_i(x{+}j)\big]\big[\phi_j(x)+\phi_j(x{+}i)\big],$$
$$T_{ii}=\tfrac12\pi^2-\tfrac12m^2\phi^2+\tfrac12\phi_i(x)\phi_i(x{-}i)-\tfrac14\sum_{j\ne i}\big[\phi_j(x)^2+\phi_j(x{-}j)^2\big].$$

$T$ is symmetric, $\dot\rho=-\Delta\!\cdot\!p$ and $\dot p_i=-\Delta_jT_{ij}$ exactly. Staggered linear gravity accepts it, and all four rules are conserved. Exact integer check in three dimensions: [`a_dress_stress.py`](a_dress_stress.py). So energy can source linear lattice gravity while matter moves. Matter doesn't feel the pull yet.

**Second order, extra fields in every rule: matter's brackets close (PROVED).** Give each rule a full Gauss law, $L_a=\partial_iE^a_i$, with partner $A^a_i$. Besides Einstein's fields this needs a vector and an antisymmetric tensor.

*Proof.* Total energy and momenta commute for free matter. So $\{Q_a(x),Q_b(y)\}$ sums to zero over $x$ and $y$. A local lattice expression that sums to zero is a lattice divergence. So $\kappa^2A^b\!\cdot\!X^{ab}$ cancels it, with $f=0$. ∎

We built $X$ in one, two and three dimensions. No bracket fails, in exact arithmetic, and the reach is two sites ([`a_dress_dressing.py`](a_dress_dressing.py)). This is the loophole in A-THEOREM section 5, made explicit: extra fields act as a reference medium.

**Not shown.** The field does work on matter, so its own energy and momentum must join the rules at this same order. We haven't checked that they close, or that the result stays bounded with the right forces. With plain $E^2$ energy, energies repel.

## (c) Closing nearly

For the simplest field, $\omega^2=m^2+4\sin^2(k/2)$ and $P=\sin k$. The miss is $\delta=P'(k)-1=\cos k-1\approx-(ka)^2/2$. The algebra behind it is KNOWN: it is a quantum-deformed Poincaré algebra ([Bonechi and others, 1992](https://arxiv.org/abs/hep-th/9201002)).

- **Longer range helps slow matter.** Reach $R$ allows $\delta\sim(ka)^{2R}$. For all $|k|\le\pi/2a$, the best worst-case miss is 20% at $R=2$, 0.8% at $R=4$ and $10^{-5}$ at $R=8$ (NUMERICAL).
- **Fast matter always fails.** The average of $\delta$ over all momenta is exactly $-1$, whatever the range (PROVED, since $P$ is periodic).
- **It is a force.** In a weak uniform pull, $\dot P=-E\,g\,(1+\delta)$. Simulated wave packets match $\cos k$ to 0.001 ([`a_dress_closure.py`](a_dress_closure.py)).

**What experiments see.** For a slow body with rest energy $E_0$ and inertial mass $M$, the same algebra gives $\delta=E_0/(Mc^2)-1$. It falls with acceleration $(1+\delta)g$.

| Test | Limit | Needs, for $(ka)^2/2$, $k=0.3$ GeV and 1% contrast |
|---|---|---|
| [MICROSCOPE](https://arxiv.org/abs/2209.15487), Ti/Pt | $\sim2.7\times10^{-15}$ | $1/a>4\times10^5$ GeV |
| [Moon](https://arxiv.org/abs/2212.09407), Al/Fe | $3.9\times10^{-14}$ | $1/a>1\times10^5$ GeV, if it applies |

Momentum and contrast are guesses. At the Planck length the effect is about $10^{-42}$.

**The Moon limit may not apply.** It tests action against reaction. An instantaneous pair pull on a regular lattice conserves crystal momentum, so the Moon can't push itself. The failure shows up in free fall instead. MICROSCOPE is the safer test.

**The real danger is quantum loops (CONJECTURE here).** They run over all momenta, where $\delta$ is of order one. [Collins and others](https://arxiv.org/abs/gr-qc/0403053) argue that a Planck-scale preferred frame then gives percent-level effects unless finely tuned. The extra graviton modes should gain energy the same way. We didn't compute it.

## Ways out of the no-go

1. Unlimited energy per site, such as infinitely many flavours.
2. Tails falling like $1/r$, so that $P=k$ jumps at the zone edge.
3. Extra fields in all four rules, as in (b).
4. Rules that close only at long wavelength, then tuning.

[Bahr, Dittrich and He](https://arxiv.org/abs/1011.3667) already say linear discrete gravity keeps its symmetry and higher orders break it, giving "inconsistencies". Their cure is a perfect action. It copies the continuum, so we read it as way 1. [Koo and Saleur](https://arxiv.org/abs/hep-th/9312156) (abstract and introduction read) recover the continuum algebra only in the scaling limit.

## Input and output

| Put in | Came out |
|---|---|
| Lattice, fields, free matter, one light speed | Which charges must close; a working linear source; a two-site dressing |

Attraction, equal light speeds and nonlinear gravity are **not** derived.

## Search and limits

arXiv, INSPIRE, Zenodo and web, 29 December 2026, about 25 queries. Zenodo gave little. We found no earlier statement of Theorems 2 to 4 for lattice gravity, but the search was short, and Theorem 2 could be folklore. Nobody has refereed these proofs. Theorem 3 doesn't cover spin or several bands.

## Verdict

**Alive, narrowly.** Einstein's fields alone are dead at this order. Extra fields in every rule survive.

**Chance a further round gives something specialists would use: 30 out of 100**, mostly from the no-go.

**Best next calculation.** Add the field's own energy and momentum to the extra-field model at order $\kappa^2$. Do all four brackets still close, with bounded energy and attraction?

**What would change our mind.** An earlier paper with Theorem 2, a field–matter mixing at order $\kappa$ that breaks Lemma 1, or a failed bracket in that next step.
