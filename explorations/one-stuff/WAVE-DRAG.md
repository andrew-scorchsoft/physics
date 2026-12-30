# Gravitational waves are at least as strong as frame dragging

D263 · 29 December 2026 · Claude Code. PROVED under the assumptions below, and refereed by a [fresh agent](WAVE-DRAG-REFEREE.md), whose wording this version uses. No specialist has checked it.

The working, with its wrong turns, is in [R-FLOOR](R-FLOOR.md), [R-BREAK](R-BREAK.md), [L-BLIND](L-BLIND.md), [Q-REFEREE](Q-REFEREE.md) and [W-BOUND](W-BOUND.md). The search is in [W-SEARCH](W-SEARCH.md).

## Statement

Measure everything against Einstein's theory with the same Newton's constant $G_N$. Let

- $\mu=\tfrac12(1+\gamma+\tfrac14\alpha_1)$ be the strength of frame dragging, the number LARES 2 measures;
- $P_T$ be the power a slow binary sends out in tensor waves, and $P_E$ Einstein's quadrupole power for the **same motion**, meaning the same $I_{ij}(t)$;
- $c_T$ be the speed of the fastest tensor wave, in units of $c$.

**Assume** a stable, uniform, steady background with a rest frame, in which gravity acts on any conserved source as a linear response that is the same in every direction. All matter shares one metric. Suppose the response:

1. has no built-in length or time, from the scale where $\mu$ and $G_N$ are measured up to the wavelength;
2. vanishes outside *some* finite cone, which may be wider than light's;
3. can only absorb positive energy;
4. couples in one way to the total conserved stress, the field's own stress included;
5. has no spin-1 or spin-2 wave as slow as the sources.

**Then**, at leading order in $v/c$,
$$\boxed{\ \frac{P_T}{P_E}\ \ge\ \frac{\mu}{c_T^3}\ }$$
Equality needs no spin-1 wave coupled to matter, and one common tensor speed. All other waves add positive power.

## Proof

Write the exchange at wave number $k$ and frequency $\omega$ as $F/k^2$, with $n=\omega/k$. Conservation leaves spin 2 (transverse traceless stress $\sigma$), spin 1 (transverse momentum $g_\perp$, with $kT_{kj}=\omega g_j$) and spin 0.

1. **One number for two spins.** Any compact stress $T_{ij}(t,x)$ gives a compact conserved source, by integrating in time. So the kernel between two such sources vanishes outside the cone, and its transform is smooth at $k=0$ when $\mathrm{Im}\,\omega>0$. There no direction is singled out, so only $T_{ij}T_{ij}$ and $T_{ii}^2$ can appear. With no built-in scale, both go as $1/\omega^2$. Since $T_{ij}T_{ij}\supset\sigma^2+2n^2g_\perp^2$, one constant $Z$ fixes the large-$n$ limit of both spins, and $F_1\to-2Z$.
2. **Real waves weaken dragging.** Positive absorption makes $F_1$ rise steadily as $n^2$ runs from $-\infty$ up to 0. So $F_1(0)\ge-2Z$. For any $\gamma$, static dragging is $F_1(0)=-2\mu$. Hence $Z\ge\mu$.
3. **Power.** Tensor waves of speed $c_a$ with strengths $z_a\ge0$ have $\sum z_a=Z$ and carry $\sum z_a/c_a^3\ge Z/c_T^3$. $\blacksquare$

**In words.** When stress is uniform, space can't tell a tensor push from a sideways one, so it answers both with one strength. Momentum conservation turns the sideways answer into frame dragging. Any real spin-1 wave can only weaken that dragging.

## Where it holds and fails

| Theory | Result |
|---|---|
| Massless Brans–Dicke | Equality |
| A wide family of dark-energy theories, and khronometric gravity | Equality, from published formulas (below) |
| Einstein–aether | Holds. The gap is exactly the spin-1 term. The referee derived this from the action, and it matches published formulas |
| Bigravity, with the massive graviton's range between orbit and wavelength | **Fails**: breaks assumption 1 |
| A vector that responds instantly, with the opposite sign of gradient energy | **Fails**: breaks assumption 2 |
| Theories that hide their extra force through strong non-linearity | Not covered, though one screened family worked out in W-BOUND obeys it |

**Pulsars need care.** Timing fixes the masses and the period, not the motion. If two stars pull on each other with a strength $G_{AB}$ different from $G_N$, as neutron stars with scalar charge do, Kepler's law adds a factor $(G_{AB}/G_N)^{4/3}$. The simple reading with Earth's $\mu$ can then fail.

## Against data

- The double pulsar's total power is $0.999963\pm0.000063$ of Einstein's ([Kramer and others](https://arxiv.org/abs/2112.06795)). Its masses assume Einstein's orbit.
- LARES 2 gives $\mu=1.001\pm0.001\pm0.002$ ([Nature 655, 332](https://www.nature.com/articles/s41586-026-10715-0)).
- The difference is $-0.0010\pm0.0022$. Limits on $\gamma$ and $\alpha_1$ test it about 35 times more sharply, and it holds there too.
- GW170817 puts $c_T$ within about $10^{-15}$ of 1, if there is only one tensor wave.

These values were known before the bound was written down. So this is a consistency check, not a prediction that passed.

## Priority

We found no earlier example of the inequality on 29 December 2026, after searching arXiv, INSPIRE, Zenodo and the web.

- **The equality case is implicit in print.** [Saito, Yao and Kobayashi](https://arxiv.org/abs/2402.10459), eqs. 7, 56, 58 and 63, combine to $P_T/P_E=\mu/c_T^3$ for their family. They also tabulate the pulsar bound on the wave strength, and say it is weaker than those on $\gamma$ and $\alpha_1$.
- **The method is known.** [Creminelli and others](https://arxiv.org/abs/2405.09614) use causality and positivity this way for light in media.
- **Gaps.** Will's 1977 paper was read only as an abstract, and Will's textbook wasn't opened.

## What it means, and doesn't

**If space is dragged, it must also ring, at least as strongly.** A binary that radiated less than this floor would mean one of the assumptions fails. The limits on $\gamma$ and $\alpha_1$ already say more in practice, and in the commonest rival theories it is an equality. So it is a small, sound result. It doesn't explain where gravity comes from.

**Leaves open:** what floor bigravity obeys once assumption 1 is dropped, and what replaces the bound for neutron stars with charges of their own.
