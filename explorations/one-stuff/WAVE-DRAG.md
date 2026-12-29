# Gravitational waves are at least as strong as frame dragging

D263 · 29 December 2026 · Claude Code. No specialist has checked this. A fresh referee's report will be linked here.

This is the one clean statement to come out of the round. The working, with its wrong turns, is in [R-FLOOR](R-FLOOR.md), [R-BREAK](R-BREAK.md), [L-BLIND](L-BLIND.md), [Q-REFEREE](Q-REFEREE.md) and [W-BOUND](W-BOUND.md). The search is in [W-SEARCH](W-SEARCH.md).

## Statement

Measure everything against Einstein's theory with the same Newton's constant $G_N$. Let

- $\mu=\tfrac12(1+\gamma+\tfrac14\alpha_1)$ be the strength of frame dragging, the number LARES 2 measures;
- $P_T$ be the power a slow binary sends out in tensor waves, and $P_E$ Einstein's quadrupole power for the same orbit;
- $c_T$ be the speed of the fastest tensor wave, in units of $c$.

**Assume**

1. gravity is a linear response, the same in every direction in some rest frame, with no built-in length between the size of the orbit and the wavelength;
2. influence stays inside *some* finite cone (it may be wider than light's);
3. waves carry positive energy;
4. all sources couple the same way to conserved energy, momentum and stress, including the field's own stress;
5. no spin-1 wave is as slow as the bodies.

**Then**
$$\frac{P_T}{P_E}\ \ge\ \frac{\mu}{c_T^3}.$$

GW170817 puts $c_T$ within about $10^{-15}$ of 1, so in practice $P_T/P_E\ge\mu$. All other waves add positive power.

## Proof

Conservation leaves three kinds of source at wave number $k$ and frequency $\omega$: spin 2 (transverse traceless stress $\sigma$), spin 1 (transverse momentum $g_\perp$, tied to stress by $kT_{kj}=\omega g_j$), and spin 0. Write the exchange as $F/k^2$, with $n=\omega/k$.

1. Poles are waves. With residues $z_a,w_a\ge0$ (positive energy),
$$F_2=\sum_a\frac{z_a}{c_a^2-n^2},\qquad F_1=-2Z+\sum_a\frac{w_a}{c_a^2-n^2}.$$
2. *Why the constant is $-2Z$, with $Z=\sum z_a$.* By assumption 2 the response to a compact conserved source is smooth at $k=0$ for fixed $\omega$. A uniform stress picks out no direction. So the response there is a combination of $T_{ij}T_{ij}$ and $T_{ii}^2$ only. Since $T_{ij}T_{ij}\supset\sigma^2+2n^2g_\perp^2$, one number fixes both spins.
3. Static dragging is $F_1(0)=-2\mu$. So
$$Z=\mu+\tfrac12\sum_a\frac{w_a}{c_a^2}\ \ge\ \mu .$$
4. The tensor power is $\sum z_a/c_a^3\ge Z/c_T^3$. $\blacksquare$

**In words.** Space can't tell a tensor push from a sideways one when the stress is uniform, so it answers both with one strength. Momentum conservation turns the sideways answer into frame dragging. Any real spin-1 wave can only weaken the dragging.

## Where it holds and fails

| Theory | Result |
|---|---|
| Massless Brans–Dicke, and a wide family of scalar–tensor theories | Equality. [Saito, Yao and Kobayashi](https://arxiv.org/abs/2402.10459) have it implicitly: their eqs. 7, 56, 58 and 63 combine to it. They don't state it |
| Einstein–aether | Holds. The gap is exactly the spin-1 term, checked against published formulas |
| **Bigravity**, massive graviton's range between orbit and wavelength | **Fails** assumption 1 |
| **Neutron stars with their own scalar charge** | **Fails** assumption 4, if $\mu$ is measured at Earth |
| Isenberg's waveless theory, or any instantaneous tensor response | **Fails** assumption 2 |

## Against data

The double pulsar gives $0.999963\pm0.000063$ ([Kramer and others](https://arxiv.org/abs/2112.06795)), using masses that assume Einstein's orbit. LARES 2 gives $\mu=1.001\pm0.001\pm0.002$. The difference is $-0.0010\pm0.0022$. Limits on $\gamma$ and $\alpha_1$ test it about 30 times more sharply, and it holds there too. These values were known before the bound was written down, so this is a consistency check, not a prediction that passed.

## Priority

We found no earlier example of the inequality on 29 December 2026. We searched arXiv, INSPIRE, Zenodo and the web. The method is known: [Creminelli and others](https://arxiv.org/abs/2405.09614) use causality and positivity this way for light in media. Will's 1977 paper was read only as an abstract, and Will's textbook wasn't opened.

## What it means, and doesn't

It says what any causal, positive theory must do: **if space is dragged, it must also ring, at least as strongly.** It doesn't explain where gravity comes from. In the commonest rival theories it is an equality, so experts may find it obvious there.

A binary that radiated less than this floor would mean one of the five assumptions fails.
