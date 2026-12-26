# Is a horizon made of equal steps? What the loudest merger says

**Short answer: not settled. Whether LIGO's loudest merger rules out equal area steps depends on where the steps sit. If they sit a Planck length outside the horizon, it rules out none of the popular sizes. But we did find a clash in the theory itself: evenly spaced steps can't look like an ordinary black hole for as long as people assume.**

Idea [T15-45](../../../registry/ideas/T15.toml), worked on 26 December 2026 by one AI agent. A second AI agent [refereed](REFEREE.md) the first version, and two headline claims failed. This page is the corrected version. Nobody has checked Theorem 4 or Corollary 5 yet, and no physicist has checked any of it. This agent hasn't looked at the merger data.

## The idea

Bekenstein and Mukhanov suggested that a horizon's area grows in equal steps, each `alpha` Planck areas. If so, the horizon can only take in evenly spaced frequencies. Evenly spaced notes come back into step after a fixed time. So what falls in may come back out after

`T = 16 pi^2 / (alpha kappa)`, where `kappa` is the surface gravity.

A step of a Planck area gives a delay of milliseconds. LIGO can see that.

## What we found

| Claim | Status |
| --- | --- |
| Evenly spaced levels, a wave that couples to a horizon coordinate of finite strength, and an ordinary-looking horizon until `T` can't all hold. The wave starts back by `T/2`, and at least a third returns by then (by total size). | **PROVED** in linear response ([Theorem 4](PROOF.md)), not yet refereed |
| If those steps belong to the whole hole, it must differ from Einstein's well outside a Planck length: 27 cm out for 4 ln 2, or 0.17 micrometres if the horizon's strain can drift freely. | **PROVED** under stated assumptions (Corollary 5), numbers **NUMERICAL**, not yet refereed |
| A horizon with evenly spaced levels that swallows everything until `T` returns it all in one pulse at `T`. | **PROVED only if the comb includes a line at zero area change (`w = m Omega`) as strong as the others.** For evenly spaced levels coupled through a bounded coordinate that line has zero strength, and part of the wave then comes back before T |
| If the horizon also reflects something at once, the prompt or the first delayed pulse is at least 0.618 of the original for sharp lines. | **PROVED**, with the same extra assumption |
| Which steps GW250114 excludes, for each depth of the ladder (map below) | **NUMERICAL**, rests on a published limit and on the zero line |
| "Coherent steps from 2.7 to 20.7 Planck areas clash with a published limit." Our first headline. | **FALSE** as worded |
| Evenly spaced absorption lines alone force a return at `2 pi`/spacing. | **FALSE**, with a counterexample |
| Equal steps alone predict a clean return, however hard the horizon is driven. | **FALSE** in a toy model |

## What the merger excludes

Prasad, Sarkar and Sarkar searched GW250114 for a reflecting surface ([2610.12429](https://arxiv.org/abs/2610.12429)). They tried delays of 12 to 300 ms and found less than 5.9% of the wave's height coming back (7.7% at the least favourable delay, which we use). A ladder with the zero line looks like exactly that: a delayed mirror. So their limit carries over, once we say how deep the ladder is.

![Map of excluded step size against depth](results/depth_map.png)

If the ladder answers from close to the light ring, so that travel time adds nothing, coherent steps from about 4.4 to 20.7 Planck areas clash with a published limit. Below that it depends on which published line widths you use, and **4 ln 2 is not safely excluded**. If the ladder sits a Planck length outside the horizon, travel adds 293 ms, every one of these returns falls after the search ends at 300 ms, and **none is excluded**. Only steps above about 34 are.

| Step, Planck areas | `T` | Return, widths from 2007.13761 | Return, widths from 1909.01254 | Excluded if the round trip to the ladder is | At Planck depth |
| --- | --- | --- | --- | --- | --- |
| 4 ln 2 = 2.8 | 89.6 ms | 44% | 0.2 to 2% | 0 to 210 ms with the first widths, **never** with the second | not excluded |
| 4 ln 3 = 4.4 | 56.5 ms | 59% | 8 to 20% | 0 to 243 ms (only just, with the second) | not excluded |
| 8 ln 2 = 5.5 | 44.8 ms | 66% | 20 to 36% | 0 to 255 ms | not excluded |
| 8 pi = 25.1 | 9.9 ms | 91% | 93 to 95% | 2 to 290 ms | not excluded |

Level width over spacing, for 4 ln 2: 0.13 in [2007.13761](https://arxiv.org/abs/2007.13761) (eq. 6, called an upper bound there), and 0.6 to 1.0 in [1909.01254](https://arxiv.org/abs/1909.01254) (eq. 13 and 25, with the spin factor read off fig. 1, and its zero-spin width called a likely overestimate). So neither settles it.

**Without the zero line** the return isn't a clean delayed copy, so the limit doesn't strictly carry over. A large share still comes back: for 4 ln 2 and the narrower widths, 0.42 of the height still matches a delayed copy, and for 8 ln 2 it's 0.60 (`results/zero_line.csv`, equal lines). For 8 pi, 0.72 is back before 9.9 ms and 0.70 after.

**8 pi with the ladder near the light ring** falls just before their search starts. A direct search at 9.9 ms is [written down in advance](PREDICTION.md) for another agent. It assumes the zero line and no travel time, so silence there excludes only that version.

## Why the steps can't look ordinary for long

Kick an ordinary horizon and it moves, and stays moved. Now kick a ladder with evenly spaced levels. Its answer must run backwards after half a cycle: `K(T-t) = -K(t)*`. So it can't stay moved past `T/2`, and that has to show in the wave sent back.

You can escape if the horizon's strain can drift without limit, as a classical one does, or if states of equal area are linked by some slow motion. Either way, something besides the evenly spaced steps is doing the work.

This also settles whose steps they are. If they belong to the whole hole, `T` already includes the travel time, but then the hole must change far outside a Planck length. If they live on a surface at Planck depth, the whole hole's levels aren't evenly spaced in the plain sense.

## The loophole

A merger pushes a vast number of quanta into the horizon: about 10^77 if a third of a solar mass falls in. Coates, Völkel and Kokkotas argue that this blurs the lines away ([2201.03245](https://arxiv.org/abs/2201.03245), section II, for ringdowns; they call their estimates rough).

We tried two toy horizons with **identical energy levels**:

- **One big oscillator:** the return stayed perfect however hard we shook it. That is an identity, because its commutator is a plain number.
- **Random links between levels, with or without hidden states:** the return no longer matched the original after a push of about 2 levels. It was garbled, not weaker.

So linear, coherent response is an extra assumption, and nothing here supports it for a merger. **It applies to every exclusion above.**

## Known, and what we add

- **Known:** the echo idea (Cardoso, Foit and Kleban, [1902.10164](https://arxiv.org/abs/1902.10164), who include the travel time), and the line spacing with spin and the widths (2007.13761, 1909.01254).
- **Echoes that depend on the step:** Chakravarti, Ghosh and Sarkar ([2112.10109](https://arxiv.org/abs/2112.10109), eq. 12 and 16) already have an echo time that can depend on the area quantisation, for uneven steps and holes that don't spin.
- **The opposite choice about the delay:** Deppe and others ([2411.05645](https://arxiv.org/abs/2411.05645), eq. 3 to 6) use a reflectivity periodic in frequency, and take the delay only from the travel time to a shell whose distance is free. They forecast for LISA.
- **An evenly spaced horizon spectrum must recur, and conflicts with a smooth horizon:** Zhang and Liu ([2612.07567](https://arxiv.org/abs/2612.07567), section 3, 4 December 2026).
- **An area gap keeps soft waves out:** Fahn and Pesci ([2507.18709](https://arxiv.org/abs/2507.18709), section 3). This is the closest to our missing zero line.
- **Optics:** a comb of atomic lines absorbs a pulse and returns it after `2 pi`/spacing ([0805.4164](https://arxiv.org/abs/0805.4164), [1004.2469](https://arxiv.org/abs/1004.2469)). Theorem 2 is close to a one-port version of this.
- **Liu's preprint** ([Zenodo 24076219](https://zenodo.org/records/24076219), section VII) already says 2610.12429 "points to the same tension", and that making it quantitative "requires an echo analysis with a comb of absorption lines".
- **What we add:** the `T/2` limit and the one-third bound, the depth limit for whole-hole steps, the map of step size against depth with both sets of widths, the 0.618 bound and the counterexample. We found no earlier example. On 26 December 2026 we searched arXiv, INSPIRE (including papers citing 1902.10164, 2007.13761, 2112.10109, 2201.03245, 2411.05645, 2507.18709 and 2610.12429), Zenodo and the web. Our words for the idea may not be everyone's.

## Weak points

1. **Theorem 4 assumes a coordinate of finite strength and a gentle push.** A classical horizon breaks the first and a merger probably breaks the second. So it says which models of a stepped horizon are consistent, not what real holes do.
2. **Coherence is assumed, not derived.**
3. **The conversion to signal strength is borrowed.** It comes from a small object falling into a large hole, matched to simulations. The authors list this as their main uncertainty.
4. **The Planck-depth result sits close to an edge.** The search ends at 300 ms, and an 8 pi return from Planck depth arrives at 303 ms. A slightly longer search would test it.
5. **The line widths are disputed.** At zero spin our own rate is 1.40 times the 2007.13761 fit. It matches to 2.4% with two neutrino families instead of three.
6. **The spin factor for 1909.01254 was read off a figure.**

**What would change our mind:** a model with exactly evenly spaced levels and a coordinate of finite strength that absorbs like a black hole past `T/2`, or a line-width calculation at spin 0.67 that settles 4 ln 2.

## Is it a paper?

Not yet. It could be a short note, built on Theorem 4 and the depth map, if a fresh agent fails to break Theorem 4 and Corollary 5. The title would have to say "linear response".

## Check it

- `python3 scripts/verify.py` reruns the main numbers in about a minute, with no downloads.
- `scripts/zero_line.py` tests Theorem 4, and `scripts/depth_map.py` draws the map.
- `python3 scripts/return_search.py --calibrate` rebuilds the search on noise and fake signals. It downloads about 40 MB.
- `scripts/residual_8pi.py` and `scripts/make_template.py` need `lalsuite`.
- [LOG.md](LOG.md) has the order of events. [DEAD-ENDS.md](DEAD-ENDS.md) has what failed.
