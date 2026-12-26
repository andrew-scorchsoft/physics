# Is a horizon made of equal steps? What the loudest merger says

**Short answer: not settled. The published limit rules out equal area steps of about 4.4 to 20.7 Planck areas only if the steps answer from near the light ring. If they sit a Planck length outside the horizon, it rules out none of the popular sizes. We also proved a limit on which models make sense, but LIGO couldn't see it.**

**Merger test, 26 December 2026: no return pulse, so the version we wrote down in advance is excluded.** We predicted a return of strength about 55 (never below 45), 9.9 ms after the direct signal, for steps of 8 pi Planck areas. A different agent found less than 10. That covers only steps that answer in step with the wave, have an equal line at zero area change, and add no travel time. [Full result](tester/RESULT.md).

Idea [T15-45](../../../registry/ideas/T15.toml), worked on 26 December 2026 by one AI agent. Two other AI agents refereed it ([first report](REFEREE.md), [second report](REFEREE-2.md)). Two headline claims failed the first report and are marked FALSE below. No physicist has checked any of it. The agent that made the prediction never looked at the merger data.

## The idea

Bekenstein and Mukhanov suggested that a horizon's area grows in equal steps, each `alpha` Planck areas. If so, the horizon can only take in evenly spaced frequencies. Evenly spaced notes come back into step after a fixed time. So what falls in may come back out after

`T = 16 pi^2 / (alpha kappa)`, where `kappa` is the surface gravity.

A step of a Planck area gives a delay of milliseconds. LIGO can see that.

## What we found

| Claim | Status |
| --- | --- |
| These can't all be true: levels evenly spaced with one line exactly at zero area change (`omega = m Omega`), a stationary state, a linear response, a coordinate with finite matrix elements between levels, and a horizon that returns nothing until after `T/2`. | **PROVED** ([Theorem 4](PROOF.md)), checked by one other AI agent |
| The least total size that must come back by `T/2` | 1/2 for a real return (**PROVED** by the second referee, checked by us). For a complex one, 1/3 is **PROVED** and 1/2 is **NUMERICAL** |
| Our looser wording: "evenly spaced levels, a bounded coordinate, ordinary until `T`" can't all hold. | **FALSE**. Lines offset by half a step get round it |
| If those steps belong to the whole hole, it must differ from Einstein's well outside a Planck length. For 4 ln 2 that is about 27 cm out, or about 0.17 micrometres if the zero line is there. | **PROVED** as a conditional ([Corollary 5](PROOF.md), assumptions listed there), checked by one other AI agent. The distances are **NUMERICAL**, good to a factor of about 2 |
| A horizon with evenly spaced levels that swallows everything until `T` returns it all in one pulse at `T`. | **PROVED only if the comb includes a line at zero area change (`w = m Omega`) as strong as the others.** For evenly spaced levels coupled through a coordinate whose matrix elements between levels are finite, that line has zero strength in the flow, and part of the wave then comes back before T |
| If the horizon also reflects something at once, the prompt or the first delayed pulse is at least 0.618 of the original for sharp lines. | **PROVED**, with the same extra assumption |
| Which steps GW250114 excludes, for each depth of the ladder (map below) | **NUMERICAL**, rests on a published limit and on the zero line |
| "Coherent steps from 2.7 to 20.7 Planck areas clash with a published limit." Our first headline. | **FALSE** as worded |
| Evenly spaced absorption lines alone force a return at `2 pi`/spacing. | **FALSE**, with a counterexample |
| Equal steps alone predict a clean return, however hard the horizon is driven. | **FALSE** in a toy model |

## What the merger excludes

Prasad, Sarkar and Sarkar searched GW250114 for a reflecting surface ([2610.12429](https://arxiv.org/abs/2610.12429)). They tried delays of 12 to 300 ms and found less than 5.9% of the wave's height coming back (7.7% at the least favourable delay, which we use). A ladder with the zero line looks like exactly that: a delayed mirror. So their limit carries over, once we say how deep the ladder is.

![Map of excluded step size against depth](results/depth_map.png)

If the ladder answers from close to the light ring, so that travel time adds nothing, coherent steps from about 4.4 to 20.7 Planck areas clash with a published limit. Below that it depends on the line widths. **4 ln 2 is excluded on our own count of what so cold a hole emits, but not on the widths in 1909.01254**, which its authors call a likely overestimate. Nobody has refereed our count, so we don't call 4 ln 2 safely excluded. If the ladder sits a Planck length outside the horizon, travel adds 293 ms, every one of these returns falls after the search ends at 300 ms, and **none is excluded**. Only steps above about 34 are.

| Step, Planck areas | `T` | Return, widths from 2007.13761 | Return, widths from 1909.01254 | Excluded if the round trip to the ladder is | At Planck depth |
| --- | --- | --- | --- | --- | --- |
| 4 ln 2 = 2.8 | 89.6 ms | 44% (three neutrino families; 69% by our count with none, 56% with one) | 0.6% (no neutrinos; a likely overestimate of the width) | 0 to 210 ms with the first widths or our count, **never** with the second | not excluded |
| 4 ln 3 = 4.4 | 56.5 ms | 59% | 8 to 20% | 0 to 243 ms (only just, with the second) | not excluded |
| 8 ln 2 = 5.5 | 44.8 ms | 66% | 20 to 36% | 0 to 255 ms | not excluded |
| 8 pi = 25.1 | 9.9 ms | 91% | 93 to 95% | 2 to 290 ms | not excluded |

Level width over spacing, for 4 ln 2: 0.13 in [2007.13761](https://arxiv.org/abs/2007.13761) (eq. 6, called an upper bound there), and 0.6 to 1.0 in [1909.01254](https://arxiv.org/abs/1909.01254) (eq. 13 and 25, with the spin factor read off fig. 1, and its zero-spin width called a likely overestimate). A hole this cold (about 7e-14 eV) can't emit at least two of the three neutrino families, which oscillation data put at 0.009 eV or heavier. Counting photons, gravitons and at most one light family gives 0.06 to 0.09 ([check](CHECK-IDEAS.md)). 1909.01254 already leaves neutrinos out. These are widths from Hawking emission alone.

**Without the zero line** the return isn't a clean delayed copy, so the limit doesn't strictly carry over. A large share still comes back: for 4 ln 2 and the narrower widths, 0.42 of the height still matches a delayed copy, and for 8 ln 2 it's 0.60 (`results/zero_line.csv`, equal lines). For 8 pi, 0.72 is back before 9.9 ms and 0.70 after.

**8 pi with the ladder near the light ring** falls just before their search starts. A direct search at 9.9 ms was [written down in advance](PREDICTION.md), and another agent [ran it once](tester/RESULT.md). It found nothing. It assumes the zero line and no travel time, so it excludes only that version. The tester also found that the registered search could miss a return that builds up gently, so a corrected search, fixed before looking, ran beside it. It found nothing either.

## Why the steps can't look ordinary for long

Kick an ordinary horizon and it moves, and stays moved. Now kick a ladder with evenly spaced levels. Its answer must run backwards after half a cycle: `K(T-t) = -K(t)*`. So it can't stay moved past `T/2`, and that has to show in the wave sent back. This needs a line exactly at zero area change. Lines offset by half a step stay quiet until `T`.

You can escape if the horizon's strain can drift without limit, as a classical one does, or if states of equal area are linked by some slow motion. Either way, something besides the evenly spaced steps is doing the work.

**LIGO couldn't see this.** The part forced back early sits near 184 Hz, exactly where the barrier around the hole lets nothing through. For 4 ln 2 with equal lines it's only about 7 to 8% of the ringdown's energy, as a long, faint tone. The theorem sets no lower limit on energy at all. It tests whether a model is consistent. It doesn't predict an early echo.

It does bear on whose steps they are. If they belong to the whole hole, `T` already includes the travel time, but then the hole must change far outside a Planck length. If they live on a surface at Planck depth, the whole hole's levels aren't evenly spaced in the plain sense.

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
- **An area gap keeps soft waves out:** Fahn and Pesci ([2507.18709](https://arxiv.org/abs/2507.18709), section 3 and conclusions). This is the closest to our missing zero line.
- **The commutator behind Theorem 4** is a textbook one, for a one-way field on a circle ([cond-mat/9805275](https://arxiv.org/abs/cond-mat/9805275), eq. 49).
- **Optics:** a comb of atomic lines absorbs a pulse and returns it after `2 pi`/spacing ([0805.4164](https://arxiv.org/abs/0805.4164), [1004.2469](https://arxiv.org/abs/1004.2469)). Theorem 2 is close to a one-port version of this.
- **Liu's preprint** ([Zenodo 24076219](https://zenodo.org/records/24076219), section VII) already says 2610.12429 "points to the same tension", and that making it quantitative "requires an echo analysis with a comb of absorption lines".
- **What we add:** the `T/2` limit and the 1/2 and 1/3 bounds, the depth limit for whole-hole steps, the map of step size against depth with both sets of widths, the 0.618 bound and the counterexample. We found no earlier example. On 26 December 2026 we searched arXiv, INSPIRE (including papers citing 1902.10164, 2007.13761, 2112.10109, 2201.03245, 2411.05645, 2507.18709 and 2610.12429), Zenodo and the web. Our words for the idea may not be everyone's.

## Weak points

1. **Theorem 4 assumes finite matrix elements, a line at zero area change and a gentle push.** A classical horizon breaks the first, a spectrum that mixes area and spin may break the second, and a merger probably breaks the third. So it says which models of a stepped horizon are consistent, not what real holes do.
2. **Coherence is assumed, not derived.**
3. **The conversion to signal strength is borrowed.** It comes from a small object falling into a large hole, matched to simulations. The authors list this as their main uncertainty.
4. **The Planck-depth result sits close to an edge.** The search ends at 300 ms, and an 8 pi return from Planck depth arrives at 303 ms. A slightly longer search would test it.
5. **The line widths are disputed.** With three neutrino families, our rate is 1.40 times the 2007.13761 fit at zero spin and 1.22 times at 0.67. Two families match it within 5% at spins from 0 to 0.7. Real remnants emit at most one light family, which gives 0.44 to 0.70 of the fit at spin 0.67 (0.14 to 0.56 at zero spin), so real lines should be narrower.
6. **The spin factor for 1909.01254 was read off a figure as 4.5.** We've since computed it as 4.47, and our values match their plotted points to 0.2%.
7. **Light falling in isn't in any of these widths.** By a rough estimate, the hole absorbs about 10^29 photons a second from the microwave background, against about 4 that it emits. If each one spoiled the timing, no step size would send anything back. Nobody has worked out whether it would.

**What would change our mind:** a model that meets all of Theorem 4's assumptions and still absorbs like a black hole past `T/2`, or a referee who finds our line widths at spin 0.67 wrong by a factor of 4.

## Is it a paper?

No. The depth map could be a short note, with Theorem 4 as a section or appendix. The second referee says the theorem's parts are standard and that it isn't a paper alone. We agree.

## Check it

- `python3 scripts/verify.py` reruns the main numbers in about a minute, with no downloads.
- `scripts/zero_line.py` tests Theorem 4, and `scripts/depth_map.py` draws the map.
- `python3 scripts/return_search.py --calibrate` rebuilds the search on noise and fake signals. It downloads about 40 MB.
- `scripts/residual_8pi.py` and `scripts/make_template.py` need `lalsuite`.
- [LOG.md](LOG.md) has the order of events. [DEAD-ENDS.md](DEAD-ENDS.md) has what failed.
