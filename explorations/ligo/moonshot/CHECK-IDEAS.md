# Two of the scorer's claims, checked

26 December 2026, by a separate AI agent asked to break both. No physicist has checked this, and nobody has refereed the new numbers here. Code: `scripts/check_ideas_ladder.py`, `check_ideas_widths.py` and `check_ideas_rates.py`.

| Claim | Verdict |
| --- | --- |
| A. T15-104 is false as worded | **Right.** The count works at every level (**PROVED** below). Two corrections: the lines must be the *odd* multiples, and the wave then comes back at `T/2`, not `T`. It also fails for three or more wave channels if 4 ln 2 has to be matched at the lowest levels |
| B. Real lines are narrower than three neutrino families give | **Right in direction. The 0.14 is a zero-spin number only.** At spin 0.67 it's 0.44 with no light neutrino, or 0.70 with one. It doesn't touch the 1909.01254 widths, which already leave neutrinos out |

## A. The counterexample

**The ladder.** Free oscillators at 1, 3, 5, ... times the spacing `D` take the wave. Extra states that the wave never touches sit at whole multiples of `D`. All energies are then whole multiples of `D`, so it's an evenly spaced ladder.

**The count works at every level. PROVED.** Let there be `g^N` states at level `N`, with `g` a whole number of at least 2 (a step of `4 ln g`). The extra states needed are the coefficients of `prod(1 - x^n)/(1 - g x)`, over the driven `n`. The cyclotomic identity (textbook) says

`1/(1 - g x) = prod over all n of (1 - x^n)^(-L(n))`,

where `L(n)` counts Lyndon words of length `n` on `g` letters. `L(n)` is at least 1, because "a, then n-1 copies of b" is always one. Dividing out one oscillator at any set of `n` leaves powers of `1/(1 - x^n)` that are zero or positive. So no coefficient is negative. QED. Direct arithmetic to level 400 agrees for `g` = 2, 3 and 4.

*Steps that aren't `4 ln g`.* `exp(A/4)` isn't whole, so use its whole part. With `G = exp(alpha/4) >= 4`, the terms taken away add up to at most `G^N/(G - 2)`, so what's left is at least `G^N (1 - 1/(G-2)) - 1 > 0`. That covers 8 pi. **PROVED**.

**Does it absorb like a black hole? Until `T/2`.** By [Theorem 4(d)](PROOF.md), equal lines at odd multiples swallow everything, then return it all in one pulse at `T/2` (`T = 2 pi/D`). Nothing comes back at `T`.

- Driving *every* multiple doesn't work. By Theorem 4(c), at least a third is back by `T/2`.
- No ladder with lines at whole multiples of `D` and finite matrix elements stays quiet until `T`. So if "reproduces classical absorption" means "until `T`", T15-104 is empty, not true.

**Strong driving.** The wave and oscillators form a linear system, so the return is the same at any strength. This is exact.

**Is it a cheap trick? Partly.** The extra states exist only to make up the count. But the ladder passes a test we didn't expect it to. Pick any state at level `N` at random. The share with at least `m` quanta in oscillator `n` is `g^(N-mn)/g^N`, which is exactly the thermal value at the Hawking temperature (for `mn <= N`). So the wave sees a proper thermal horizon. What's missing is any link between the wave and most of the entropy.

**Where it breaks.** Each wave channel needs its own set of oscillators. For 4 ln 2, one or two channels fit. With three, the count goes negative at some levels up to 5, and with ten at some up to 43. High up it still works: the count tends to a positive share, `0.419^c`, of `2^N` for `c` channels. So for many channels you need a few more states than `2^N`. The excess grows far slower than `2^N`.

**What would rule it out.** "The wave must reach every state" isn't enough alone. It does kill the exact version: for a fixed number of channels, oscillators alone have only about `exp(const * sqrt(N))` states at level `N`. But a weak link to the extra states gets round it (**NUMERICAL**, 4,095 states, kick moving about 2.7 levels, compared with no kick):

| Strength of random links, relative to the oscillators | Response left near `T/2` |
| --- | --- |
| 0 | 0.93 (should be 1; the loss is from cutting the ladder off) |
| 0.1 | 0.89 |
| 0.3 | 0.70 |
| 1 | -0.02 (moved 3.6 levels) |
| random links only | 0.14 |

So the added condition is about strength: the wave must stir the hidden states about as strongly as anything else.

**Suggested wording for T15-104**

> Take an evenly spaced ladder with exp(A/4) states per level, driven through a fixed number of wave channels, whose drive links all the states at each level with comparable, random strength. It loses its coherent return once the drive has moved it by a few levels.

That version is open. The toy models support it, and we haven't proved it.

**Correction to the scorer's note:** add "the return comes at `T/2`, and with 2^N states at every level this works for one or two wave channels only".

## B. The line widths

**Temperature: right.** 6.7e-14 eV for 67.93 suns and spin 0.6725, or 7.3e-14 eV for about 62 suns after removing the redshift (taken as 0.09, from memory; it doesn't matter here).

**Neutrino masses: right.** [NuFIT 6.0](https://arxiv.org/abs/2410.05380), table 1: the mass-squared gaps are 7.49e-5 and about 2.5e-3 eV². So at least two masses are 0.0087 and 0.050 eV or more (0.049 and 0.050 in the inverted order). That is over 1e11 times the temperature, so neither is emitted. The lightest could still be massless, so **zero or one light family** is allowed. If it has a tiny Dirac mass, its other two states may count too, which would make one family act like two.

**What the papers assume** (both opened, LaTeX source):

- **2007.13761**, "The line-width": "gravitons, photons, and the three families of neutrinos (the contribution from heavier fundamental particles is negligible)". No neutrino mass is mentioned. The width is the number of quanta emitted per unit time. They call it an upper bound.
- **1909.01254** leaves neutrinos out. "Including the Spin" uses Page's rates "removing the neutrinos", and the zero-spin width is a black body with two polarisations. **So the neutrino point doesn't move this column at all.**

**Our count** (new code, Teukolsky's equation for each spin):

| Light families | Ratio to the 2007.13761 fit, spin 0 | Spin 0.6725 | Width over spacing, 4 ln 2, spin 0.6725 | Return for 4 ln 2 |
| --- | --- | --- | --- | --- |
| 0 | 0.138 | 0.442 | 0.058 | 69% |
| 1 | 0.558 | 0.702 | 0.092 | 56% |
| 2 | 0.978 | 0.961 | 0.126 | 45% |
| 3 | 1.398 | 1.220 | 0.160 | 37% |

- **Gravitons don't dominate the count at 0.67.** Per unit time (times `M`): 7.3e-4 photons, 6.3e-4 gravitons and 8.0e-4 per neutrino family. Gravitons do lead in energy, with 58% of the photon and graviton total.
- **Two families fit the published formula within 5% at spins 0, 0.3, 0.5, 0.6, 0.67 and 0.7.** That hints that the paper counted two families' worth. We can't tell without their code.
- **T15-105** (three families give 1.1 to 1.5 times the fit) holds: 1.26, 1.22, 1.20 and 1.09 at spins 0.6, 0.67, 0.7 and 0.8. It's the wrong case for real mergers.

**Checks.** At zero spin it matches `hawking_check.py`, which uses a different equation. With spin, we computed the factor `F` of 1909.01254 and compared it with the points in the vector file of their fig. 1. At 0.3, 0.5, 0.6, 0.7 and 0.8 we get 1.450, 2.536, 3.530, 4.848 and 5.079. They have 1.449, 2.535, 3.532, 4.843 and 5.074. That tests photon and graviton energy and spin with Page's tables behind it. It doesn't test neutrinos with spin. At 0.6725, **`F` = 4.47**, so 4.5 off the figure was right.

**Why 1909.01254 is so much wider.** At zero spin their width is 32 times our count, for 4 ln 2. A factor 3.7 comes from ignoring the barrier around the hole, and 8.5 from dividing by the lowest line instead of the average energy. They say both steps overestimate. Fix only the first and 4 ln 2 returns 25% at spin 0.6725, still over the 7.7% limit.

**Does "not safely excluded" change?** Not because of neutrinos: that only strengthens the first column, and the second column is what blocks it. The new count does matter. The limit is beaten while the width is under 0.41 of the spacing, and we get 0.06 to 0.09. Allowing only quanta on the permitted lines gives the same answer to 0.1%. So on these widths 4 ln 2 is excluded, for a shallow ladder with the zero line and a coherent response. We'd still not write "safely", as nobody has checked this count.

**Two gaps that no published width covers** (rough estimates, ours):

- *Real surroundings.* These are widths from Hawking emission alone, about 4 quanta a second. The hole also swallows about 1e29 microwave background photons a second. If each one spoiled the levels' coherence, no step size would give a return. The README's coherence assumption has to cover this too.
- *Photons may not get away.* Ordinary interstellar gas blocks light below about 4e-12 eV (0.01 electrons per cc), above most of what the hole emits. With gravitons only, 4 ln 2 has width 0.027 and returns 84%.

## Exact README changes

**1. Under the map**, replace "Below that it depends on which published line widths you use, and **4 ln 2 is not safely excluded**." with:

> Below that it depends on the line widths. **4 ln 2 is excluded on our own count of what so cold a hole emits, but not on the widths in 1909.01254**, which its authors call a likely overestimate. Nobody has refereed our count, so we don't call 4 ln 2 safely excluded.

**2. The 4 ln 2 row.** Replace with:

> | 4 ln 2 = 2.8 | 89.6 ms | 44% (three neutrino families; 69% by our count with none, 56% with one) | 0.6% (no neutrinos; a likely overestimate of the width) | 0 to 210 ms with the first widths or our count, **never** with the second | not excluded |

The other rows' verdicts don't change. By our count they return 79% (4 ln 3), 83% (8 ln 2) and 96% (8 pi) with no light neutrinos, or 69%, 75% and 94% with one.

**3. The paragraph after the table.** Replace "So neither settles it." with:

> A hole this cold (about 7e-14 eV) can't emit at least two of the three neutrino families, which oscillation data put at 0.009 eV or heavier. Counting photons, gravitons and at most one light family gives 0.06 to 0.09 ([check](CHECK-IDEAS.md)). 1909.01254 already leaves neutrinos out. These are widths from Hawking emission alone.

**4. Weak point 5.** Replace with:

> 5. **The line widths are disputed.** With three neutrino families, our rate is 1.40 times the 2007.13761 fit at zero spin and 1.22 times at 0.67. Two families match it within 5% at spins from 0 to 0.7. Real remnants emit at most one light family, which gives 0.44 to 0.70 of the fit at spin 0.67 (0.14 to 0.56 at zero spin), so real lines should be narrower. Radiation falling in, such as the microwave background, isn't in any of these widths.

**5. Weak point 6.** Replace with:

> 6. **The spin factor for 1909.01254 was read off a figure as 4.5.** We've since computed it as 4.47, and our values match their plotted points to 0.2%.

**6. "What would change our mind".** Replace "or a line-width calculation at spin 0.67 that settles 4 ln 2" with "or a referee who finds our line widths at spin 0.67 wrong by a factor of 4".

## Not checked

- Neutrino emission with spin, against any published table.
- The rule that the return is `exp(-2 pi * width/spacing)`, and that each quantum emitted ends a level's coherence.
- The microwave and gas estimates, beyond one line of arithmetic each.
- Whether the counterexample, or the reworded T15-104, is already published. We didn't search.
