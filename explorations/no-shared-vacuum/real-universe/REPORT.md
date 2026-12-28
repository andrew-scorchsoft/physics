# How loud is the field in our own universe, and has anyone already ruled it out?

28 December 2026. The field is massless and lives on a random relativistic web with the published 4D link rule. Density is one point per ℓ⁴, with ℓ the Planck length. Our universe is spatially flat, with matter 0.315, H₀ = 67.4 km/s/Mpc and an age of 13.797 billion years ([Planck 2018](https://arxiv.org/abs/1807.06209)). **I wrote the proofs and nobody else has checked them. No specialist has seen any of this.**

> **How firm is this?** Everything about light and matter in the standard state assumes that the noise stays white from the Planck length up to the scale in question. That's an extrapolation, not a proof: see [referee 5](../referee-5/REPORT.md). The result about signals (section 3) doesn't depend on it.

> **Credit corrected, 28 December 2026, after [the fourth search](../PRIOR-WORK-4.md).** This report says too much about what's ours in section 3.
> - **The mismatch is mostly KNOWN.** [Hamilton](https://zenodo.org/records/23851814) (1 November 2026, not refereed) has it for any small curved region, and our formula is a special case. What's left for us is the short form, that it holds over cosmic distances, and its size.
> - **The effective age of 0.506 is KNOWN.** [Khedayr](https://zenodo.org/records/25056533) (December 2026, not refereed), section 9, has the same integral and the same number, used for the noise in a wave operator.

## Answers

1. **Our universe isn't much quieter than flat space.** W(x,x) today is **1.0 to 3.7 × 10⁵⁹ ℓ⁻²** in the Sorkin–Johnston (SJ) state, against 1.8 to 5.9 × 10⁵⁹ in the flat estimate. Expansion cuts it by a bit under half.
2. **The big bang and inflation don't matter. The future does, but only for SJ.** Two thirds of today's past links reach back less than 8 billion years. Fewer than one in 10¹² go back beyond the cosmic microwave background (CMB). The SJ state reads the whole web, so if the web already holds an endless future, SJ makes W(x,x) today infinite.
3. **If light behaved like this field in the SJ state, it would already be ruled out, by thousands of times or more.** This is conditional. Nobody has a link rule for light in four dimensions, as far as we found.
4. **A bigger problem turned up, and it holds in every state.** The plain link rule carries waves wrongly across an expanding universe. If light followed it, the CMB would be 45,000 times too dim for its colour. The rule's authors only claim it for spaces like de Sitter, so this shows where it stops, not a mistake of theirs.
5. **There's one honest prediction that hasn't been tested,** about gravitational waves. It's in [PREDICTION.md](PREDICTION.md).

**Does it meet the bar?** No. The people who'd use it are those who work on fields on causal sets.

## 1. Counting links

**Near the light cone (PROVED).** Write the metric as a(η)² times flat space. Take two points a small flat interval s² apart, close to a light ray. The volume between them is

V = (π/24) s⁴ A, with A = 6∫₀¹ λ(1−λ) a⁴ dλ along the ray.

*Proof.* In flat space, the share of the interval at a fraction λ along the ray is 6λ(1−λ). When the ray is nearly null, a depends only on λ. ∎

(Here s⁴ means the square of s².) The chance of a link is exp(−ρV). Integrating over s² gives, at high density,

**past links of a point = 2π√(6ρ) ∫ r a_y⁴ / √A dr.**

In flat space the integral is T²/2, so I turn it into an "effective age".

| Universe | Effective age ÷ true age | Exact integral ÷ this formula, at ρt⁴ = 10⁴, 10⁶, 10¹⁰ |
| --- | ---: | --- |
| Radiation only | 0.602 | 0.905, 0.986, 0.9998 |
| Matter only | 0.538 | 0.891, 0.983, 0.9997 |
| **Ours** | **0.506** | 0.888, 0.982, 0.9997 |

The exact integral uses the true volume, with no light-cone shortcut ([exact.py](exact.py)).

**A correction to referee-3.** Its counts for radiation and matter are 11% too high. It gives (2π√(6ρ)/5)t² and (9π√(6ρ)/28)t². They follow if √A is replaced by a_x a_y, which is only right in de Sitter space. The 1/5 should be 0.181, and the 9/56 should be 0.1445. My exact integral gives 68.5 and 252 links at ρt⁴ = 10³ and 10⁴. Its own webs gave 69 and 264. Its conclusions don't change.

**How far back do links reach?**

| Beyond redshift | 0.5 | 1 | 2 | 5 | 10 | 1,100 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Share of today's past links | 62% | 31% | 9% | 0.7% | 0.06% | 10⁻¹² |

- **Inflation doesn't matter, however long it lasts.** At the highest rate Planck allows, today's point expects about 10⁻¹⁸ links into inflation. The early universe was tiny, so few points there can be linked to us.
- **Future links do matter.** Each time the universe doubles in size, the number of future links goes up about four times. When it has doubled once from now, there are already five times as many future links as past ones.

## 2. Bounds on W(x,x)

All in units of (age × ℓ⁻³), where the age is 8.08 × 10⁶⁰ ℓ. The method is that of [growth/PROOF.md](../growth/PROOF.md), and in flat space my code gives back its numbers: 5.130, 55.27, 148.8 and 74.4.

| | At least | At most |
| --- | ---: | ---: |
| **Every state,** averaged over all of history | 0.0140 | 0.0520 (some state does this) |
| **Every state,** averaged over the last half of the time | 0.0104 | 0.0350 |
| **SJ,** at a point today, web ending today | 0.0128 | 0.0456 |
| A state that looks the same everywhere in space, whatever the future | | 0.0912 today |
| Flat space, every state | 0.0226 | 0.0736 |

- **PROVED:** the formulas, at leading order in density. The flat proof carries over because a⁴/√(AA′) is bounded, so the same limit argument works. **NUMERICAL:** the integrals.
- **"Every state" is about averages, not today.** Some state could be quiet today and loud at other times.
- The fourth row is the "earlier" state of [de-sitter/PROOF.md](../de-sitter/PROOF.md), with W = κ√(past links). It never looks at the future.
- **Check on real webs (NUMERICAL).** I sprinkled a radiation universe and worked out SJ directly ([web.txt](web.txt)). W(x,x) at late times is 0.61 to 0.63 of the ceiling at every size. Waves that ripple in space but not in time carry 0.98 to 1.19 times W(x,x) per point, so **the noise is still white with expansion.** The webs are tiny, only 3 to 5 ℓ old. If that ratio holds to 10⁶¹, W today is 2.3 × 10⁵⁹ ℓ⁻².

**Why SJ blows up if the future is included.** The steps are those of Theorem 4 in [de-sitter/PROOF.md](../de-sitter/PROOF.md). Let the web end when the universe is a_f times its present size. Today's point has about a_f² links, and the points it's linked to have at most about a_f² ln a_f between them. So W is at least a constant times a_f/√(ln a_f), which has no limit. PROVED for mean counts, and I haven't written out the spread. So "the SJ state today" means nothing until you say where the web ends. I end it now, as in a universe that grows point by point.

## 3. Does the link rule work in an expanding universe?

**Not as published. PROVED at high density.** The average of the link rule is the true response of the conformally coupled massless field times

**R = a_x a_y / √A.**

R is exactly 1 in flat and de Sitter space. For nearby points R = 1 − R_ab yᵃyᵇ/10, where R_ab is the Ricci curvature.

**This is partly KNOWN.** [X, Dowker and Surya](https://arxiv.org/abs/1701.07212) give both pieces, in their equations 59 and 64: 1/12 and −1/60, which combine to −1/10. They claim the rule only when R_ab is proportional to the metric, "to this order". What we add is the full formula for an expanding universe, and its size. We found no earlier example (arXiv listing search and two web searches, 28 December 2026). That isn't a full search.

| Redshift of source | 0.1 | 0.5 | 1 | 2 | 5 | 1,100 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Wave height ÷ correct height (R) | 0.999 | 0.978 | 0.926 | 0.801 | 0.537 | 0.0047 |
| Brightness ÷ correct brightness (R²) | 0.998 | 0.956 | 0.857 | 0.641 | 0.288 | 0.000022 |

This is about how signals travel, so **no choice of state can mend it.** You could multiply each link by 1/R. I call that the "mended" rule. It raises the effective age to 0.559, and changes the SJ bounds to 0.0113 and 0.0504. But R depends on the expansion between the two points, and nobody has shown how the web itself could know it.

**Assumed in the rest:** the field is conformally coupled, the web is fixed, and its points are spread evenly at the Planck density.

## 4. Which statement holds in which state?

| Statement | Every state | SJ, web ending now |
| --- | --- | --- |
| Signals fade by R under the plain rule | Yes. PROVED | Yes |
| W(x,x) is about 10⁵⁹ ℓ⁻², averaged over history | Yes. PROVED | Yes |
| Powers of the field at single points, such as φ⁴, feel it | Yes | Yes |
| Smooth averages are noisy | **No.** Any fixed, finite list can be kept quiet | Yes. NUMERICAL here, PROVED in flat space |
| Detectors click, matter heats up, noise has energy at long wavelengths | Not forced | Yes, if the noise stays white |

So everything in section 5 except the first two rows is about SJ only. Whether one state can keep all smooth averages quiet is a separate job, in [quiet-vacuum](../quiet-vacuum/REPORT.md).

## 5. What would we see?

In SJ, the noise beats the ordinary vacuum for anything smaller than **5 to 10 micrometres, or above 0.02 to 0.04 eV.** The numbers below use the best guess, W = 2.3 × 10⁵⁹ ℓ⁻². They're ESTIMATES. The bounds move most of them by a factor of about two either way.

| If… | We'd see | What's measured | Verdict |
| --- | --- | --- | --- |
| **light followed the plain rule, in any state** | CMB at 0.000022 of the brightness that matches its colour | It matches a calibrated blackbody to 50 parts per million of the peak ([FIRAS](https://arxiv.org/abs/astro-ph/9605054)) | **Ruled out** |
| the same | Supernovae at redshift 1 look 8% too far away | Distances by light and by size agree: a mismatch of (1+z)^ε has ε = 0.013 ± 0.029 ([Euclid team](https://arxiv.org/abs/2007.16153)). We'd need about 0.06 to 0.11 | Disfavoured, very roughly 2 to 3 sigma. The curves have different shapes |
| light were like this field in SJ | About 28 stray photons in every mode at 0.75 eV, in a 10% band | A detector there counts 6 × 10⁻⁶ a second in all ([Chiles et al.](https://arxiv.org/abs/2110.01582)) | **Ruled out,** by about 10¹⁹ |
| the same | Hydrogen knocked out of its lowest state 10,000 times faster than it falls back, even counting only waves as long as its own light | Hydrogen is stable | **Ruled out** |
| a new link scalar coupled to nucleons with strength g, in SJ | Matter shaken by white noise. Collapse-model experiments search for the same thing | X-ray limit: λ/r² < 0.494 per second per m² ([Majorana](https://arxiv.org/abs/2202.01343)). Heat limit from Neptune: λ < 6.6 × 10⁻¹¹ per second ([review, Table 1](https://arxiv.org/abs/2203.04231)) | g is under about 10⁻⁵ of gravity's strength from X-rays, or 10⁻³ from heat, if noise finer than an atom is ignored |
| gravitational waves were like this in SJ | Strain noise of about 10⁻⁴⁴ per √Hz | Far below any detector | **No test** |

**How the limit on a new scalar works.** For slow matter, white noise of strength w = Wℓ⁴ acts just like the noise in the collapse model CSL, with λ = g²cw/(4πr²)^{3/2}. That's my own mapping. It rests on white noise holding from ℓ up to an atom. A smaller r makes the limit much tighter: the size of a nucleon would give about 10⁻¹⁵ of gravity. But the X-ray formula can't be trusted there.

**Not used:** the Casimir force and the Lamb shift. A Casimir figure needs a link rule beside metal plates, and there isn't one. The Lamb shift adds nothing, since the atom wouldn't survive.

### The energy of the noise

**There's no unique answer, because nobody has defined an energy density for a link field.** Averaged over a blob of size σ in space and time, the usual formula gives w/(16π²σ⁶).

- That equals the universe's critical density at **σ = 14 to 17 micrometres,** and grows as 1/σ⁶ below that. At a nanometre it's about 10²⁵ times too much.
- **Taken at face value, gravity alone rules it out.** But ordinary zero-point energy fails the same test, so this can't be the whole case.
- **Can we subtract it? Not the way we usually do.** The ordinary vacuum energy is the same everywhere and for ever, so it can be absorbed into the cosmological constant. This noise grows in step with the age, depends on where the web ends, and differs between states. A constant that cancels it today fails tomorrow. In standard theory, only a state-independent, local quantity may be subtracted. The difference between the SJ state and a quiet one is physical.
- **But someone could deny that it gravitates.** Without a theory of how the web responds to the field, I can't rule that out.
- **Don't read anything into 10 micrometres being near the dark energy scale.** Both are roughly √(age × Planck length). The Friedmann equation guarantees it.

## 6. What's already known

I opened these papers. None gives this noise or bounds it.

| Work | What it covers | Does it bound this? |
| --- | --- | --- |
| Swerves: [Dowker, Philpott and Sorkin](https://arxiv.org/abs/0810.5591), [Kaloper and Mattingly](https://arxiv.org/abs/astro-ph/0607485) | Particles that drift in energy. Photon drift is limited by the CMB, massive particles by relic neutrinos (k < 10⁻⁶¹ GeV³) | No. It's a model of particles, not of a field's vacuum |
| [Dowker, Henson and Sorkin](https://arxiv.org/abs/1009.3058) | A classical signal on links, flat space. "No loss of (classical) coherence" | No. It's classical, and it doesn't include expansion. We agree with it in flat space |
| Nonlocal fields: [Belenchia and others on detectors](https://arxiv.org/abs/1605.03973), [on oscillators](https://arxiv.org/abs/1512.02083) | Averaged, smooth equations with a nonlocal length. Low-energy decays could test 10⁻¹⁹ m and below | No. The web's randomness is averaged away. A resting detector left on for ever stays silent there |
| Everpresent Λ: [Ahmed and others](https://arxiv.org/abs/astro-ph/0209274), [Das, Nasiri and Yazdi I](https://arxiv.org/abs/2304.03819) and [II](https://arxiv.org/abs/2307.13743) | Dark energy that fluctuates because the number of points does. [Barrow](https://arxiv.org/abs/gr-qc/0612128) says the CMB limits it strongly, and paper II finds that it fits the CMB much worse than the standard model | No. It's a different fluctuation, with no matter field |
| [Yazdi's 2023 review](https://arxiv.org/abs/2311.14881) | Says SJ's effects in cosmology "would be interesting to explore" | No |
| [Tsilioukas and others](https://arxiv.org/abs/2612.35925), 21 December 2026 | Gravitational waves on links, including a spin-two link rule | No. It treats signals, not the vacuum. Its link formula is for flat space |

**A link rule for light?** We found none in four dimensions. [Sverdlov](https://arxiv.org/abs/0807.2066) writes gauge field actions, [again in 2018](https://arxiv.org/abs/1805.08064), not a link response. [Johnston's thesis](https://arxiv.org/abs/1010.5514), section 5.9, suggests taking derivatives of the *averaged* scalar rule. X, Dowker and Surya cover scalars. The nearest is the spin-two rule from last week. It puts in the direction of each link by hand, so it isn't built from the web alone.

## What this leaves open

1. **What mends the link rule in an expanding universe?** Is there a quantity built from the web alone that equals 1/R on average? Anyone who wants to use links for real light or gravitational waves needs one.
2. **Where does the web end, for the SJ state?** If the future counts, the noise today is unlimited.
3. **How does a link field gravitate?** Without that, the energy argument can't be closed.

## Files

| File | What it does |
| --- | --- |
| [links.py](links.py), [links.txt](links.txt) | Link counts, bounds and R |
| [exact.py](exact.py), [exact.txt](exact.txt) | Link counts with the exact volume |
| [web.py](web.py), [web.txt](web.txt) | SJ on random webs in a radiation universe |
| [size_today.py](size_today.py), [size_today.txt](size_today.txt) | Sizes in everyday units, and comparison with experiments |

**Limits.** W today is stretched over 60 powers of ten from proved bounds and small webs. The rows on light and matter use a scalar as a stand-in. I read the closest papers' key sections, not every page, and the everpresent Λ papers only in summary.
