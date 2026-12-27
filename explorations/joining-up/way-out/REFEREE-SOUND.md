# Referee's report: Proposition 4 and the sound cone

**27 December 2026. One AI referee, who wrote none of it. No specialist has checked this.** I read [section 5](PROOF.md#5-a-plain-delay-is-dead) and the [glow proof](../glow/PROOF.md). My code is in [referee-sound-code](referee-sound-code) and shares nothing with `scripts/`. **Anything marked [mine] is new and unrefereed.**

## 1. Verdicts

| Item | Verdict |
| --- | --- |
| [PRIOR-WORK.md](PRIOR-WORK.md): "no earlier example" of tying the delay to the glow so that pulsars rule it out | **FALSE as worded.** Caponi's note had the core of it by November 2026 ([section 7](#7-who-has-what)). This must be fixed first |
| Proposition 4, the proof | **STANDS** |
| Proposition 4, 1.8 x 10⁻²² s at 40 micrometres | **STANDS** |
| Proposition 4, "L must be below about 1 to 2 centimetres" | **FALSE.** It's under 1 cm, and about 4 mm for "well below" |
| Sound cone: causal, and never above 1 | **STANDS** |
| Finite glow at order G, and the least a | **STANDS** |
| Order G² | **STANDS WITH CHANGES.** It no longer rests on power counting |
| No drag below c_s | **STANDS** |
| Newton's law kept | **STANDS**, to 68% confidence and with a 1/r² tail |
| Least noise N = \|F\| | **STANDS WITH CHANGES.** It isn't defined on the light cone. The size of the problem is harmless |
| "Stable" | **STANDS WITH CHANGES.** The medium gives energy back to some sources |
| c_s above about 2 x 10⁻³ | **STANDS WITH CHANGES.** Fast pulsars give about 3 x 10⁻³ |
| A 10²⁰ eV proton loses at most about 2% | **STANDS WITH CHANGES.** That comes from noise. The drag itself is nothing |

**I couldn't break the law. No measurement I found closes it.** It's a response written by hand, not a theory. It doesn't meet the project's bar.

## 2. Trying to break it

**Causality.** STANDS. If (w, k) is in the forward tube, so is (w/c, k) for c < 1. So neither square root meets its cut. I rebuilt g inside the tube from its values on 80 random timelike and lightlike lines, edge included, for c_s from 0.02 to 0.9. It works to 10⁻⁸, and leaks 10⁻⁸ (`basics.py`).

**Size [mine].** For *every* real momentum,

  **|g| <= [1 + (1 - c_s²) a² max(k, |w|)²]⁻⁴.**

*Proof.* Let A = ak, x = w/k and y = 1 - x².
- *w <= c_s k.* |g|^(-1/8) is at least 1 + A sqrt(1 - c_s²).
- *Between the cones.* ln |g|^(-1/4) = ln[1 + A²((1 - y)/c_s² - 1)] + 2 ln(1 + A sqrt(y)) is concave in y, so the worst case is at an end. The ends give (1 + A sqrt(1 - c_s²))² and 1 + A²(1/c_s² - 1).
- *Timelike.* |g|^(-1/4) is at least 1 + a²(w²/c_s² - k²), and k <= w.

All of these are at least the bracket. ∎ Two million random momenta agree.

**Order G.** STANDS. My floor on a is 2.6, 0.65 and 0.066 nm at c_s = 0.5, 0.1 and 0.01, as on the page (`floor.py`). *One improvement:* the light that ionises hydrogen is measured near z = 0. It's over a hundred times fainter than the rounded level used here at 14 eV. Using it raises the floor by about 1.6. Caponi used this limit already.

**Order G² [mine].** Let two spacelike kicks make a pair of mass m. Then -2 p1·p2 > s >= 4m², so |k1||k2| > m². With the bound above,

  **|g1 g2| <= [1 + (1 - c_s²) a² m²]⁻⁸,** which is 3 x 10⁻⁵² for electrons at c_s = 0.1.

A Monte Carlo sum (`two_kicks.py`) finds the total finite. Over the age of the universe, electrons in a trace-only model give 10⁻⁸⁶ eV/cm³, and a spin-2 estimate gives 10⁻⁴⁸. The budgets are 10⁻⁷ to 10⁻⁴. *Light pairs aren't cut off by a mass, but their kicks are cut at a few hundred eV. By power counting they're about 10⁻⁵¹ of the order G glow.*

**Noise on the light cone.** *The page's N = |F| isn't a noise at all, taken literally.* Steady noise needs a positive measure. |1/p²| adds up to infinity across p² = 0, so no steady N can be at least |F| there. Light pairs don't notice, because their strength vanishes as s². Sources that send out gravitational waves do. *Einstein's law has the same trouble, so this isn't special to the sound cone, and it touches every page that uses N = |F|.* The cure is finite time, or a tiny damping of the waves. The cost is a logarithm, about 47 for 100 Hz waves over the age of the universe (`particles.py`). That's harmless.

**Noise at spacelike p.** The sum of |T_ab|² in the cosmic frame is allowed, but it's a poor choice near the light cone. Better: use the sum of squares in the three directions at right angles to p, with the cosmic clock projected there. It also beats Einstein's form in every direction, and stays small near the cone.

**Conserved, and free of gauge choices?** Yes at lowest order. g is a number at each p, so F times g still acts only on conserved sources. The noise is a form on conserved sources too. At second order matter alone isn't conserved, as in any linear theory of gravity.

**Does the medium only take energy? No.** F has both signs: currents and pressure enter against density. And the phase of g winds through four full turns as momentum grows. So Im F has either sign, and some sources gain energy on average. N >= |F| still keeps every transition rate positive. *A rough estimate* for shear flow in a neutron star that outruns the sound: it grows at about 10⁻⁹ per second, far slower than ordinary viscosity damps it. Whether matter plus medium is stable is **CAN'T TELL**.

**Heat.** Slow matter gains 10⁻²⁰ W/kg at c_s = 0.1 and 3 x 10⁻¹⁶ at c_s = 0.003. That's like a Diósi-Penrose size of 4.6 nm and 0.14 nm. A neutron star gains 10¹⁵ W or less. The neutron-star limit is near 10⁻¹³ m, so there's a wide margin. The germanium test looks above 19 keV, where g is below 10⁻²⁰.

## 3. Against nature

*Particles faster than the sound (`particles.py`), at the least a for c_s = 0.1.* On shell, T times Einstein's form is m⁴/2E², so the Cherenkov loss **falls** with energy.

| | Share of energy lost to drag | Most that noise can take | Kicks |
| --- | --- | --- | --- |
| Proton, 10²⁰ eV, 100 Mpc | 2 x 10⁻⁴⁸ | 0.5% (2% at c_s = 0.01) | 10¹⁷ |
| Neutrino, 10¹⁵ eV, 1 Gpc | 10⁻⁷³ | 5 x 10⁻⁷ | 10⁸ |
| Electron, 1 TeV, 1 kpc | 2 x 10⁻⁴² | 5 x 10⁻¹⁶ | 10⁻⁴ |
| LHC proton, 10 hours | 2 x 10⁻³⁸ | 10⁻²¹ | 10⁻⁹ |
| LEP electron, 10 hours | 5 x 10⁻⁴⁶ | 2 x 10⁻²³ | 10⁻¹³ |
| Visible light, 3 Gpc | 10⁻⁷⁰ | 10⁻²¹ | 10⁻²² |

The usual cosmic-ray limits on slow gravity modes don't apply. They let the particle radiate up to its own momentum. Here the pull stops at about 1/a.

- **Relativistic matter in stars and atoms.** The same tiny rates. Nothing to see.
- **Spinning stars.** A fast pulsar's surface moves at up to about 0.2 of light speed. A steady, round star makes no wave in the medium, so it doesn't brake.
- **Planets.** The 1/r² tail turns an orbit by 10⁻¹⁰ of Einstein's precession for the Sun, and 3 x 10⁻⁵ for low Earth orbit, at the largest a. The laboratory is far better.
- **Gravitational waves.** Speed exact. At the least a, their strength changes by about 10⁻¹² at 1 kHz.
- **Early universe.** The pull weakens once the expansion rate passes about 2 eV, near 4 x 10⁴ GeV. Element-making is untouched. Inflation at high energy would need a different law, but this one is only written for flat space.
- **Dense bodies that outrun the sound. This is the weak spot [mine].** The drag is

  dv/dt = -(4 pi G <rho>/3)(8a/c) c (M² - 1)^(3/2)/M², M = v/c_s > 1.

  At the least a, 8a/(c c_s) is near 1.7 x 10⁻¹⁶ s whatever c_s is. A neutron star then brakes in **1 to 3 years**. B1508+55 moves at 1083 (+103, -90) km/s across the sky ([astro-ph/0509031](https://arxiv.org/abs/astro-ph/0509031)). So c_s is above about 3 x 10⁻³, give or take the Sun's own drift.

### The allowed strip (`map.py`)

| c_s | Least a (sky) | Largest a | Set by | Room |
| --- | --- | --- | --- | --- |
| below 0.003 | none | none | fast pulsars | closed |
| 0.01 | 0.066 nm | 7 nm | GW170817 | 107 |
| 0.03 | 0.20 nm | 39 nm | GW170817 | 190 |
| 0.1 | 0.65 nm | 44 nm | Newton at 1 mm | 68 |
| 0.5 | 2.6 nm | 44 nm | Newton at 1 mm | 17 |
| 0.99 | 10 nm | 44 nm | Newton at 1 mm | 4 |
| 0.9999 | 30 nm | 44 nm | Newton at 1 mm | 1.5 |
| above about 0.99998 | none | none | sky and Newton | closed |

### The prediction, written before I looked for data

*Logged at 15:37 UTC on 27 December 2026, before any search for a merger limit on such a term. The text as logged is in [prediction-as-logged.md](referee-sound-code/prediction-as-logged.md), with its checksum. It wasn't pushed, so the time is my word only.*

1. **No neutron star keeps a speed well above c_s for longer than about a year.** One orbiting a massive black hole at 0.1 to 0.3 of light speed for months, on Einstein's orbit, would close every c_s below that speed.
2. **Merging neutron stars.** If c_s is 0.02 or less, a pair followed from 3 Hz loses at least **200 radians** of signal, and at least 5 radians at c_s = 0.03. The loss grows as v⁻¹³, and switches off where each star's speed drops to c_s.
3. **Seeing no such loss** would close c_s below about 0.03 for every a.

**What I found afterwards.** A steady pull along the line of sight gives the same v⁻¹³ term. Vijaykumar and others ([2302.09651](https://arxiv.org/abs/2302.09651)) limit it with GW170817: -1.5 x 10⁻⁶ to 2.2 x 10⁻⁶ per second (90%). A drag at rate Gamma looks like 1.85 Gamma [mine], so **GW170817 already sets the largest a below c_s = 0.03**. The least a needs 2 x 10⁻⁸ per second there, 100 times smaller. They expect about 10⁻⁹ from the next generation of detectors, which would be enough. **So one clean test exists, but only for c_s below about 0.03.**

For faster sound I know of only one route: a 1/r² term at 1 mm. It would have to be limited to about 3 x 10⁻⁶ of Newton's pull, 150 times better than now, to close c_s above 0.04. *This uses a weak-field drag on strong-field stars, and the published fit assumed no switch-off.*

## 4. Why such a law must have a slow branch [mine]

This is worth more than the example. *PROVED given its conditions, unrefereed.* Let g be a real, causal response, the same in all directions in the cosmic frame, and |g| <= 1 at every real momentum. Let the average delay T(0) for a pair at rest be finite. Write T(v) for the delay on the ray k = vw.

**(a) The leading form exists.** By Poisson's formula, (1 - G(iy))/y only grows as y → 0. With Harnack's inequality, (1 - g(λp))/λ tends to a function L(p) in the tube. L has Re L >= 0 and scales in proportion to p. So L = k ℓ(w/k), and ℓ(1/v) = -i T(v)/v. For a body at speed xc the leading drag is d(x) = -Im ℓ(x), the limit of Im g/k at w = xk.

**(b) A formula.**

  **T(v) = sqrt(1 - v²) [ T(0) + (2/pi) v² ∫₀¹ x d(x) dx / (sqrt(1 - x²)(1 - v²x²)) ].**

*Proof.* Let f(u) = ℓ(u)/sqrt(1 - u²). For real u > 1 it equals u T(1/u)/sqrt(u² - 1), which is real. So f continues across |u| > 1, and is analytic except on [-1, 1]. It tends to T(0) at infinity. Cauchy's formula round the cut gives the result, since the jump there is -2i d(x)/sqrt(1 - x²). T(v) stays finite as v → 1, so nothing extra sits at the ends: in two real forward directions L is a Pick function, so T is concave in v and never rises. ∎ `basics.py` confirms it to five figures for the sound cone, and for a second law that isn't built this way.

**(c) Smooth means drag.** If g is differentiable at the origin, L = -iT(0)w and d(x) = T(0)x. So **if some range of slow speeds feels no leading drag, g is not differentiable at the origin,** unless g = 1.

**(d) A slow branch is needed.** If *no* body slower than light feels a leading drag or push, then T(v) = T(0) sqrt(1 - v²) and L = T(0) sqrt(k² - w²). *To leading order the law is relativistic,* and fast pairs hardly see any delay. The sky then needs c T(0) of at least **20 micrometres**, from photons near 30 keV, and 1.4 mm from photons near 5 MeV (`rays_ref.py`). Newton's law at 1 mm allows 0.7 micrometres. So:

> **A causal average pull that's never stronger than Einstein's, darkens the vacuum and keeps Newton's law at a millimetre must brake, or push, something that moves slower than light.**

*Conditions.* One filter for both spins, a classical record, the glow result's two leaps, and a leading form that holds down to 1 mm. It doesn't say at what speed the drag starts: anything up to 0.9999 will do.

**Simpler laws.** One factor, [1 + aZ(c_s)]⁻ⁿ, is enough at order G. But then |g| = 1 all along w = c_s k, at any momentum, so order G² isn't cut off there. The second factor earns its place.

## 5. Proposition 4

**The proof STANDS.** On each ray a positive Im w is in the tube, so G is analytic, and bounded by 1. The sum rule follows, and averaging over rays with any weights is allowed. Part (a) holds too. The rule gives n a[sqrt(1/c_s² - v²) + sqrt(1 - v²)] for the sound cone, to six figures.

**The number STANDS.** I found the best allowed law directly, where the author used the dual. My values fall as the grid gets finer: 2.3, 2.05, then 1.93 x 10⁻²² s. Theirs is a lower bound at 1.8. The 10 micrometre and 1 metre rows agree in the same way.

**The centimetre is FALSE.** The page left out the size of the density's gradients. For a star with density sin(x)/x, the next term *equals* the first at L = 0.8 cm (0.9 cm for 12 km). It's a tenth of it at 0.4 cm.

## 6. Repair text

**1. Credit,** at the head of section 5 and in PRIOR-WORK.md, in place of the claim about linking the delay to the glow:

> Caponi's note ([Zenodo 25095781](https://zenodo.org/records/25095781), v7.9, section 2) already says that a record that sources gravity needs a zero average delay, because otherwise a moving body brakes against the double pulsar. It also shows that every causal filter of frequency with zero average delay must amplify some frequency, by an identity like ours, and that the amplification can be arbitrarily small. What we add is a least delay in seconds from the sky, for filters that never amplify, and filters that depend on wavelength.

**2. The centimetre:** "For T = 1.8 x 10⁻²² s and R = 10 km, **L must be below about half a centimetre.**" Change "about a centimetre" to match everywhere, DEAD-ENDS.md included.

**3. Noise:** "N = |F| can't be steady exactly on the light cone, where 1/p² isn't integrable. A finite time, or a tiny damping of gravitational waves, turns this into a logarithm. It doesn't affect pairs of light."

**4. Stable:** "Bounded in every frame, as a response to a given source. The average response gives energy to some sources and takes it from others. Stability with matter's reaction included isn't shown."

**5. Order G²:** replace "That should make order G² tiny too, but it's a power-counting estimate" with the two bounds in section 2.

**6. Rough checks:** "Pulsars faster than the sound would stop within a few years, so c_s is above about 3 x 10⁻³. GW170817 caps a at about 7 nm for c_s = 0.01. A 10²⁰ eV proton loses almost nothing to drag. The noise can take at most about 2% over 100 Mpc."

**7. Newton:** say that 4.5 x 10⁻⁴ is a 68% limit. I opened the table, and it's quoted correctly.

**The sentence a paper could safely print:**

> At lowest order we give an explicit causal response, never stronger than Einstein's, whose vacuum glow is finite and below the measured sky, and which exerts no drag on bodies moving slower than a chosen speed c_s; it is a response written by hand, not a theory, it needs a preferred frame and a small 1/r² correction to Newton's law, and its stability once matter reacts back is not known.

## 7. Who has what

*We found no earlier example of the sound-cone filter as a way to darken the vacuum, or of the formula in section 4.* Searched on 27 December 2026: arXiv abstracts (18 queries, some of which returned nothing because of how they were worded), INSPIRE full text (7), Zenodo (5, which match loosely) and the web (5). GitHub wasn't searched. INSPIRE misses papers.

| Work, opened | What it has |
| --- | --- |
| **Caponi**, [Zenodo 25095781](https://zenodo.org/records/25095781) | **The delay, the pulsar, and the forced amplification,** for filters of frequency alone. Also a bound from ionising light. Its version history puts the first in v6.6 and the second in v7.1 (18 November 2026). No wavelength-dependent law, no sound mode, no least delay for filters that never amplify |
| **Yang and others**, [1504.02545](https://arxiv.org/abs/1504.02545) | The drag from a delay, and binary-pulsar limits. Credited on the page |
| **Mistele**, [2103.16954](https://arxiv.org/abs/2103.16954), and [2208.14308](https://arxiv.org/abs/2208.14308) (abstract only) | **The nearest in spirit on drag.** Stars outrun a slow mode that carries part of gravity in MOND models, and lose energy. No neutron stars or vacuum glow in the first |
| **Milgrom**, [1102.1818](https://arxiv.org/abs/1102.1818) | Cosmic-ray limits on slow modes weaken by huge factors if the change to gravity is cut off at low wavenumber. Same reason as in section 3 |
| **Moore and Nelson**, [hep-ph/0106220](https://arxiv.org/abs/hep-ph/0106220); **Elliott, Moore and Stoica**, [hep-ph/0505211](https://arxiv.org/abs/hep-ph/0505211) | Cosmic rays limit slow gravitational waves and slow ether modes, for modes with no such cut-off |
| **Blas and Sanctuary**, [1105.5149](https://arxiv.org/abs/1105.5149); **Yagi and others**, [1311.7144](https://arxiv.org/abs/1311.7144); [1711.08845](https://arxiv.org/abs/1711.08845) | Hořava and Einstein-aether gravity: modes slower than light are excluded by that argument. Binary-pulsar limits. *These are real theories with a preferred frame, which ours isn't* |
| **Berezhiani, Elder and Khoury**, [1905.09297](https://arxiv.org/abs/1905.09297) | Landau's rule for a body in a superfluid, and how gravity weakens it: they find a drag below the speed of sound in some conditions. A warning for our "exactly no drag" once the medium itself gravitates |
| **Serra**, [2607.27253](https://arxiv.org/abs/2607.27253) | The same idea for light instead of gravity: a slow gapless mode in a preferred frame, Cherenkov recoils, very strong limits |
| **Vijaykumar and others**, [2302.09651](https://arxiv.org/abs/2302.09651) | The merger limit used in section 3 |

I only word-searched the Hořava, aether and superfluid papers for the points above. I didn't open Vladimirov's work, which may contain section 4(a) and (b).

## 8. What this leaves open

- **Is there a law with a dark vacuum in which the slow branch comes from a real medium with its own energy?** That would settle stability.
- **What is the least drag, at each speed, that a dark vacuum needs?** The formula in section 4 turns this into a problem that can be solved. The answer would say what neutron-star mergers must see for *any* such law, not just this one.
- **Can the merger data be refitted with a v⁻¹³ term that switches on at a chosen speed?**
- Is (d) true without assuming that the leading form holds down to 1 mm?
