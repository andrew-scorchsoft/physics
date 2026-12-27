# Can a plain delay in the average pull save classical gravity? A blind answer

**27 December 2026. AI work. No specialist has checked it.** Written from CLAUDE.md, `../glow/README.md` and `../glow/PROOF.md` (sections 1, 2, 3 and 7) only. We've not searched for whether someone has published this.

## Short answer

**No. The delay that dims the glow would stop neutron stars in their tracks.** A body feels its own pull from where it was a moment ago, so it's dragged backwards. The Double Pulsar's orbit shows no such drag.

| Pull trusted down to | Least mean delay the sky allows | Most the Double Pulsar allows | Clash |
| --- | --- | --- | --- |
| 40 micrometres | **3.9 x 10⁻²¹ s** | **1 x 10⁻²⁸ s** | **4 x 10⁷** |
| 10 micrometres | 1.9 x 10⁻²⁰ s | the same | 2 x 10⁸ |
| 1 metre | 2.6 x 10⁻²⁶ s | the same | 270 |

A sky ten times brighter halves the first column. **Best way out:** let the delay kernel take both signs, so that its mean is zero. That stays causal, goes dark and drags nothing. So this rules out *positive* delays, not every law with a rest frame.

## (a) The least delay: NUMERICAL

**The law.** F = F_Einstein x H(w), with H(w) = ∫h(t) e^{iwt} dt, h >= 0, total 1, mean T. For a pair of mass² s, F2 = -(8 pi G/s) H. So the least glow is G s x S, with

  S(w) = |H| + Im H.

Undelayed, S = 1. The sign matters: Im F > 0 is friction (f = -γv gives Im F = wγ). A delayed push-back pumps energy, so a short delay makes *more* light.

**Which kernels can work?** (PROVED, from the formula)

- A sharp delay never works: S = 1 + sin wT keeps coming back.
- A single exponential doesn't either: S falls only as 2/(wT), and the number of photons keeps growing.
- The kernel must start smoothly. The kindest simple start is h ~ t². Then H tends to -i|H|, which is pure friction, and S falls as 1/w⁵.

**The best kernel.** Finding the least T is a convex problem, so it can be bracketed (`sky_delay.py`).

| Length | No positive kernel does it with less than | Found kernel that passes everywhere | Simple t² e^(-t/τ) |
| --- | --- | --- | --- |
| 40 micrometres | 3.94 x 10⁻²¹ s | 4.11 x 10⁻²¹ | 5.1 x 10⁻²¹ |
| 10 micrometres | 1.87 x 10⁻²⁰ s | 1.95 x 10⁻²⁰ | 2.4 x 10⁻²⁰ |
| 1 metre | 2.62 x 10⁻²⁶ s | 3.4 x 10⁻²⁶ | 3.4 x 10⁻²⁶ |

- The lower figures come from a dual certificate, on a fine grid. It isn't a written proof.
- The last column is separate code (`check_kernels.py`), using only the sky curve and constants from the glow scripts.
- **By hand:** T is about pi hbar/E, where E is the highest pair energy the sky allows with no delay: 0.52 MeV, 0.11 MeV and 78 GeV. Our code also gives 0.70 MeV at 52 micrometres, as `PROOF.md` does.
- With the wrong sign for Im H, the kernel we found at 40 micrometres needs 5.5 x 10⁻²⁰ s. The sign doesn't rescue the theory.

**Assumed.** Flat space, lowest order, noise independent of the record and as quiet as possible. Einstein's response to *light* holds for pair masses up to hbar c/L, apart from H. The whole measured sky from 3 keV to 820 GeV may be glow. We add up light since redshift 1 and count pairs that form within 100 Mpc. Above 1 TeV only the total energy is capped, at the 5.8 x 10⁻⁷ eV/cm³ quoted in [1603.03989](https://arxiv.org/abs/1603.03989), eq (1). Below 3 keV there's no limit.

**It's wider than a time delay (PROVED).** Smear the source in space and time with any positive, isotropic weight inside its future light cone. A nearly light-like pair sees only u = t - n·x, which is never negative and has mean T. So the same bound holds, and so does the drag below.

## (b) What it does to moving bodies: PROVED for slow bodies in weak fields

The law is Einstein's linear equation with a late source, G_ab = 8 pi G ∫h(t') T_ab(t - t') dt'. It's still conserved. Slow bodies feel Newton's pull of where everything was.

**1. Self-drag.** A body moving at w through the cosmic frame has its own pull centred wT behind it. Expand Newton's potential to first order in the lag and use ∇²Φ = 4 pi G ρ:

  **a = -g T w, with g = (4 pi G/3) ∫ρ² dV/M >= G M/R³.**

A uniform ball is the least case (Cauchy-Schwarz). Internal forces balance and can't cancel it. It doesn't depend on the kernel's shape while the lag is small beside R.

**2. Late pull between two bodies.** This speeds them up. For a circular orbit, dP/dt = +24 pi² (m1 m2/M²) T/P.

**3. Drag on an orbit.** dP/dt = -3 P T (g1 m2 + g2 m1)/M, at any eccentricity. **It's the same in any slowly moving frame, so the pulsar bound doesn't need the frame to be the cosmic one.** The motion through that frame adds a constant sideways push, which we don't use.

| Body | g | Effect |
| --- | --- | --- |
| Earth | 2 x 10⁻⁶ /s² | negligible. An illustrative yearly drift limit of 10⁻¹³ (from memory, no source opened) gives only T < 10⁻¹⁵ s |
| Sun | 6 x 10⁻⁶ /s² | negligible |
| White dwarf | about 0.2 /s² | too weak to clash |
| **Neutron star** | **6 x 10⁷ to 3 x 10⁸ /s²** | at the 40 micrometre delay it loses its speed in about 130,000 years |

In the Double Pulsar, self-drag beats the late mutual pull by 2 x 10¹⁴.

**Second checks** (`pulsar.py`): the drag formula against a Fourier integral (1.6448 against 1.6449) and a Monte Carlo sum (1.642 ± 0.011), and both orbit formulas against integrated orbits (within 0.1%).

## (c) The most delay allowed: NUMERICAL

**Double Pulsar**, [2112.06795](https://arxiv.org/abs/2112.06795). Eq (44): intrinsic dP/dt = -1.247782(79) x 10⁻¹². Eq (48): the ratio to Einstein's prediction is 0.999963(63). They state agreement to 1.3 x 10⁻⁴ at 95%. So drag can add at most 1.6 x 10⁻¹⁶, and the drag rate is below 6 x 10⁻²¹ per second.

With the values least favourable to us (uniform stars, 14 km), **T < 1 x 10⁻²⁸ s**. A 12 km star with a more realistic profile gives about 4 x 10⁻²⁹. For comparison, NICER finds 11.36 (+0.95, -0.63) km for PSR J0437-4715 ([2407.06789](https://arxiv.org/abs/2407.06789)).

**Other pulsars agree:**

| Pulsar | Source | T below (2 sigma) |
| --- | --- | --- |
| J1713+0747 | [1802.09206](https://arxiv.org/abs/1802.09206), leftover dP/dt 0.03(15) x 10⁻¹² | 1.3 x 10⁻²⁷ s |
| B1913+16 | [1606.02744](https://arxiv.org/abs/1606.02744), ratio 0.9983(16) | 2 x 10⁻²⁷ s |
| J0437-4715 | [2407.07132](https://arxiv.org/abs/2407.07132), orbit distance against VLBI | 6 x 10⁻²⁷ s |

An accidental cancellation in one system wouldn't hide it. Drag grows with the period, and gravitational-wave loss falls with it.

## (d) The clash, and the ways out

**They clash.** At the 40 micrometre delay the Double Pulsar would have dP/dt = -6 x 10⁻⁹, five thousand times what's measured. The next best pulsar still gives a clash of 3 x 10⁶ at 40 micrometres and 20 at 1 metre.

**A longer trusted length doesn't help much.** The two limits cross at about 60 metres. By about 70 to 80 metres the glow needs no cure anyway. (That uses 100 Mpc, and ignores how the microwave background bends light.)

**Long tails don't help.** For delays longer than about 0.01 s a star's drag stops growing. But the mean with such tails cut off must obey the same lower bound.

**Ways out, best first** (`loophole.py`):

1. **A causal kernel with both signs and zero mean delay.** H = (1 - 4ix)/(1 - ix)⁴, with x = wτ. At 40 micrometres it's dark for τ = 2.7 x 10⁻²¹ s. The leftover drag acts like a delay of about 10⁻⁵⁸ s. We know of no rule against it: positive probabilities constrain the noise, not the sign of the average response. We haven't built a full theory with it.
2. **Instant smoothing over a tiny length in the cosmic frame.** About 6 x 10⁻¹³ m is enough at 40 micrometres. There's no lag, so no drag. The price is influence outside the light cone over that length.
3. **Delay only at short wavelengths.** Neutron-star drag tests kilometre scales, not micrometres.
4. **Don't trust Einstein's pull on light at these lengths.** No test there says it holds.

## Weakest steps

1. **The glow side:** using Einstein's response on light, in fast-changing fields, down to L. Only static pulls between masses have been tested. This isn't about the delay; it's inherited from the glow result.
2. **The star side:** using a weak-field formula in neutron stars, where GM/(Rc²) is about 0.15. We expect errors of a factor of about 2, not worked out. That matters little against 10⁷, and could matter near 60 metres. **Without neutron stars there's no clash.**

## What it leaves open

- Does any full classical-quantum theory give a zero-mean kernel, and does it stay stable when matter's reaction is included?
- What is the drag coefficient of a neutron star in full general relativity with a delayed source?
