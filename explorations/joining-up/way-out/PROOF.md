# Working: which ways out of the glow survive?

**27 December 2026. AI work, written by one agent. [One AI referee](REFEREE.md) has read it, and the repairs are in ([list](#11-what-changed-since-the-referee)). A [second AI referee](REFEREE-SOUND.md) read Proposition 4 and the sound-cone law and couldn't break them. Their repairs are in too. Nobody has refereed the repairs. No specialist has checked any of it.** It uses the two theorems in [glow](../glow/PROOF.md) and [no-entangling](../no-entangling/PROOF.md).

| Part | Label |
| --- | --- |
| Section 2: how fast the average must fall | PROVED at lowest order. Read by one AI referee |
| Section 3: an explicit pull that is causal, bounded in every frame and quiet | PROVED at lowest order, as a response to a given source. The idea, a causal filter with zero average delay, is KNOWN (Caponi). Read by one AI referee. The totals are NUMERICAL |
| Section 4: known physics | NUMERICAL, simple estimates |
| Section 5: a delay drags moving stars, and pulsars forbid it | The drag formula, the need for a zero average delay, and the amplification that forces are KNOWN. The least delay in seconds is PROVED given the setting, the two leaps and a weak-field star. The sky and pulsar numbers are NUMERICAL. Proposition 3 is the referee's, checked by the author, not by a second referee |
| Section 5, Proposition 4: filters of frequency *and* wavelength | PROVED given its conditions. Read by one AI referee |
| Section 5, the loophole: a causal law with no overshoot, no brake on stars and a dark vacuum | Causal, bounded and brake-free: PROVED at lowest order. Read by one AI referee. The sky and Newton numbers are NUMERICAL. The cut-off of order G² is the referee's, PROVED and checked by the author. Its total is the referee's estimate |
| Section 7: a medium driven by the stress itself can't help | PROVED at first order, given the setting. Read by one AI referee. The repaired definition hasn't been refereed |
| Section 8: would drag that helps empty air showers? | A remark. NUMERICAL, order of magnitude |

Units hbar = c = 1. Signature (-,+,+,+). p = (w, k) in the cosmic rest frame, p² = k² - w², s = -p² for timelike p. F = (8 pi G/p²) g(p) times Einstein's tensor structure, so g = 1 is Einstein's average. "Forward tube" means complex p whose imaginary part is a future timelike vector.

## 1. Two facts we use

- **Causal means analytic.** A response bounded by a power vanishes outside the future light cone exactly when its Fourier transform is analytic in the forward tube with such bounds. So sums and products of causal responses are causal. Analytic there also means no growing mode *in any inertial frame*, since a frame change maps the tube to itself.
- **The least noise.** N = |F| is allowed (record noise |F|/2, decoherence |F|/2), and the vacuum then absorbs |F| - Im F. N = |F| can't be steady exactly on the light cone, where 1/p² isn't integrable. A finite time, or a tiny damping of gravitational waves, turns this into a logarithm. It doesn't affect pairs of light, whose strength vanishes there. (The referee's point. The logarithm is about 47 for 100 Hz waves over the age of the universe. Einstein's own law has the same trouble.)

## 2. The smallest departure

**Proposition 1 (PROVED at lowest order).** Fix pair masses in a band where F isn't zero. The number of pairs per unit volume and time is finite, for the best choice of noise, only if the integral of w (|F| - Im F) dw is finite at almost every s in the band. For the energy, replace w by w².

*Proof.* d⁴P = (k/2) ds dw dΩ, and the least rate is |F| - Im F times a function of s. ∎

So **on average over w, the average must fall faster than w⁻² (number) or w⁻³ (energy) at high boost, or turn into pure friction.** (A finite integral still allows thin spikes.) That's a condition only at high boost. Below any chosen boost the law can be as close to a relativistic one as you like. It can't be *exactly* relativistic on an open patch of real momenta, because the two analytic functions would then agree everywhere.

## 3. A law that works

Let

  step(h; n, m) = hⁿ Σ_{j<m} C(n-1+j, j) (1-h)^j,

which is 1 - O((1-h)^m) near h = 1 and O(hⁿ) near h = 0. Take **g = g1(p²) g2(w)**:

- **Softening, relativistic.** g1 = step(kap/(kap + sqrt(p²)); 6, 3).
- **A clock filter in the cosmic frame.** g2 = (1 - 5x)/(1 - x)⁵ with x = i w tau. That's step(1/(1-x); 4, 2). At low frequency g2 = 1 + 10 (w tau)² + 40 i (w tau)³ + ... **There's no term linear in w, so no average delay.** At high frequency it falls as w⁻⁴.

**Proposition 2 (PROVED).** F = F_Einstein g is causal, bounded in every frame, equal to its softened static law at w = 0, and has a finite glow at order G with N = |F|.

*Proof.* In the tube w has a positive imaginary part, so 1 - i w tau has real part above 1. And p² is never zero or negative there. (Suppose p = a + ib with p² = -M² <= 0. Then a·b = 0 with b timelike, so a is spacelike or zero, and p² = a² - b² > 0. Contradiction.) So sqrt(p²) can be chosen with positive real part, and the bases of both step functions have size below 1. g is a polynomial in them, so it's analytic and bounded. The retarded Einstein response is causal, and so is the product. At fixed s, |F| falls as w⁻⁴ and as s⁻⁴ overall, so the number and energy converge. ∎

Multiplying by a number that depends on p keeps the source conserved, so the law is still gauge invariant.

**Checks (`law.py`).** *Method 1:* a million random points in the tube, with no pole or branch cut met. *Method 2, sharing no steps:* the response to a flash, summed directly in a frame moving at 0, 0.6 and 0.95 of light speed. It leaks outside the light cone by 4 x 10⁻⁶ or less, against 0.03 to 0.13 inside, and doesn't grow. A Gaussian smear in space, as a control, leaks 0.18. [Gavassino](https://arxiv.org/abs/2111.05254) (Theorem 2) has the general statement that a causal theory stable in one frame is stable in all.

**What this doesn't show.** It's bounded in every frame, as a response to a given source, at lowest order. The average response gives energy to some sources and takes it from others. Stability with matter's reaction included isn't shown. On timelike p the least noise is the relativistic spin-2 size times |g|. On spacelike p it must use the sum of squares |T_ab|² in the cosmic frame, since the relativistic size has no fixed sign there.

**How high can the clock cut-off be?** `glow_limit.py` adds up the light since redshift 1 and compares it with the X-ray and gamma-ray sky used for the [glow result](../glow/PROOF.md#7-numbers-from-light-at-order-g). Below 3 keV it uses rounded levels from Hill, Masui and Scott ([1802.03694](https://arxiv.org/abs/1802.03694)). The ultraviolet part is poorly known. With sharp cut-offs it returns the earlier 0.7 MeV.

| Softening length 1/kap | Largest 1/tau |
| --- | --- |
| 40 micrometres | 130 keV |
| 10 micrometres | **28 keV** |
| 1 micrometre | 1.2 keV |
| 0.1 micrometres | 100 eV |
| 1 nanometre and below | about 2 eV |

For softening below about a nanometre, electron pairs also matter, and this filter doesn't fall fast enough. Use a larger n. We haven't worked that end out.

**Order G².** Two spacelike kicks can still make pairs. The two energies must multiply to at least the particle's mass squared. For electrons at 1/tau = 28 keV the product of the two |g2| is then below about 3 x 10⁻⁹. The [earlier totals](../glow/PROOF.md#6-the-size-of-the-order-g²-glow) are then cut by at least eight powers of ten for electrons and far more for pions. Without the cut, electron pairs already passed up to about 180 MeV. This is an estimate, not a proof.

## 4. Does it keep known physics?

`window.py`, for 1/kap = 10 micrometres and 1/tau = 28 keV.

- **Newton.** At rest, only g1 acts. The pull's potential is 6.9% low at 52 micrometres, 0.2% high at 100 and 0.4% high at 200. A Yukawa term of gravity's strength at the range that Lee and others exclude, 38.6 micrometres ([2002.11761](https://arxiv.org/abs/2002.11761)), changes it by 26%, 7.5% and 0.6%. So this should pass, but nobody has fitted their data to our shape. 15 micrometres looks marginal.
- **Light bending.** The Sun's field crosses the cosmic frame at w = v/R, about 3 x 10⁻¹⁹ eV. The change is 10⁻⁴⁵.
- **Gravitational waves.** The pole stays at p² = 0. So waves travel at exactly the speed of light, and the measured limits of -3 x 10⁻¹⁵ to +7 x 10⁻¹⁶ ([1710.05834](https://arxiv.org/abs/1710.05834)) hold. Their strength changes by 10⁻³¹ at 1 kHz.

## 5. A plain delay is dead

**Credit (KNOWN).** Caponi's note ([Zenodo 25095781](https://zenodo.org/records/25095781), v7.9, section 2) already says that a record that sources gravity needs a zero average delay, because otherwise a moving body brakes against the double pulsar. It also shows that every causal filter of frequency with zero average delay must amplify some frequency, by an identity like ours, and that the amplification can be arbitrarily small. It gives an example, tuned one step further than ours: its third moment vanishes too, which would remove our cubic brake below. We've opened the note and checked this.

**What we add** is a least delay in seconds from the sky, for filters that never amplify, and filters that depend on wavelength: Proposition 4 and the sound cone.

**The drag (KNOWN).** Suppose g2 = 1 + i w T + ..., so the pull arrives late by T on average. Each part of a moving body is pulled towards where the rest was. The body brakes:

  **a = -(4 pi G/3) <rho> T v**, with <rho> its mass-weighted density.  (1)

Yang and others ([1504.02545](https://arxiv.org/abs/1504.02545), equations 3.1 and 3.2) have this for a uniform sphere, and used binary pulsars to limit T. We derived it before finding their paper, and checked it on overlapping spheres with the full delay kernel (`drag.py`). Diósi ([1209.2110](https://arxiv.org/abs/1209.2110)) proposed the same delay kernel, saw that it depends on the frame, and removed that by hand.

**The delay needed.** T is the filter's average delay, the limit of (1 - g2(iy))/y as y → 0.

**Proposition 3 (the referee's. PROVED given the sky limit and the setting below).** Let g2 be any causal filter with g2(0) = 1 and |g2(w)| <= 1 at every real w: *gravity is never stronger than Einstein's at any frequency.* Its kernel can change sign. Then

  T >= (2/pi) ∫ (1 - sqrt(2f)) dw/w², over the w where 2f < 1, with f = |g2| + Im g2,

and the sky holds f down, so T can't be small.

*Proof.* The light made is proportional to f. Since f (|g2| - Im g2) = (Re g2)² and |g2| - Im g2 <= 2, we have Re g2 <= sqrt(2f). Next, g2 is causal, so it's bounded by 1 in the upper half-plane too. There 1 - Re g2 is bounded, harmonic and never negative, so Poisson's formula gives (1 - g2(iy))/y = (2/pi) ∫ (1 - Re g2) dw/(w² + y²) over w > 0. Let y → 0. The integrand only grows, so T = (2/pi) ∫ (1 - Re g2) dw/w². Put in the bound on Re g2, and drop the w where 2f > 1. ∎

*The number.* For each photon energy the sky gives a limit on a weighted sum of f, and sqrt(f) is concave. So the least T is a convex problem, and its dual gives a safe bound for any choice of weights. The author's code (`no_overshoot.py`) shares nothing with the referee's.

| Pull on light holds down to | Least average delay | Over the double pulsar's limit |
| --- | --- | --- |
| **40 micrometres** | **5.9 x 10⁻²² s** | 6 x 10⁶ |
| 10 micrometres | 2.8 x 10⁻²¹ s | 3 x 10⁷ |
| 1 metre | 4.0 x 10⁻²⁷ s | 40 |

All three agree with the referee's. The upper and lower ends of the calculation meet to three figures for the first two. For 1 metre only the lower one has settled, and that's the one we need.

**Status: checked by the author, not by a second referee.**

**What it says about survivors.** With the pulsar limit below, *any filter of frequency alone that darkens space must overshoot.* (For zero average delay, KNOWN from Caponi. Our number extends it to any delay the pulsar allows.) **At some frequency the pull is stronger than Einstein's average.** In our example |g2| peaks at 1.55.

**But the overshoot can be tiny (KNOWN from Caponi).** Here is an example of ours. Take a dark delay h(w) with mean T and multiply it by (1 - i w b t0)/(1 - i w t0), with b = 1 + T/t0. The term linear in w cancels, and |g2| never passes b. With T = 5 x 10⁻²¹ s and t0 = 5 x 10⁻⁷ s, the overshoot is 1 part in 10¹⁴, and a star at 370 km/s feels a delay of only about 5 x 10⁻²⁹ s (`sound_cone.py`). So this route is closed only by *tuning* being unlikely, not by any test of the overshoot. Kernels h >= 0 have no such gap.

**Proposition 3a (our earlier version, "Proposition 3" in the referee's report. PROVED given the same).** Let g2 be the transform of any kernel h(t) >= 0 with total 1 and mean delay T: *a filter that only delays*. Then |1 - g2(w)| <= wT. For w < 1/(4T) that puts Re g2 above 3/4 and |Im g2| below 1/4, so f is above 1/2. The sky limit then gives T >= 2.6 x 10⁻²² s at 40 micrometres and 1.2 x 10⁻²¹ s at 10. ∎ It's weaker, but it bounds g2 at each frequency, which the next part needs. It also holds for a kernel h(t, x) >= 0 spread in space inside the light cone with no preferred direction: for timelike p the phase wt - k·x is never negative, and its mean is wT (the referee's remark).

*A blind check agrees.* [Another agent](../delay-blind/REPORT.md), given only the question, found the best kernel of this kind directly. It needs T >= 3.9 x 10⁻²¹ s at 40 micrometres, 1.9 x 10⁻²⁰ s at 10, and 2.6 x 10⁻²⁶ s at 1 metre. That's 4 x 10⁷ times the pulsar limit at 40 micrometres. It's stronger than ours, as it should be, since we used only |1 - g2| <= wT.

**Proposition 4 (from the coordinator's sketch. PROVED given its conditions. Read by one AI referee, who got the same number another way).** Now let the filter depend on wavelength too. Let g(w, k) be causal (analytic, with at most power growth, in the forward tube), with |g| <= 1 at real timelike momenta. Let it have a first derivative at the origin, approached from inside the tube, with g = 1 + i w T + o(|p|). (An isotropic filter has no term linear in k. Otherwise average over k and -k.) Then for **every** speed v < 1,

  T = (2/pi) ∫ (1 - Re g(w, v w)) dw/w² >= (2/pi) ∫ (1 - sqrt(2f(w, v w))) dw/w², over the w where 2f < 1.

(a) If T = 0, then g = 1 everywhere. (b) The sky holds f down, so T can't be small.

*Proof.* On the ray k = v w n, a positive Im w puts p in the forward tube. So G(w) = g(w, v w n) is analytic in the upper half-plane, grows no faster than a power, and is bounded by 1 on the real line. By Phragmén and Lindelöf it's bounded by 1 throughout. The proof of Proposition 3 now applies to G. **It needs only boundedness: G needn't fall to zero.** Near the origin G(iy) = 1 - yT + o(y), with the same T on every ray. For (a), the integrand is never negative, so Re G = 1 on almost every ray. With |G| <= 1 that gives g = 1 on an open set of real momenta, and so everywhere. ∎

*The number* (`rays.py`). Every ray must obey the bound, so average over v with any weights, and use the sky for each photon energy with any weights. That gives a true lower bound on T, up to quadrature. Only s below (hbar c/length)² is used, so nearly light-like rays count most.

| Pull on light holds down to | \|g\| <= 1 at all timelike momenta | \|g\| may reach 3 at larger pair masses | \|g\| may reach 10 there |
| --- | --- | --- | --- |
| **40 micrometres** | **1.8 x 10⁻²² s** | 5.0 x 10⁻²³ | 1.2 x 10⁻²³ |
| 10 micrometres | 8.7 x 10⁻²² s | 2.5 x 10⁻²² | 6.2 x 10⁻²³ |
| 1 metre | 1.2 x 10⁻²⁷ s | 4.0 x 10⁻²⁸ | 1.8 x 10⁻²⁸ |

All are above the pulsar's 1 x 10⁻²⁸ s, by 1.8 x 10⁶ in the main case but by only 12, 4 and 2 at 1 metre. The last two columns matter because a relativistic softening that's smooth at the origin has T = 0. By (a) it must overshoot somewhere, and it does so at pair masses near its own cut-off. If |g| <= 1 at *every* timelike momentum, no length need be assumed: the sky alone then gives about T >= 8 x 10⁻¹⁸ s. That rests on the poorly known ultraviolet sky.

**What ties that T to a star.** T belongs to the origin, w = k = 0. A star samples k of about 1/R with w = k·v, which is *spacelike*. **Having a derivative at the origin isn't enough.** We need the linear term to dominate out to 1/R. For example, let g be analytic for |p| below 1/L, with series coefficients of ordinary size in units of L. The next term that brakes is of order w k² L³, so the star feels T if L³ is well below c T (R/pi)². (The pi comes from the density's gradients, which we first left out.) For T = 1.8 x 10⁻²² s and R = 10 km, **L must be below about half a centimetre.** The next term equals the first at 0.8 cm, and is a tenth of it at 0.4 cm. A delay that acts only at micrometres then can't hide: it must show up as T at the star, or overshoot.

**The loophole: a sound cone (read by one AI referee, who couldn't break it).** Drop the derivative at the origin, and the clash goes. Take

  g = [(1 + a Z(c_s)) (1 + a Z(1))]⁻ⁿ, Z(c) = sqrt(k² - w²/c²), Re Z >= 0, c_s < 1, n = 8.

- *Causal, and bounded in every frame, as a response to a given source.* In the forward tube, (Im w)/c is at least Im w, which beats |Im k|. So by the argument in section 3, k² - w²/c² never meets the cut, Re Z > 0, and |g| < 1. In fact 1/(1 + aZ) is an ordinary local medium. It's a wave of speed c_s on a half-line, u_tt = c_s² (u_yy - k² u), with u - a u_y = source at its end. A simulation of that wave agrees with the formula to three figures.
- *It isn't shown to be stable.* The average response gives energy to some sources and takes it from others, because the phase of g winds round as momentum grows. Stability with matter's reaction included isn't shown.
- *Never above 1,* at any real momentum, timelike or not.
- *No brake.* For |w| < c_s k both roots are real and positive, so g is real. A body moving steadily below c_s feels **exactly no drag**. It's Landau's rule for a superfluid (KNOWN): too slow to make sound, no friction. (If the medium itself gravitates, there can be some drag below the speed of sound: the referee points to [1905.09297](https://arxiv.org/abs/1905.09297), which we haven't opened.) The filter is late only for w above c_s k, which includes all pairs of light.
- *Proposition 4 isn't broken.* Z isn't smooth at the origin. The delay is n a [sqrt(1/c_s² - v²) + sqrt(1 - v²)] on a timelike ray, and zero for a star.
- *Dark.* At timelike momenta |g| falls at least as (w a/c_s)⁻⁸, so the glow at order G is finite. 
- *Order G² (the referee's bounds, checked by the author).* For every real momentum, with b = (1 - c_s²) a²,

  |g| <= [1 + b max(k, |w|)²]⁻⁴.

  Two spacelike kicks that make a pair of particles of mass m have |k1||k2| >= m², since 4m² <= s <= -2 p1·p2 <= 4|k1||k2|. So

  **|g1 g2| <= [1 + b m²]⁻⁸,** which is 3 x 10⁻⁵² for electrons at c_s = 0.1.

  *Why the first bound holds.* Below the sound cone, |g|^(-1/8) is at least 1 + k sqrt(b). Between the cones, ln |g|^(-1/4) is concave in w², so it's least at an end, and both ends obey the bound. For timelike p, |1 + aZ(c_s)|² = 1 + a²(w²/c_s² - k²), which is at least 1 + b w². We tried 10⁷ random momenta as well. The referee's Monte Carlo sum finds the total finite and at most about 10⁻⁴⁸ eV/cm³ for electrons. We haven't checked that sum.
- *Newton.* At rest g = (1 + ak)⁻²ⁿ. That weakens Newton's potential by the fraction 4na/(pi r) at long range. A 1/r² potential is limited to 4.5 x 10⁻⁴ of Newton's at 1 mm ([hep-ph/0611223](https://arxiv.org/abs/hep-ph/0611223), table I). That's a 68% limit.

| c_s | Least a (sky) | Delay for a pair at rest, from c_s | Newton's change at 52 micrometres | At 1 mm |
| --- | --- | --- | --- | --- |
| 0.5 | 2.6 nm | 1.4 x 10⁻¹⁶ s | 5 x 10⁻⁴ | 2.7 x 10⁻⁵ |
| **0.1** | **0.65 nm** | 1.7 x 10⁻¹⁶ s | 1.3 x 10⁻⁴ | 6.7 x 10⁻⁶ |
| 0.01 | 0.07 nm | 1.8 x 10⁻¹⁶ s | 1.3 x 10⁻⁵ | 6.8 x 10⁻⁷ |

**Correction (27 December 2026): the floors on a in this table are too low.** They use rounded ultraviolet sky levels. Light above 13.6 eV would also ionise hydrogen near us, and that's measured to be no more than about 2 to 8 x 10⁻¹⁴ per second (sources in Caponi's note). [The whole-paper referee](../paper/REFEREE.md) found it, and we checked it with our own code: at c_s = 0.1, a = 0.65 nm gives 1.3 x 10⁻¹² per second, 1.0 nm gives 7.6 x 10⁻¹⁴, and 1.5 nm gives 3.6 x 10⁻¹⁵. So the floor is about 1.0 to 1.2 nm, and the paper uses 1.5 nm.

This uses **no** softening of gravity at micrometres (`sound_cone.py`). The referee says a stricter ultraviolet limit, which Caponi already used, would raise the least a by about 1.6. We haven't checked that. Gravitational waves still travel at exactly the speed of light.

**Which c_s and a are allowed? (The referee's table. The author got the same numbers with separate code, `sound_checks.py`.)**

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

- *Fast pulsars (the referee's, drag checked by the author).* A star that outruns the sound brakes at (4 pi G <rho>/3)(8a/c) c (M² - 1)^(3/2)/M², with M = v/c_s. At the least a it would drop to c_s within a few years. B1508+55 moves at 1083 (+103, -90) km/s across the sky ([astro-ph/0509031](https://arxiv.org/abs/astro-ph/0509031)). So **c_s is above about 3 x 10⁻³,** give or take the Sun's own drift.
- *GW170817 (the referee's, conversion checked by the author).* Drag on two merging stars at rate Gamma changes the signal's phase exactly as a steady pull of 1.85 Gamma along the line of sight would. Vijaykumar and others ([2302.09651](https://arxiv.org/abs/2302.09651), section 3.1) limit that pull to between -1.5 x 10⁻⁶ and 2.2 x 10⁻⁶ per second (90%). We've opened it and the numbers are right. This caps a at about 7 nm for c_s = 0.01. It uses a weak-field drag on strong-field stars, and their fit didn't allow for a drag that switches off.
- *Cosmic rays (the referee's, not checked).* A 10²⁰ eV proton loses almost nothing to drag. The noise can take at most about 2% over 100 Mpc.
- *Heat (the referee's, not checked).* Slow matter gains 10⁻²⁰ W/kg at c_s = 0.1, far below the limits.

We haven't checked cosmology for this law.

*Does every such law need something slower than light?* The referee has an argument that it does ([section 4 of the report](REFEREE-SOUND.md)). Another agent is refereeing it, so we don't use it here.

*Its price.* It needs a gapless medium at rest with the cosmos, felt by gravity alone, with a tail in Newton's law. It isn't a full theory, and matter's effect on itself isn't included.

**So what is closed?** Kernels h(t, x) >= 0 whose mean delay and reach are far smaller than a star. And filters with |g| <= 1 that are smooth out to about half a centimetre. **Still open:** a sound cone, a tiny tuned overshoot, a frame that stars carry along, and different filters for the two spins.

**The setting.** This is for matter that feels a classical record, with one filter for spin 2 and spin 0, on one fixed cosmic frame that stars don't drag along. It uses the glow result's two leaps, from masses to light and from static to changing fields. If either leap fails, the glow of pions at order G² still needs T >= 6 x 10⁻²⁵ s, about 6,000 times what the double pulsar allows (referee's argument, not refereed; they wrote 14,000 for a denser star). This holds for Propositions 3 and 3a. Proposition 4 shares it, apart from the pion fallback. In more detail:

- *Classical records only.* In the no-entangling theorem light alone has no floor on its glow, so these numbers don't follow. If nobody could see the glow at all, the critical density would still need T >= 3 x 10⁻²⁵ s, some 3,000 times too long. (Our figure, for light made since redshift 1. The referee has 5 x 10⁻²⁵ s for a longer time without redshift.) That needs a species light enough to be made, and no extra relativistic drag.
- *Without light.* The pion argument takes a filter of the form g1(p²) g2(w) that only delays. If wT <= 1/4, each of the two kicks keeps at least 3/4 of its strength, so the [glow of pions](../glow/PROOF.md#6-the-size-of-the-order-g²-glow) keeps 9/16. The referee finds the budget passed by 0.272 GeV, and we've checked the step from there to T. It treats pions as points, the noise as Gaussian and uniform, and the pull as trace-only. Any mix with Newton's pull changes it by a few per cent. It isn't shown for the wider classes of Propositions 3 and 4.
- *A fixed frame.* If dense matter drags the clock's rest frame along inside it, there's no brake. Diósi's choice of the source's own frame is the extreme case. That's a separate way out, and we haven't studied it.
- *One filter for both spins.* Let spin 2 lag by T2 and spin 0 by T0. Slow masses feel (4/3) T2 - (1/3) T0, which is **zero if T0 = 4 T2**, with both kernels positive. Light feels T2 alone. A star's pressure spoils the cancelling by something like 10% or more, so neutron stars still seem to close it, but that's an estimate. A delay in only one of the two spins gives no cancelling.
- *g1 is a sharp, real cut-off in s.* We guess that the phase of a smooth g1 changes the number only a little.

**What pulsars allow.**

- *Double pulsar.* Drag at rate Gamma shrinks an orbit as dP/dt = -3 Gamma P. (We checked the 3 by integrating an orbit, and so did the referee.) Kramer and others ([2112.06795](https://arxiv.org/abs/2112.06795)) find that the orbit's decay agrees with Einstein to 1.3 x 10⁻⁴ (95%), on -1.248 x 10⁻¹² every 8,835 s. So the drag rate is below 6 x 10⁻²¹ per second. With the star least favourable to us, uniform and 14 km in radius, **T < 1 x 10⁻²⁸ s** (the blind solver's figure, and the one we quote). A more realistic <rho> of 5 x 10¹⁷ kg/m³ gives 4.4 x 10⁻²⁹ s. The stars' masses come from effects that this drag doesn't touch.
- *Pulsar with a white dwarf.* J1713+0747: the measured drift of its eccentricity limits a steady push in the plane of the orbit to about 10⁻¹² m/s² ([1802.09206](https://arxiv.org/abs/1802.09206)). At 370 km/s that gives T < 2 x 10⁻²⁶ s. (Their alpha_3 is a push at right angles to the velocity and the spin, their equation 16. Ours is along the velocity, so the eccentricity is what carries over, not alpha_3.)

**The delay needed is about six million times the delay allowed** by Proposition 3, about 40 million for pure delays (the blind solver's figure), and about two million by Proposition 4. At the least delay a neutron star at 370 km/s would brake at about 3 x 10⁻⁸ m/s². Even if Einstein's pull on light were trusted only above 1 metre, the delay would be 40 times too long by Proposition 3, and 270 for pure delays. The star's density could shift this by a few. We expect the same of strong gravity, but no full theory exists to check it.

*Yang and others* used the same drag to limit T from binary pulsars in 2015. We use our own estimate, which is weaker than their table I.

**How finely tuned is the law of section 3?** Its own clock is tau. **The average delay must vanish to about four parts in a billion of the filter's own time at the top of the window, and to a few parts in 10¹⁷ at the bottom.** (4 x 10⁻⁹ at 1/tau = 28 keV, 3 x 10⁻¹⁷ at 2 x 10⁻⁴ eV, with T < 1 x 10⁻²⁸ s. The denser star gives half of each.)

**The next term,** 40 (w tau)³, gives a = (4 pi G/5) 40 tau³ v³ ∫|∇rho|²/M. It brakes a neutron star at 370 km/s by about 10⁻⁴⁰ to 10⁻³⁹ m/s² at the top of the window. At the bottom it's large enough for the double pulsar to see: 4 to 15 x 10⁻¹⁵ m/s² at 10⁻⁴ eV. So the double pulsar needs **1/tau above about 2 x 10⁻⁴ eV.** The referee finds 1.6 to 2.5 x 10⁻⁴ for three density profiles. We find 1.6 to 1.9 x 10⁻⁴ for three others, if the pair drifts at 370 km/s in the plane of its orbit, and 1.0 to 1.2 x 10⁻⁴ if it doesn't drift at all.

## 6. Which data bound the surviving law?

This is for the law of section 3, not the sound cone.

| Measurement | Number, as published | Does it apply? |
| --- | --- | --- |
| Neutron star drag | Section 5 | **Yes.** It kills delays. For the flat law it sets the bottom edge, 1/tau above about 2 x 10⁻⁴ eV |
| Short-range gravity | Range below 38.6 micrometres at gravity's strength | **Yes.** It caps the softening length near 10 micrometres |
| X-ray and gamma-ray sky | [astro-ph/9903492](https://arxiv.org/abs/astro-ph/9903492), [1410.3696](https://arxiv.org/abs/1410.3696) | **Yes.** It caps 1/tau |
| Heat and X-rays from Diósi-Penrose noise | Size above 2.5 x 10⁻¹⁰ m from germanium ([2202.01343](https://arxiv.org/abs/2202.01343)), about 10⁻¹³ m from a neutron star ([1901.05477](https://arxiv.org/abs/1901.05477)) | **Yes for the heat**: slow matter feels the same noise. The germanium test needs noise at 19 keV and above, which small tau⁻¹ removes. At 10 micrometres the heating is 10⁻⁵⁷ W per nucleon |
| alpha_1, alpha_2 | -0.4 (+3.7, -3.1) x 10⁻⁵ ([1209.4503](https://arxiv.org/abs/1209.4503)); 1.6 x 10⁻⁹ ([1307.2552](https://arxiv.org/abs/1307.2552)) | **Hardly.** Those terms go as v² at every size. Ours is 10 (kv tau)², which is 10⁻³⁵ for a neutron star |
| Gravitational Cherenkov | Order 10⁻¹³ on dimension 4, s_00 < 2 x 10⁻³¹ GeV⁻² on dimension 6 ([1508.07007](https://arxiv.org/abs/1508.07007)) | **No.** It needs gravitational waves slower than light |
| SME tables, gravity | January 2026 edition of [0801.0287](https://arxiv.org/abs/0801.0287), tables D48 to D53 | **Mostly no.** They're for changes to waves or static forces that hold at every frequency |
| SME tables, light and matter | Down to about 10⁻²⁰ for light's kappa_tr, table D20 | **No** at lowest order. Loops would feed in about G/tau² = 5 x 10⁻⁴⁸ (rough power counting). The usual worry, that such loops are huge ([gr-qc/0403053](https://arxiv.org/abs/gr-qc/0403053)), is absent because gravity switches off so early |
| Fast particles | A 10²⁰ eV proton over 100 Mpc | **No.** The noise spreads its energy by 2 x 10⁻⁵ and turns it by 10⁻¹¹ rad (`window.py`, leading logarithm) |
| Friction on particles in empty space | Liberati and Maccione, [1309.7296](https://arxiv.org/abs/1309.7296) | **No.** They limit viscosity of space for free particles. Our Im F acts only through gravity |

**The bottom edge.** A lab at 52 micrometres moves through the cosmic frame, so its sources have w up to 5 x 10⁻⁶ eV. A 1% change follows if 1/tau is about 10⁻⁴ eV. The double pulsar is slightly tighter (section 5). So with 1/kap = 10 micrometres, **1/tau can lie anywhere from about 2 x 10⁻⁴ eV to 3 x 10⁴ eV.**

## 7. Second theorem: a medium driven by the stress itself can't help

Here the pull stays relativistic at every boost. To make the glow finite, the drag D must grow faster than w² ([section 5.2](../no-entangling/PROOF.md#52-drag-with-a-frame)).

**Locally passive** means: start the hidden medium at rest. For any source history phi, and any point, the work ∫ phi d(chi*phi)/dt inside that point's past light cone is never negative, perhaps after adding to chi a finite number of local contact terms that conserve energy (real, with an even number of derivatives). *This books the work against the source itself.* It isn't a test of whether the medium is sound: see the end of this section. (An odd number of time derivatives must be left out. The drag c w⁵ is itself such a term, and would pass as passive.)

**Theorem 4 (PROVED at first order. Read by one AI referee, but the repaired definition and wording since then haven't been).** Take the setting of the no-entangling theorem. Suppose the pull F_21 is causal, relativistic and not zero. Suppose the drag on the pushing species is an ordinary function: a part from a medium that's locally passive for all sources, conserved or not, plus perhaps a part that depends on s alone. Then the glow is infinite *whatever frame the drag has*. Made with total energy up to K, it grows at least in proportion to K.

*Proof, for one scalar source.*

1. *Z = -i w chi has Re Z >= 0 in the tube.* Use phi = Re(e^{i theta} e^{ip·x}) with p in the tube, which dies away into the past. Averaged over theta, the work inside the past cone of the origin is a positive number times Re Z(p). The allowed contact terms add nothing to Re Z at real p, so carry them along.
2. *The Poisson bound.* For Y > 0,

  Re Z(iY, 0) >= ∫ d⁴q P_Y(q) w D(q), P_Y = (8/pi³) Y⁴/|k² - (w + iY)²|⁴.

  For bounded functions this is Poisson's formula for the light cone (KNOWN). Apply it to Z/(1 + eps Z), which is bounded, and let eps → 0 (Fatou).
3. *On a band of s,* P_Y falls no faster than w⁻⁴, and d⁴q = (k/2) ds dw dΩ. The left side is finite, so **∫ ds dΩ ∫ dw D/w² is finite.** A part of D that depends on s alone obeys this too.
4. *Glow against drag.* By inequality (5) there, the glow is at least F²/(2D + |F|). |F| is fixed at each s, so B = 2D + |F| also has ∫ B dw/w² finite. By Cauchy and Schwarz,

  (∫^K w dw/B) (∫ B dw/w²) >= (∫^K w^(-1/2) dw)² ≈ 4K. ∎

*For stress tensors* the sum of D over a fixed set of tensors obeys step 3. The two spin-2 directions at right angles to the boost have fixed size, so step 4 works for them. Asking for "conserved or not" is a real restriction, since gravity's sources are conserved.

`showers.py` checks that the kernel adds up to 1 and reproduces a known function.

**What it separates.** Not sound media from unsound ones, as this page first said. It separates **media driven by the stress itself** from **media driven by its derivatives**. That's close to counting powers of w.

**Simple friction can't.** If the medium responds to matter's stress itself, not to its derivatives, and is passive in that sense, the glow is still infinite. A medium that responds to space derivatives of the stress gets round this. It can be perfectly sound, and we give one:

  chi = 8 pi G (k²/E²)²/[sqrt(p²)(kap + sqrt(p²))].

- *It's causal,* being four space derivatives of a relativistic causal kernel.
- *It's sound* (the referee's point). It's a medium of free fields Phi with positive weights, driven through the second space derivative of phi. The energy put into Phi inside any past cone is ∫ (∇²phi) dPhi/dt, which is the fields' own energy, so it's never negative. Our definition books ∫ phi d(∇²Phi)/dt instead. That differs by terms on the cone's surface, which is why Re Z changes sign in the tube and the theorem doesn't apply.
- *Its drag* is D = (8 pi G/s) (k/E)⁴ kap sqrt(s)/(s + kap²) for timelike p, and **zero for spacelike p, so a lone particle feels no friction.**
- *With it the glow is finite.* E can be up to 40 keV at 10 micrometres (`drag_law.py`).

This is an explicit escape for the second theorem at first order. Section 8 gives a reason to doubt it. Kept exactly, coupling matter to space derivatives of another field changes the fastest signal speed, so we don't expect it to stay causal (CONJECTURE).

*Before anyone writes this up:* steps 1 and 2 are the known theory of passive systems on a cone. Vladimirov's work on it must be opened, and we haven't.

## 8. Would drag that hides the glow empty air showers?

**A remark, to order of magnitude: a reason to doubt this escape, not a limit.** If hadrons feel the same drag, a rough estimate suggests that very energetic cosmic rays would lose nearly all their energy in each collision. Its weak points are listed at the end.

**The idea.** Drag is how matter hands momentum P to the medium. The same number D(P) sets how often the vacuum hands it back, and how much a *collision* radiates into the medium. Hiding the glow at energy k needs a huge D there. Then every collision at energy k radiates away.

**In numbers.** Write D = (8 pi G/s) Dh. Einstein's theory gives a collision B = (4G/pi)|t|(ln(S/|t|) + 1) gravitons per unit ln k. This is Weinberg's soft formula at small angle. We didn't open his paper, but a brute-force sum over directions agrees to three figures for a massless quantum and for a very light one. A medium with drag gives **N B** instead, where N = ∫ Dh ds/(pi s). And by Cauchy and Schwarz

  **∫ s ds |g|²/(2 Dh) >= (∫ |g| ds)²/(2 pi N).**  (2)

The left side is the glow. So a dark vacuum means loud collisions, whatever the drag looks like in s, as far as first order can be trusted.

**Cosmic rays.** Auger has recorded a shower of (8.5 ± 0.4) x 10¹⁹ eV by its light in the air ([2008.06486](https://arxiv.org/abs/2008.06486)). That suggests that hadrons at such energies don't lose nearly everything in each collision, so that N B can't be far above 1. Take |t| = (0.5 GeV)². `showers.py` then finds the least glow, against the 5.8 x 10⁻⁷ eV/cm³ that gamma rays allow ([1603.03989](https://arxiv.org/abs/1603.03989)).

| Shower energy used | Pull relativistic at lengths above 10 micrometres | Above 40 micrometres |
| --- | --- | --- |
| 10¹⁸ eV | 300 times too bright | about at the limit |
| **10¹⁹ eV** | **3 x 10⁵** | **1,000** |
| 10²⁰ eV | 3 x 10⁸ | 10⁶ |

At 10¹⁹ eV it stops working if the pull on light is relativistic only at lengths above 0.2 mm (1 mm at 10²⁰ eV).

**Assumptions and weak points.** (a) The drag is the same for hadrons as for light. The theorem needs drag only on the species that pushes. If light alone had it, light's stress isn't conserved when it's made or absorbed, and a rough estimate gives far *more* radiation, not less (CONJECTURE). (b) The soft formula is used where nothing is soft: only quanta with nearly all the energy matter, because the glow goes as K³. (c) The pull on light at pair masses up to kap is the pull tested between masses. That's the same two leaps as in the [glow numbers](../glow/PROOF.md#7-numbers-from-light-at-order-g). (d) It uses first order in G where that has failed. Hiding the glow needs 10³ to 10⁵ quanta per collision. (e) It rests on one decade of energy: at 40 micrometres and 10¹⁸ eV the glow is only about at the limit. (f) Seeing such showers isn't yet a limit, since lost energy could just mean a bigger primary. It needs the shower's shape, or the flux. (g) Refraction by the microwave background isn't included. (h) We haven't searched for the argument under its likely names.

The noise |F| in section 3 also makes collisions radiate, but with N of 10 or so at most. That's 10³⁶ times less.

## 9. Weakest steps

1. **The sound-cone law is a response written by hand, not a theory.** One AI referee couldn't break it. If it holds up, the pull doesn't need fine tuning, and the pulsar clash rules out less than it seems. Whether matter plus medium is stable isn't known.
2. **Proposition 3 is one referee's idea, checked only by the author.** Its setting is narrow: classical records, one filter for both spins, a frame that stars don't carry, and two leaps.
3. **The flat law is a construction, not a theory.** We know no reason why the delay should vanish, and nobody has kept the back-reaction exactly.
4. **Theorem 4 says less than it first seemed to.** A sound medium driven by derivatives of the stress escapes it. Only section 8's rough remark counts against that escape.
5. The pulsar limit uses a weak-field formula on strong-field stars.

## 10. What it leaves open

- Is there a reason, such as a symmetry, for the average delay to vanish? Without one, the law of section 3 is tuned to four parts in a billion at best.
- Is there a full classical-quantum theory whose average pull has a sound cone, and does it stay stable when matter reacts back?
- Can a test of Newton's law reach a 1/r² potential of about 10⁻⁵ of Newton's at 1 mm? That would start to squeeze the sound cone.
- Does any clock-based theory in print predict a delay T? If so, pulsars test it now.
- Can a drag on light alone be made consistent?
- Does the medium in section 7 stay causal once it acts back on matter?
- Can the clock's rest frame be carried along by dense matter without spoiling causality? That would remove the brake.

## 11. What changed since the referee

The [referee's report](REFEREE.md) quotes the page as it was before. The author checked each repair before making it. **Nobody has refereed the changes.**

| Item | Change |
| --- | --- |
| Main delay result | Now Proposition 3, the referee's: any causal filter that's never stronger than Einstein's. The author rechecked the proof and got 5.9 x 10⁻²² s with separate code. The proof here drops the need for a finite average of \|h\| t, since Poisson's formula gives the sum rule directly. The old one is 3a |
| Its setting | Records only, one fixed frame, one filter for both spins (with the T0 = 4 T2 loophole), two leaps, and the pion fallback |
| Tuning | "One part in a few million" was **FALSE**. It's 2 parts in 10⁹ to 7 in 10¹⁸ |
| The cubic term | "10⁻³⁶ m/s² or less" was **FALSE** low in the window. The double pulsar sets the bottom edge |
| J1713+0747 | "Along its cosmic velocity, through alpha_3" was **FALSE**. alpha_3 pushes at right angles |
| 1 metre fallback | 95 GeV and 40 times, not 80 GeV and 50. By Proposition 3 it's 90 |
| Theorem 4 | The definition's hole is closed (even contact terms only). "Never gives back" and "ordinary friction can't" were **FALSE** as readings. It separates driving by the stress from driving by its derivatives |
| Showers | Now a remark |
| Yang and others | Credited, with a neutral line on the numbers |
| Proposition 1, "stable" | Wording |

**Where the author differs, slightly.** The pion fallback is argued only for filters that only delay, not for all of Proposition 3's. For a glow nobody sees, redshift gives 3 x 10⁻²⁵ s, not 5. And the double pulsar's lower edge drops to about 10⁻⁴ eV if the pair hardly drifts through the cosmic frame.

**Added after that (27 December 2026).** Proposition 4 was meant to close a gap that the blind solver pointed out, delays at short wavelengths only. It does so for filters that are smooth out to about half a centimetre. Trying to break it turned up the sound-cone law, which gets through with no overshoot and no tuning. So "a filter that's never stronger than Einstein's is closed" is true for filters of frequency alone, and **FALSE** for filters of frequency and wavelength. The pulsar limit is now the kinder 1 x 10⁻²⁸ s.

**Changed after the second referee ([report](REFEREE-SOUND.md), 27 December 2026).** The author checked each repair and agrees with all of them. *Nobody has refereed the changes.*

- **Credit.** Our pages said we'd found no earlier link between the delay, the vacuum's glow and pulsars. **FALSE.** Caponi's note has it, and has the forced amplification too.
- "1 to 2 centimetres" was **FALSE.** It's about half a centimetre.
- "Stable" now says "bounded", and N = |F| has its caveat on the light cone.
- Order G² has a bound in place of power counting.
- "c_s above about 2 x 10⁻³" is now 3 x 10⁻³, from fast pulsars. The GW170817 cap and the table of allowed values are in.
