# Working: which ways out of the glow survive?

**27 December 2026. AI work, written by one agent. Nobody has refereed it. No specialist has checked it.** It uses the two theorems in [glow](../glow/PROOF.md) and [no-entangling](../no-entangling/PROOF.md).

| Part | Label |
| --- | --- |
| Section 2: how fast the average must fall | PROVED at lowest order, not refereed |
| Section 3: an explicit pull that is causal, stable and quiet | PROVED at lowest order, not refereed. The totals are NUMERICAL |
| Section 4: known physics | NUMERICAL, simple estimates |
| Section 5: a delay drags moving stars, and pulsars forbid it | The drag formula is KNOWN. The clash with the glow is PROVED given the sky and pulsar numbers, which are NUMERICAL |
| Section 7: drag that never hands energy back can't help | PROVED at first order, given the setting, not refereed |
| Section 8: drag that does help would empty air showers | NUMERICAL, order of magnitude |

Units hbar = c = 1. Signature (-,+,+,+). p = (w, k) in the cosmic rest frame, p² = k² - w², s = -p² for timelike p. F = (8 pi G/p²) g(p) times Einstein's tensor structure, so g = 1 is Einstein's average. "Forward tube" means complex p whose imaginary part is a future timelike vector.

## 1. Two facts we use

- **Causal means analytic.** A response bounded by a power vanishes outside the future light cone exactly when its Fourier transform is analytic in the forward tube with such bounds. So sums and products of causal responses are causal. Analytic there also means no growing mode *in any inertial frame*, since a frame change maps the tube to itself.
- **The least noise.** N = |F| is allowed (record noise |F|/2, decoherence |F|/2), and the vacuum then absorbs |F| - Im F.

## 2. The smallest departure

**Proposition 1 (PROVED at lowest order).** Fix pair masses in a band where F isn't zero. The number of pairs per unit volume and time is finite, for the best choice of noise, only if the integral of w (|F| - Im F) dw is finite at almost every s in the band. For the energy, replace w by w².

*Proof.* d⁴P = (k/2) ds dw dΩ, and the least rate is |F| - Im F times a function of s. ∎

So **the average must fall faster than w⁻² (number) or w⁻³ (energy) at high boost, or turn into pure friction.** That's a condition only at high boost. Below any chosen boost the law can be as close to a relativistic one as you like. It can't be *exactly* relativistic on an open patch of real momenta, because the two analytic functions would then agree everywhere.

## 3. A law that works

Let

  step(h; n, m) = hⁿ Σ_{j<m} C(n-1+j, j) (1-h)^j,

which is 1 - O((1-h)^m) near h = 1 and O(hⁿ) near h = 0. Take **g = g1(p²) g2(w)**:

- **Softening, relativistic.** g1 = step(kap/(kap + sqrt(p²)); 6, 3).
- **A clock filter in the cosmic frame.** g2 = (1 - 5x)/(1 - x)⁵ with x = i w tau. That's step(1/(1-x); 4, 2). At low frequency g2 = 1 + 10 (w tau)² + 40 i (w tau)³ + ... **There's no term linear in w, so no average delay.** At high frequency it falls as w⁻⁴.

**Proposition 2 (PROVED).** F = F_Einstein g is causal, stable in every frame, equal to its softened static law at w = 0, and has a finite glow at order G with N = |F|.

*Proof.* In the tube w has a positive imaginary part, so 1 - i w tau has real part above 1. And p² is never zero or negative there. (Suppose p = a + ib with p² = -M² <= 0. Then a·b = 0 with b timelike, so a is spacelike or zero, and p² = a² - b² > 0. Contradiction.) So sqrt(p²) can be chosen with positive real part, and the bases of both step functions have size below 1. g is a polynomial in them, so it's analytic and bounded. The retarded Einstein response is causal, and so is the product. At fixed s, |F| falls as w⁻⁴ and as s⁻⁴ overall, so the number and energy converge. ∎

Multiplying by a number that depends on p keeps the source conserved, so the law is still gauge invariant.

**Checks (`law.py`).** *Method 1:* a million random points in the tube, with no pole or branch cut met. *Method 2, sharing no steps:* the response to a flash, summed directly in a frame moving at 0, 0.6 and 0.95 of light speed. It leaks outside the light cone by 4 x 10⁻⁶ or less, against 0.03 to 0.13 inside, and doesn't grow. A Gaussian smear in space, as a control, leaks 0.18. [Gavassino](https://arxiv.org/abs/2111.05254) (Theorem 2) has the general statement that a causal theory stable in one frame is stable in all.

**What this doesn't show.** It's the open response, at lowest order. We haven't kept matter's effect on itself exactly. On timelike p the least noise is the relativistic spin-2 size times |g|. On spacelike p it must use the sum of squares |T_ab|² in the cosmic frame, since the relativistic size has no fixed sign there.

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

**The drag (KNOWN).** Suppose g2 = 1 + i w T + ..., so the pull arrives late by T on average. Each part of a moving body is pulled towards where the rest was. The body brakes:

  **a = -(4 pi G/3) <rho> T v**, with <rho> its mass-weighted density.  (1)

Yang and others ([1504.02545](https://arxiv.org/abs/1504.02545), equations 3.1 and 3.2) have this for a uniform sphere, and used binary pulsars to limit T. We derived it before finding their paper, and checked it on overlapping spheres with the full delay kernel (`drag.py`). Diósi ([1209.2110](https://arxiv.org/abs/1209.2110)) proposed the same delay kernel, saw that it depends on the frame, and removed that by hand.

**Proposition 3 (PROVED given the sky limit).** Let g2 be the transform of any kernel h(t) >= 0 with total 1 and mean delay T: *a filter that only delays*. Then |1 - g2(w)| <= wT. For w < 1/(4T) that puts Re g2 above 3/4 and |Im g2| below 1/4, so |g2| + Im g2 is above 1/2. The sky limit then bounds T from below. ∎ (This takes g1 as a sharp, real cut-off in s. The phase of a smooth g1 could change the number a little.)

| Softening | Least delay | Neutron star at 370 km/s |
| --- | --- | --- |
| 40 micrometres | 2.6 x 10⁻²² s | brakes at 1.3 x 10⁻⁸ m/s², stops in 900,000 years |
| 10 micrometres | 1.2 x 10⁻²¹ s | brakes at 6 x 10⁻⁸ m/s², stops in 180,000 years |

(Star's <rho> = 5 x 10¹⁷ kg/m³. Our own four-stage delay needs T >= 6 x 10⁻²⁰ s at 10 micrometres.)

**What pulsars allow.**

- *Double pulsar.* Drag at rate Gamma shrinks an orbit as dP/dt = -3 Gamma P. (We checked the 3 by integrating an orbit.) Kramer and others ([2112.06795](https://arxiv.org/abs/2112.06795)) find that the orbit's decay agrees with Einstein to 1.3 x 10⁻⁴ (95%), on -1.248 x 10⁻¹² every 8,835 s. So **T < 4 x 10⁻²⁹ s.**
- *Pulsar with a white dwarf.* J1713+0747 limits a steady push on the pulsar along its cosmic velocity, through alpha_3 < 4 x 10⁻²⁰ ([1802.09206](https://arxiv.org/abs/1802.09206)). At 370 km/s that's 10⁻¹² m/s², so T < 2 x 10⁻²⁶ s.

**The delay needed is about six million times the delay allowed, or more.** Even if Einstein's pull on light were trusted only above 1 metre, where the glow result allows 80 GeV, the delay needed would be 2 x 10⁻²⁷ s, still about 50 times too long. The star's density and strong gravity could shift this by a few, not by millions.

*A caution on Yang and others' numbers.* Their table I gives a tighter limit, about 10⁻³⁵ s for the Hulse-Taylor pulsar. We can't reproduce it. Their energy loss (equation 3.8) has one power of the speed, where their force times the speed gives two. Their gravitational-wave power (3.9, marked as approximate) is about 290 times below the standard quadrupole formula. Together that's a factor of about 3 x 10⁵. We may have misread them. We use our own number, which is weaker.

**So the surviving filter must have T = 0 to about one part in a few million.** It's also forced to overshoot. For any causal filter with g2(0) = 1 that falls away at high w,

  T = (2/pi) ∫ (1 - Re g2) dw/w² (KNOWN mathematics),

so T = 0 needs Re g2 > 1 somewhere. **At some frequency the pull is stronger than Newton's.** In our example |g2| peaks at 1.55. That frequency can be far out of reach.

The next term, 40 (w tau)³, brakes a neutron star by about 10⁻³⁶ m/s² or less.

## 6. Which data bound the surviving law?

| Measurement | Number, as published | Does it apply? |
| --- | --- | --- |
| Neutron star drag | Section 5 | **Yes.** It kills delays, not the flat law |
| Short-range gravity | Range below 38.6 micrometres at gravity's strength | **Yes.** It caps the softening length near 10 micrometres |
| X-ray and gamma-ray sky | [astro-ph/9903492](https://arxiv.org/abs/astro-ph/9903492), [1410.3696](https://arxiv.org/abs/1410.3696) | **Yes.** It caps 1/tau |
| Heat and X-rays from Diósi-Penrose noise | Size above 2.5 x 10⁻¹⁰ m from germanium ([2202.01343](https://arxiv.org/abs/2202.01343)), about 10⁻¹³ m from a neutron star ([1901.05477](https://arxiv.org/abs/1901.05477)) | **Yes for the heat**: slow matter feels the same noise. The germanium test needs noise at 19 keV and above, which small tau⁻¹ removes. At 10 micrometres the heating is 10⁻⁵⁷ W per nucleon |
| alpha_1, alpha_2 | -0.4 (+3.7, -3.1) x 10⁻⁵ ([1209.4503](https://arxiv.org/abs/1209.4503)); 1.6 x 10⁻⁹ ([1307.2552](https://arxiv.org/abs/1307.2552)) | **Hardly.** Those terms go as v² at every size. Ours is 10 (kv tau)², which is 10⁻³⁵ for a neutron star |
| Gravitational Cherenkov | Order 10⁻¹³ on dimension 4, s_00 < 2 x 10⁻³¹ GeV⁻² on dimension 6 ([1508.07007](https://arxiv.org/abs/1508.07007)) | **No.** It needs gravitational waves slower than light |
| SME tables, gravity | January 2026 edition of [0801.0287](https://arxiv.org/abs/0801.0287), tables D48 to D53 | **Mostly no.** They're for changes to waves or static forces that hold at every frequency |
| SME tables, light and matter | Down to about 10⁻²⁰ for light's kappa_tr, table D20 | **No** at lowest order. Loops would feed in about G/tau² = 5 x 10⁻⁴⁸ (rough power counting). The usual worry, that such loops are huge ([gr-qc/0403053](https://arxiv.org/abs/gr-qc/0403053)), is absent because gravity switches off so early |
| Fast particles | A 10²⁰ eV proton over 100 Mpc | **No.** The noise spreads its energy by 2 x 10⁻⁵ and turns it by 10⁻¹¹ rad (`window.py`, leading logarithm) |
| Friction on particles in empty space | Liberati and Maccione, [1309.7296](https://arxiv.org/abs/1309.7296) | **No.** They limit viscosity of space for free particles. Our Im F acts only through gravity |

**The bottom edge.** A lab at 52 micrometres moves through the cosmic frame, so its sources have w up to 5 x 10⁻⁶ eV. A 1% change follows if 1/tau is about 10⁻⁴ eV. So with 1/kap = 10 micrometres, **1/tau can lie anywhere from about 10⁻⁴ eV to 3 x 10⁴ eV.**

## 7. Second theorem: a drag that never gives back can't help

Here the pull stays relativistic at every boost. To make the glow finite, the drag D must grow faster than w² ([section 5.2](../no-entangling/PROOF.md#52-drag-with-a-frame)).

**Locally passive** means: start the hidden medium at rest. For any source history phi, and any point, the work done on the medium inside that point's past light cone, ∫ phi d(chi*phi)/dt, is never negative, perhaps after adding a finite number of local contact terms with finite strengths to chi. In words, no region ever gives back more energy than it took.

**Theorem 4 (PROVED at first order, not refereed).** Take the setting of the no-entangling theorem. Suppose the pull F_21 is causal, relativistic and not zero, and the drag on the pushing species is an ordinary function that comes from a locally passive medium. Then the glow is infinite *whatever frame the drag has*. Made with total energy up to K, it grows at least in proportion to K.

*Proof, for one scalar source.*

1. *Z = -i w chi has Re Z >= 0 in the tube.* Use phi = Re(e^{i theta} e^{ip·x}) with p in the tube, which dies away into the past. Averaged over theta, the work inside the past cone of the origin is a positive number times Re Z(p). Contact terms add nothing to Re Z at real p, so carry them along.
2. *The Poisson bound.* For Y > 0,

  Re Z(iY, 0) >= ∫ d⁴q P_Y(q) w D(q), P_Y = (8/pi³) Y⁴/|k² - (w + iY)²|⁴.

  For bounded functions this is Poisson's formula for the light cone (KNOWN). Apply it to Z/(1 + eps Z), which is bounded, and let eps → 0 (Fatou).
3. *On a band of s,* P_Y falls no faster than w⁻⁴, and d⁴q = (k/2) ds dw dΩ. The left side is finite, so **∫ ds dΩ ∫ dw D/w² is finite.**
4. *Glow against drag.* By inequality (5) there, the glow is at least F²/(2D + |F|). |F| is fixed at each s, so B = 2D + |F| also has ∫ B dw/w² finite. By Cauchy and Schwarz,

  (∫^K w dw/B) (∫ B dw/w²) >= (∫^K w^(-1/2) dw)² ≈ 4K. ∎

*For stress tensors* we need the medium to be passive for all sources, conserved or not. Then the sum of D over a fixed set of tensors obeys step 3. The two spin-2 directions at right angles to the boost have fixed size, so step 4 works for them.

`showers.py` checks that the kernel adds up to 1 and reproduces a known function.

**The gap in it.** Passivity *in total* isn't enough. Take

  chi = 8 pi G (k²/E²)²/[sqrt(p²)(kap + sqrt(p²))].

It's causal, being four space derivatives of a relativistic causal kernel. Its drag is D = (8 pi G/s) (k/E)⁴ kap sqrt(s)/(s + kap²) for timelike p, and **zero for spacelike p, so a lone particle feels no friction.** Its total energy bill is never negative. But Re Z changes sign in the tube, so it isn't locally passive. With it the glow is finite: E can be up to 40 keV at 10 micrometres (`drag_law.py`). This is an explicit escape for the second theorem at first order. Section 8 is about whether nature allows it. Kept exactly, coupling matter to space derivatives of another field changes the fastest signal speed, so we don't expect it to stay causal (CONJECTURE).

## 8. Any drag that hides the glow would empty air showers

**The idea.** Drag is how matter hands momentum P to the medium. The same number D(P) sets how often the vacuum hands it back, and how much a *collision* radiates into the medium. Hiding the glow at energy k needs a huge D there. Then every collision at energy k radiates away.

**In numbers.** Write D = (8 pi G/s) Dh. Einstein's theory gives a collision B = (4G/pi)|t|(ln(S/|t|) + 1) gravitons per unit ln k. This is Weinberg's soft formula at small angle. We didn't open his paper, but a brute-force sum over directions agrees to three figures for a massless quantum and for a very light one. A medium with drag gives **N B** instead, where N = ∫ Dh ds/(pi s). And by Cauchy and Schwarz

  **∫ s ds |g|²/(2 Dh) >= (∫ |g| ds)²/(2 pi N).**  (2)

The left side is the glow. So a dark vacuum means loud collisions, whatever the drag looks like in s.

**Cosmic rays.** Auger has recorded a shower of (8.5 ± 0.4) x 10¹⁹ eV by its light in the air ([2008.06486](https://arxiv.org/abs/2008.06486)). So hadrons at such energies don't lose nearly everything in each collision, and N B can't be far above 1. Take |t| = (0.5 GeV)². `showers.py` then finds the least glow, against the 5.8 x 10⁻⁷ eV/cm³ that gamma rays allow ([1603.03989](https://arxiv.org/abs/1603.03989)).

| Shower energy used | Pull relativistic at lengths above 10 micrometres | Above 40 micrometres |
| --- | --- | --- |
| 10¹⁸ eV | 300 times too bright | about at the limit |
| **10¹⁹ eV** | **3 x 10⁵** | **1,000** |
| 10²⁰ eV | 3 x 10⁸ | 10⁶ |

At 10¹⁹ eV it stops working if the pull on light is relativistic only at lengths above 0.2 mm (1 mm at 10²⁰ eV).

**Assumptions.** (a) The drag is the same for hadrons as for light. The theorem needs it on light. If light alone had it, light's stress isn't conserved when it's made or absorbed, and a rough estimate gives far *more* radiation, not less (CONJECTURE). (b) The soft formula is stretched to quanta carrying much of the energy. (c) The pull on light at pair masses up to kap is the pull tested between masses. That's the same two leaps as in the [glow numbers](../glow/PROOF.md#7-numbers-from-light-at-order-g). (d) First order in G. When N B is large the first order fails, but the loss of energy doesn't. (e) Refraction by the microwave background isn't included.

The noise |F| in section 3 also makes collisions radiate, but with N of 10 or so at most. That's 10³⁶ times less.

## 9. Weakest steps

1. **Section 8, assumption (a).** Drag on light but not on hadrons isn't properly excluded.
2. **Section 7** needs *local* passivity. A medium can be sound in total and still fail it. Nobody has tried to break the theorem.
3. **The flat law is a construction, not a theory.** We know no reason why the delay should vanish, and nobody has kept the back-reaction exactly.
4. The pulsar limit uses a weak-field formula on strong-field stars.

## 10. What it leaves open

- Is there a reason, such as a symmetry, for the average delay to vanish? Without one, the surviving law is tuned to one part in a few million.
- Does any clock-based theory in print predict a delay T? If so, pulsars test it now.
- Can a drag on light alone be made consistent?
