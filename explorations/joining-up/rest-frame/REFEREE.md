# Referee's report: the glow of classical gravity

**27 December 2026. One AI referee, who wrote neither proof. No specialist has checked any of this.** It covers `rest-frame/PROOF.md` (part A), `boosts/PROOF.md` (part B) and the disputed length (part C). My code is in [referee-code](referee-code). It shares nothing with the authors' scripts. Anything I add myself is marked **[mine]**. Nobody has refereed those parts.

## The short answer

- **I couldn't break the central claim.** If matter feels gravity only through a classical metric, and the average response of light to light is Einstein's at some timelike momentum, the vacuum makes photon pairs at a rate of at least G m² there. That holds whatever the noise. A relativistic average makes the rate infinite at lowest order.
- **0.7 MeV stands** as a number that depends on untested assumptions. Three separate codes now agree.
- **"About 70 metres" doesn't stand.** Say "tens of metres, roughly 20 to 150".
- **README point 2 of `rest-frame` doesn't follow from its own proof.** The proof leaves a relativistic way out below tens of metres. The second document closes it, with a repair given below.
- **Merge the two.** Each fixes the other's main weakness.
- **It doesn't meet the project's bar.** It's a no-go inside one class of theories, at lowest order. The people who build those theories would use it.

## Part A. `rest-frame/PROOF.md`

| Claim | Verdict |
| --- | --- |
| Eq (1), N = M + D >= \|chi\| | **STANDS.** KNOWN in substance (2203.01982; wave 1, Lemma 1) |
| Proposition 1, and "no relativistic part at all" | **STANDS.** KNOWN (2203.13187) |
| Lemma 2, m⁴/(8 pi), five equal shares | **STANDS.** KNOWN |
| Theorem 1, eqs (2) and (3), and the single cut-off numbers | **STANDS** at lowest order |
| Corollary 1, first part | **STANDS** |
| Corollary 1, any causal relativistic F | **STANDS WITH CHANGES** (small) |
| README point 2, "the average pull itself must have a rest frame" | **FALSE as an inference from this proof.** True with part B added |
| The table (0.7 MeV and so on) | **STANDS WITH CHANGES** (what the first column means) |
| "About 70 metres (35 to 140)" | **FALSE as quoted.** See part C |
| The reading of 2605.05375 | **STANDS WITH CHANGES** (leaves out something that matters) |

### A1. The trade-off

- **Factor.** With phi = h/2 the shift in the mean is chi, the overlap of the two record distributions is exp(-chi²/8M), and the coherence is exp(-D/2). So chi² <= 4MD. Correct. Einstein's response on a traceless source is phi = 8 pi G T/p². Correct.
- **Is it fair to add M to D for a quantum field?** Yes. Given the metric's history, the weight on the two branches is exp(i phi.dT - D(dT,dT)/2). Averaging over histories gives M + D in the term that links the two branches. That term is the chance of leaving the vacuum. This holds for operators, not just for fixed sources.
- **Correlated M and D.** The strength of D may depend on phi. Only its average enters at this order. What can't be allowed is a *force* on matter that's correlated with the record but isn't phi. Assumption 3 excludes that.
- **Not bell-shaped.** Fine. Only second moments enter at first order in G. This isn't true at second order (part B).
- **As matrices at timelike p.** Take complex a = b in |a⁺ chi b|² <= 4 (a⁺Ma)(b⁺Db). For chi = c times the identity on the five directions, this gives N >= |c| as a matrix. M and D don't need to commute.
- **Averaging over shifts.** Fine. Averaging (1) itself is enough. The averaged N is a positive, translation-invariant kernel, so it's a positive measure in p. If it's infinite somewhere, the glow is bigger.
- **The dissipative part.** Einstein's retarded response is 8 pi G/p², whose imaginary part sits only on the light cone. It's real for all m > 0. Correct.
- **[mine] Assumption 3 is stronger than needed.** Let matter also feel any direct force with response g, friction included. Positivity, given the record, then needs D >= |chi|²/(4M) + |Im g|. So the vacuum absorbs K = M + D - Im chi - Im g >= |chi| - |Im chi|. **Extra friction can't switch the glow off.** `friction_scalar.py` tests the positivity condition against explicit matrices (3,000 cases, no disagreement) and reaches the bound. The real way out is a pull that isn't carried by the record. The bound then applies only to the part that is.

### A2. The rate

`rate_check.py` uses covariant field strengths, with random gauges and frames. It gives a strength of 1.0000 x m⁴/(8 pi), and five equal shares to 1%. A free scalar gives one twelfth of that, as it should. Eq (3) matches direct integration to 5 parts in a million. The single cut-off gives 1.792 x 10^-4 and 1.536 x 10^-4, and Newton's part alone 1.536 x 10^-5. All agree with the document.

### A3. Could the vacuum be dressed so that nothing comes out?

No, at this order.

- The pairs are real. They have m > 0 and the noise supplies the energy at a constant rate. Dressing changes the state by a bounded amount.
- Self-energy and the mean pull conserve the matter's total momentum. They can't turn the vacuum into a pair with P timelike.
- The "seagull" term (two powers of the metric) gives an amplitude of order G. The amplitude it could interfere with at order zero is nil. So it enters the chance at order G², not G.

The infinite answer should be read as "no finite rate at lowest order". The expansion itself may fail once the glow is dense.

### A4. Corollary 1 for general F

- |F| - |Im F| is right as a lower bound. (Exactly, it's |F| minus the part that drains energy, so an imaginary F of the wrong sign glows too.)
- "Infinite unless F is purely imaginary at almost all m" is right, because the integral over boosts is infinite at each m. **Repair:** "almost all m" doesn't rule out Re F being a spike at isolated m. Add one line. If N is locally finite, the boundary values of F are measures, and the F. and M. Riesz theorem then excludes spikes.
- Wave 1's B4(iii) carries over. It uses only F. Light sees only F2, since its trace is zero, so an exact 1/k² tail in the bending of light is excluded. **Repair:** say "an exact tail". A sum of odd powers of Q can imitate 1/Q² over a limited range.

### A5. README point 2

The proof gives two ways out in a universe of finite age: a rest frame in the average pull, **or** a relativistic average whose spin-2 part departs from Einstein's below some tens of metres. The README says "so the average pull itself must have a rest frame", then grants the second way out under "Weakest points". Those can't both be right. **Repair:** either state both, or use part B, which removes the second.

### A6. The numbers

`sky_check.py` gives 0.705 MeV, 22 MeV, 5.1 GeV and 78 GeV for the four rows. Counting back to redshift 5 changes them by under 1%. A sky ten times brighter gives 1.36 MeV.

**Repair.** The first column isn't the light's wavelength. In the pair's own frame each photon has energy m/2, so its wavelength over 2 pi is **twice** the length shown. The column is c/(frequency of the metric's disturbance). It matters, because the rate goes as the fourth power.

Also say "Einstein's response can't hold over the whole region", not "it must fail above" the energy.

**Sources opened.** Gruber's fit, Fermi's table 4 (model A: 0.95 x 10^-7, 2.32, 279 GeV) and eq (1) of 1603.03989 say what's quoted. Fermi's table is the light left after known sources are removed. Cline, Jeon and Moore have the 3 MeV, the forming-time cut and the 0.2 mm conflict as described. They used EGRET for the first and air showers for the second, so "the same gamma-ray sky" is loose.

### A7. Oppenheim and Sajjad (2605.05375)

Appendix C does offer a noise matrix with "a preferred frame". Section IV does say that searches for broken Lorentz symmetry "are insensitive" to it. The README is accurate there. To be fair to the authors, add three things:

- They don't claim to have a finished theory. They "suspend a detailed investigation to future work", and call their experimental results preliminary because "we do not know at what scale perturbation theory breaks down".
- They already give a cut-off. If the noise in gravitational waves keeps its spectrum throughout, its energy "requires the UV cutoff to satisfy l ≳ 10² m, which is far above the millimeter scale". They add that this would rule out the theory if the couplings didn't change with scale, and expect that they do. The authors here missed this.
- They offer a second repair: noise only at timelike momentum. Theorem 1 applies to that one directly.

So "this closes a repair" (the `boosts` README) is too strong. Say "this repair also needs the average response to change at high boost".

## Part B. `boosts/PROOF.md`

| Claim | Verdict |
| --- | --- |
| Lemma 0 | **STANDS.** KNOWN |
| Lemma 1, matter behaves as if coupled to a free field with W = N - Im F | **STANDS WITH CHANGES** |
| Theorem 1 | **STANDS.** The same as Theorem 1 of part A |
| Lemma 2 | **STANDS** |
| Theorem 2 and the scalar example | **STANDS WITH CHANGES** (linear and Gaussian only) |
| Corollary, "PROVED apart from the gap" | **STANDS WITH CHANGES.** The gap can be closed, see B4 |
| "R32 is true after all in this class" | **Don't change R32.** It's about finite heating. This needs endless time, empty space and second order |
| Section 4, 0.9 MeV | **STANDS** as an order of magnitude. Quote 0.7 |
| Section 5 | **KNOWN**, as labelled. Nothing wrong found on a light read. I didn't open 1411.5327 |
| Section 6, "extra drag on matter. Then (1) fails" | **FALSE for drag alone** [mine, A1]. True only if the pull isn't carried by the record |

### B1. Lemma 1

- **Can framed noise with a relativistic response make W negative?** No. (1) holds at each p separately, and |v⁺ Im F v| <= |v⁺ F v| <= v⁺Nv for every v. So W >= 0 at p and at -p.
- "Up to a polynomial" needs F to be causal in the full sense (nothing outside the light cone), not just retarded in time. F is relativistic here, so it's fine. **Repair:** say so.
- "Vacuum" is a label. This field has quanta with spacelike momentum and negative energy. The counting still works.

### B2. Two quanta, and what might cancel them

- **No quanta.** The matter has total momentum zero, so nothing is made.
- **One quantum.** At every order in the coupling the matter has exactly that quantum's momentum. If it's spacelike, no matter state exists. If it's timelike, first and third order do interfere, but the chance is a square, so it can't go below zero.
- **Two quanta** are orthogonal to both. So the two-quanta chance is a true lower bound at each P. The claim is right, and this is the argument to write down.
- **Poles.** Two spacelike kicks can't put the line between them on shell, because that would need a timelike kick.

### B3. What's missing from X

- The contact term is there and correct. I evolved the field's modes directly, with (1 + phi)² in full. The pair amplitude grows at 0.0471, and X/(8w) gives 0.0471.
- **An infinite mass shift is left out.** The average of phi² is at least the integral of |F| over all boosts, so it's infinite too. It must be absorbed into the mass. It doesn't touch the two-quanta chance. **Repair:** say so.
- **Gravity's own non-linearity is left out.** It enters at the same order, G². A linear theory of the metric isn't even consistent with T conserved at that order. "Linear" is therefore a real restriction here. In Theorem 1 it isn't. B4 removes the worry.
- **"Any noise" means any Gaussian noise.** For other noise, the fourth moment enters and Lemma 2 doesn't cover it.

### B4. Closing the stated gap **[mine]**

Write f2 and f0 for the strengths of the two parts relative to Einstein's. A static pull fixes (2/3) f2 - (1/6) f0 = 1/2.

1. **Nearly light-like kicks.** The response then has three independent directions, with strengths f2, f2 and (f2 - f0)/3 = 1 - f2. They can't all vanish.
2. **The nearest pole.** As a function of the pair's direction, Tr(F1 X F2 X⁺) has a double pole at d1 = 0. Its size is the product of T.F.T for an on-shell mass at each kick. That is Newton's combination, whatever the mix. (`second_order.py` checks this at three random mixes.) So the trace can't vanish for every direction.
3. **It survives non-linear gravity.** Corrections that act through one graviton at momentum P make pairs with spin 0 or 2 only. The pole gives every even spin. So look only at pairs with spin 4 or more. Lemma 2 still applies to them. For kicks of equal Q and small Q/m, I checked three energies. The trace is a quadratic in f2 whose least value, near f2 = 0, is positive.

So any causal, relativistic average response with a non-zero static pull between masses gives an infinite rate at order G². This doesn't need Theorem 1, B4(iii), or any assumption about timelike p. I checked it for a scalar particle, and expect the pole argument to hold for any stable massive particle. **It needs a fresh referee.**

### B5. Finite age **[mine, order of magnitude]**

This also closes the "tens of metres" way out. The kicks need only the static range already tested, 52 micrometres to 1 metre. They form in far less than the age of the universe. For a trace-only pull, the light budget is passed once electron pairs of about 40 MeV are allowed, or pion pairs near threshold (0.3 GeV, treating pions as points). At 52 micrometres that's a boost of roughly 10^10. An exactly relativistic average, with only the finite age as a limit, overshoots by more than 25 powers of ten.

### B6. Do the two documents agree?

Yes on N, on the rate (G s per d⁴P/(2 pi)⁴), and on the energy, G mu⁴ Lam³/(48 pi³). The gap between 0.7 and 0.9 MeV is only the comparison. The first uses the spectrum and redshift. The second uses a total of 10^-17 J/m³ without redshift. Use 0.7. The source for the total (1802.03694) says what's quoted.

## Part C. The disputed length

I finished my own estimate before opening `blind/`. The ceiling is 5.8 x 10^-7 eV/cm³, and production is summed since redshift 1.

| Pairs are cut when forming takes longer than | Vacuum | Dropping pairs with m² below the refraction shift | Keeping refraction **[mine]** |
| --- | --- | --- | --- |
| age of the universe | 213 m | 19 m | 976 m |
| 100 Mpc | 69 m | 19 m | 152 m |
| the photon's own absorption length | 43 m | 19 m | 154 m |
| 10 kpc | 4 m | 4 m | 4 m |

**All the calculations agree once the cut is the same.** 70 m and 250 m differ only in the cut.

**Which cut is right?** The shorter of the age and the absorption length. These photons have 10 to 200 TeV. They're absorbed on background light after about 120 Mpc at 10 TeV, 16 Mpc at 30 TeV and 2.5 Mpc at 100 TeV (Franceschini 2017 tables, plus my own microwave calculation). So the age of the universe is too long, and so are 100 and 1000 Mpc at the top energies. 10 kpc is too short: absorption gets that strong only near 1,000 TeV.

**Is the refraction real?** Yes. Light in the microwave background has n - 1 = 5.1 x 10^-43 (1412.4777, eq for chi_CMB; I get 5.10). That acts like a negative mass squared of (1.01 neV x E/TeV)². It passes 1/(40 m)² at about 5 TeV, so the vacuum formula isn't valid for most of the pairs behind the "70 m".

**Which way does it push?** Towards **more** glow, so towards a longer length. Refraction lets a pair open to a wider angle for the same small |p²|. The coupling grows with the angle to the fourth power, while the least noise still grows as 1/|p²|. For opposite-helicity pairs the rate becomes (2/5) G (s + shift)²/|s|, on both sides of s = 0. Medium effects can't cancel this, because they make a different final state. So dropping those pairs is safe but wasteful. It isn't an estimate of what refraction does.

**What can honestly be quoted:** "tens of metres, roughly 20 to 150". About 20 m is the cautious figure, 43 m ignores refraction, and 150 m keeps it. Changing the ceiling by ten moves each by about 1.5. Don't quote 70 or 250 alone.

**Does this touch 0.7 MeV?** No. There the shift is 3 x 10^-26 of the pair's m², and pairs form within about 20 km.

## Prior work

**We found no earlier example** of the floor from the average response alone, of its use against a frame in the noise, or of the second-order version. Searched on 27 December 2026:

- INSPIRE citing lists, every entry fetched and its title filtered by about 25 keywords: 2203.01982 (111), 2203.13187 (1), 2605.05375 (2), 2412.04839 (11), 2402.17844 (17), 2302.07283 (40), 2404.07723 (14), 1709.03219 (19), quant-ph/9902046 (44), 1811.03116 (278), 2512.19346 (1), hep-ph/0311312 (810, a narrower filter)
- INSPIRE full-text phrases, arXiv abstracts, five web searches, and Zenodo (nine queries, mostly noise)
- not GitHub. A paper whose title hides the subject could be missed

**Closest, and what to add to the two PRIOR-WORK files:**

- **Caponi, Zenodo 25095780, open question 4** (opened). It says a dark vacuum "needs a gravitational response that vanishes at all timelike four-momenta", and that no retarded response can do that. This is the first-order idea, offered as a tentative argument. It should be credited in the first paragraph of any write-up. It misses the pure-friction exception, the size of the floor, and the spin-2 and second-order parts.
- **Pearle, quant-ph/9902046, section VII**: pairs at second order from spacelike noise. Credited already.
- **Fabiano, Fujita, Matsumura and Carney, 2603.26075**: the least noise of non-quantised gravity for slow masses. Missing from both files. It has nothing on relativity or the vacuum.
- **2511.10738**: says that memoryless noise makes bosons at an infinite rate, and that a cut-off on tensor noise must be macroscopic. Missing.
- **2512.19346**: a physical clock as a frame, and "no vacuum excitation". It's a rival route. Its quiet comes from the matter side, so check that its pull is carried by the record.
- **2401.05514**: a published classical-quantum Nordström theory, so a trace-only pull. It's the natural target for part B, and neither file mentions it.

## The strongest version I'd accept

**Merge the two**, with part B's structure, part A's sky comparison, and one set of numbers.

> **Setting.** Flat space. Evolution linear in the quantum state, with positive probabilities, unchanged on average by shifts in space and time. The part of the pull we discuss is carried by a classical record that matter feels directly, noise included. The record's average response F is linear for weak sources. Noise, memory and decoherence are otherwise free, may have a rest frame, and may come with extra friction.
>
> **(a) Order G, any noise with finite second moments.** At timelike P the vacuum makes light at a rate of at least (|F2| - |Im F2|) s²/(8 pi) per d⁴P/(2 pi)⁴. This is G s if F2 is Einstein's. If F2 is also causal and relativistic, the total is infinite, unless F2 is pure friction at every s > 0. In that case it has no exact 1/Q² part.
>
> **(b) Order G², Gaussian noise, a massive scalar in the matter.** If F is causal and relativistic and gives any static pull between masses, the rate is infinite. For a trace-only pull this is the authors' result. For a general mix it rests on B4, which needs a referee.
>
> **(c) NUMERICAL.** If F2 is Einstein's for all timelike p² down to -1/(52 micrometres)², up to a total pair energy E in the cosmic frame, then E can't exceed about 0.7 MeV. This stretches static tests to changing fields.

"Infinite" means the lowest order has no finite rate in unlimited time. (a) and (b) are PROVED at lowest order only, (b) for a general mix only once B4 is refereed. They don't exclude classical gravity whose average response has a rest frame, gravity that follows an average of the quantum state, a pull not carried by the record, or curved space.
