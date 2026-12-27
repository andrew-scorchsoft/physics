# Referee's report: is there a working way out?

**27 December 2026. One AI referee, who wrote none of it. No specialist has checked this.** I read the [working](PROOF.md), the [summary](README.md), and the pages they rest on. My code is in [referee-code](referee-code) and shares nothing with `scripts/`. I opened 1504.02545, 2112.06795 and 1802.09206. **Anything marked [mine] is a new argument that nobody has refereed.**

## 1. Verdicts

| Item | Verdict |
| --- | --- |
| Section 5: both numbers | **STAND.** I get 2.6 x 10⁻²² s and 4.4 x 10⁻²⁹ s |
| Section 5: "pulsars close every filter that only delays" | **STANDS WITH CHANGES.** Four conditions are missing. The clash survives without light, at about 14,000 instead of six million [mine] |
| Section 5: "tuned to one part in a few million" | **FALSE for the law on offer.** It's 2 parts in 10⁹ at best, and 7 in 10¹⁸ at the bottom of the window |
| Section 5: "the cubic term brakes a star by 10⁻³⁶ m/s² or less" | **FALSE** except near the top of the window. At the bottom, the double pulsar already bites |
| Section 3: the law | **STANDS**, as an open response at order G |
| Proposition 1 | **STANDS WITH CHANGES** (wording) |
| Proposition 3 | **STANDS**, for the setting of the glow result only |
| T = 0 forces overshoot | **STANDS** |
| Section 7: Theorem 4, the mathematics | **STANDS WITH CHANGES.** The definition has a hole |
| Section 7: what Theorem 4 means | **FALSE as worded.** The page's own escape is a healthy medium, sound in every region |
| Section 8: showers | **STANDS only as a rough remark.** Leave it out of a paper |
| The criticism of Yang and others | Mostly right, but the accounting is wrong for the pulsar it names. **Say nothing in a paper** |

**Bar.** This doesn't meet the project's bar.

## 2. Section 5: the delay

### What I checked

- **The sky.** Pairs of mass below hbar c/(40 micrometres), at half of Einstein's rate, are allowed up to 6.4 x 10⁵ eV. So T >= 2.6 x 10⁻²² s. At 10 micrometres it's 1.2 x 10⁻²¹ s. (`headline.py`)
- **Lower photon energies.** I searched from 0.01 eV up. The limit always comes from photons of about half the pair's energy: 350 keV at 40 micrometres, 78 keV at 10. Ultraviolet, visible and infrared limits don't matter here.
- **Real delay kernels need far more.** Gamma-shaped delays of 2, 4 and 12 stages need T of 13, 5 and 7 x 10⁻²¹ s at 40 micrometres. A pure shift never works.
- **The pulsar.** 2112.06795 gives a ratio of 0.999963(63), "1.3 x 10⁻⁴ with 95% confidence", on dP/dt = -1.2478 x 10⁻¹². Quoted correctly. That gives a drag rate below 6.1 x 10⁻²¹ per second, and T < 4.4 x 10⁻²⁹ s.
- **The orbit.** An integration gives dP/dt = -3.000 Gamma P. A common drift through the cosmic frame drops out if both stars brake alike. The delay in the pull *between* the stars has the opposite sign, but it's smaller by (star's radius/orbit)³, about 10⁻¹⁵.
- **The stars' masses are measured independently of the decay.** They come from the periastron advance and the Shapiro delay, which this drag doesn't touch.
- **Is the self-force real? Yes.** Each part of the star feels the record of all the other parts. That's the ordinary pull between masses, 10⁵⁷ of them. It isn't a particle acting on itself.
- **Can the field take the momentum?** Whatever the field takes, the star still slows. The law already fixes the force on matter.

### What the claim leaves out

**(a) It's for records only.** The sky limit uses W >= |F| - Im F *on light*. That belongs to the glow result, where matter feels a classical record. The no-entangling page says "light alone has no floor". So the 2.6 x 10⁻²² s doesn't follow there. *Repair [mine]:* let nobody see the glow at all, and limit it only by the critical density. Then T >= 5 x 10⁻²⁵ s, still 10,000 times too long. This needs a species light enough to be made, and no extra relativistic drag.

**(b) The two leaps.** They are: a law tested between masses is used on light, and a law tested at rest is used on changing fields. *If either fails, Proposition 3's number goes.* But the clash doesn't [mine]. Use the [order G² glow](../glow/PROOF.md#6-the-size-of-the-order-g²-glow) instead. It has masses, not light, and static-type kicks between 52 micrometres and 1 metre. If wT <= 1/4, each kick keeps at least 3/4 of its strength, so the glow keeps 9/16. My code finds 40 eV/cm³ below 0.3 GeV, as that page does, and both budgets are passed by 0.272 GeV. So

  **T >= 6 x 10⁻²⁵ s, which is 14,000 times what the double pulsar allows.**

It has its own assumptions: the law has the form g1(p²) g2(w), pions act as points, the noise is Gaussian and uniform, and the pull sees only the trace. For any mix with Newton's pull, the page's 0.282 GeV changes it by a few per cent.

**(c) The frame must not move with the star.** If dense matter drags the clock's rest frame along inside it, there's no brake. Diósi's choice of the source's own frame is the extreme case. The page assumes one fixed cosmic frame and should say so.

**(d) One filter for both spins.** Delay spin 2 by T2 and spin 0 by T0. Slow masses then feel (4/3) T2 - (1/3) T0, which is zero if **T0 = 4 T2**, with both kernels positive. Light feels T2 alone. So "every filter that only delays" is too wide [mine]. A star's pressure spoils the cancelling by something like 10% or more, so neutron stars still seem to close it, but that's an estimate. *A delay in spin 2 alone, or in spin 0 alone, gives no cancellation.* Nor does sparing the spin-2 part that brakes slow masses: that part alone makes light glow, at a fifth of the strength.

**(e) Strong gravity.** The formula is weak-field, and *only* neutron stars give the limit. Corrections of order GM/Rc², about 0.2, can't plausibly cancel it to a part in a million. But no non-linear version of the law exists, so this isn't proved.

### Two improvements [mine]

- **No need for a positive kernel.** Take any causal filter with |g2| <= 1 at every frequency: *the pull is never stronger than Einstein's*. Write f = |g2| + Im g2. Since (|g2| + Im g2)(|g2| - Im g2) = (Re g2)², we have Re g2 <= sqrt(2f). The sum rule then gives T >= (2/pi) ∫ (1 - sqrt(2f)) dw/w², over the w where 2f < 1. Minimise that against the sky limit on f, and **T >= 5.9 x 10⁻²² s at 40 micrometres** and 2.8 x 10⁻²¹ s at 10. It's a wider result than Proposition 3, and over twice as strong. It also says exactly what survives: *only laws that overshoot*.
- **Kernels spread in space too.** Let h(t, x) >= 0 live inside the light cone, with no preferred direction. For timelike p the phase wt - k·x is never negative, and its mean is wT. So |1 - g| <= wT still holds, and so does the drag formula.

### Repair text

Under Proposition 3:

> This is for matter that feels a classical record, with one filter for spin 2 and spin 0, on one fixed cosmic frame that stars don't drag along. It uses the glow result's two leaps, from masses to light and from static to changing fields. If either leap fails, the glow of pions at order G² still needs T >= 6 x 10⁻²⁵ s, about 14,000 times what the double pulsar allows (referee's argument, not refereed).

In the summary's table:

> **Closed by neutron stars,** by a factor of millions if Einstein's pull on light holds down to 40 micrometres, and by about ten thousand without using light.

Replace "The star's density and strong gravity could shift this by a few, not by millions" with:

> The star's density could shift this by a few. We expect the same of strong gravity, but no full theory exists to check it.

**The 1-metre fallback.** With the half weight used elsewhere, the sky allows 95 GeV. So T >= 1.7 x 10⁻²⁷ s, about 40 times too long, not 50. The sharper bound above gives 90 times.

**The white-dwarf pulsar.** The page says alpha_3 limits a push "along its cosmic velocity". **Wrong direction:** in 1802.09206, equation 16, it's at right angles to both velocity and spin. The size survives, because the paper's measured drift of the eccentricity limits a push in *any* direction in the orbit's plane. Write:

> J1713+0747: the measured drift of its eccentricity limits a steady push in the plane of the orbit to about 10⁻¹² m/s².

**The tuning is far worse than stated.** "One part in a few million" compares T with the shortest delay that would darken space. The surviving law's own clock is tau. T must vanish to 2 x 10⁻⁹ of tau at 28 keV, and to 7 x 10⁻¹⁸ of tau at 10⁻⁴ eV. Write:

> The average delay must vanish to about two parts in a billion of the filter's own time at the top of the window, and to a few parts in 10¹⁸ at the bottom.

**The cubic drag.** The size goes as tau³, so it grows by 10²⁵ across the window. I find 10⁻⁴⁰ to 10⁻³⁹ m/s² at 28 keV, but 4 to 15 x 10⁻¹⁵ m/s² at 10⁻⁴ eV. Averaged over the orbit, **the double pulsar needs 1/tau above 1.6 to 2.5 x 10⁻⁴ eV**, for three smooth density profiles [mine] (`law_check.py`). That's slightly tighter than the lab edge. So pulsars bound the surviving law too. Write:

> The next term, 40 (w tau)³, brakes a neutron star by about 10⁻³⁹ m/s² at the top of the window. At the bottom it's large enough for the double pulsar to see, which needs 1/tau above about 2 x 10⁻⁴ eV.

Section 6's row on neutron star drag ("It kills delays, not the flat law") and the summary's line on signs need the same change.

## 3. Section 3: the law

**STANDS.** By a separate route, I tested Cauchy's theorem along 60 random timelike and lightlike lines, edge included. It holds to 10⁻¹⁰, against 1.4 for a Gaussian smear. My limits on 1/tau are 130, 28 and 1.1 keV at 40, 10 and 1 micrometres, as in the table. Newton's pull is 6.9% low at 52 micrometres and 0.2% high at 100. The filter peaks at 1.553, and its average delay is zero. The proof that p² never meets the cut is right.

"Stable" means the open response only. The page says so, but the summary doesn't. Add there: "**as a response to a given source; matter's effect on itself isn't included**".

## 4. Propositions 1 and 3, and overshoot

- **Proposition 1.** The proof is right. The bold line isn't quite what it proves, since a finite integral allows thin spikes. Write: "**on average over w, the average must fall faster than...**". The uniqueness remark is right.
- **Proposition 3.** Right, given (a) to (d) above. The aside that a smooth g1's phase "could change the number a little" is a guess. Label it so.
- **Overshoot.** Right, if the average of |h| t is finite. The page should add that condition. It also holds for a tiny T, not only zero: see the first improvement above.

## 5. Section 7: Theorem 4

**The steps.** I checked each one.

1. *Positive in the tube.* Right. The plane wave dies into the past cone, and only that cone matters.
2. *Poisson bound.* Right. My test of the kernel uses different functions, plane waves, and agrees to five figures. Z/(1 + eps Z) is bounded by 1/eps, so Fatou works.
3. *The band.* Right. The kernel falls as w⁻⁴.
4. *Cauchy and Schwarz.* Right. (5) gives F²/(2D + |F|).

**A hole in the definition.** It lets chi be passive "after adding local contact terms", and step 1 says that these add nothing to Re Z at real p. That's **false for terms with an odd number of time derivatives**. The drag c w⁵ is itself such a term. Allow those, and any such drag counts as passive, so the theorem fails. *Repair:*

> ...perhaps after adding a finite number of local contact terms **that conserve energy (real, with an even number of derivatives)**...

**Relativistic drag.** The pull's own drag needn't be passive for all sources. Let D be the medium's part plus a part that depends on s alone. Step 3 still holds. Say so. Also, "passive for all sources, conserved or not" is a real restriction for gravity, because its sources *are* conserved. It belongs in the theorem, not after it.

**Is "locally passive" fair? No, not as "ordinary friction".** The page says that its escape, chi with four space derivatives, isn't sound region by region. But it's an ordinary medium of free fields Phi with positive weights, driven through the second space derivative of phi. The energy put into Phi inside any past cone is ∫ (∇²phi) dPhi/dt, and it's **never negative**. The page books ∫ phi d(∇²Phi)/dt, which differs by terms on the cone's surface. In 60 random drives in one space dimension, the first was never negative and the second was negative in 11 (`drag_theorem.py`) [mine].

So the theorem doesn't separate sound media from unsound ones. It separates media that feel **the source itself** from media that feel **its derivatives**. That's close to counting powers of w. It's worth keeping, but these lines are FALSE:

- Summary: "If the hidden medium never gives back more energy than it took, in any region, the glow is still infinite."
- Summary: "A medium that's sound only in total gets round it, and we give one."
- Section 7: "In words, no region ever gives back more energy than it took."
- "Passivity *in total* isn't enough", in section 7, and the matching lines in section 9 and in DEAD-ENDS.md.

*Repair text:*

> **Simple friction can't.** If the medium responds to matter's stress itself, not to its derivatives, and is passive in that sense, the glow is still infinite. A medium that responds to space derivatives of the stress gets round this. It can be perfectly sound, and we give one.

In the summary's table: "**Open at first order, for a medium that feels derivatives of the stress.** Rough shower estimates count against it, if hadrons feel the same drag as light."

**The counterexample is right.** It's causal, its drag vanishes for a lone particle, and its glow is finite. I get 190 keV and 39 keV, as the page does.

*Known mathematics.* Steps 1 and 2 are the theory of passive systems on a cone. The page admits that it hasn't opened Vladimirov. That must happen before anyone writes this up.

## 6. Section 8: showers

**Leave it out of a paper.** In these notes, keep it as a remark called "a reason to doubt this escape".

- The inequality (2) is right. The bracket ln(S/|t|) + 1 follows from the massless soft formula, but I didn't rerun the sum over directions.
- **It uses a soft formula where nothing is soft.** Only quanta with nearly all the energy matter, because the glow goes as K³.
- **It uses first order where first order has failed.** Hiding the glow needs 10³ to 10⁵ quanta per collision.
- **It rests on one decade.** At 40 micrometres its own table gives "about at the limit" at 10¹⁸ eV.
- **"Showers that big are seen" isn't yet a limit.** Lost energy could mean a bigger primary. One needs the shape of the shower, or the flux.
- **It needs hadrons to feel light's drag.** The no-entangling theorem needs drag only on the species that pushes.
- Nobody searched for this argument under its likely names, as the page admits.

"The drag that hides the glow **would make** a 10¹⁹ eV cosmic ray lose nearly all its energy" outruns this. Write: "**If hadrons feel the same drag, a rough estimate suggests that** ...". The file's heading, "Any drag that hides the glow would empty air showers", should become "Would drag that hides the glow empty air showers?"

## 7. Yang and others (1504.02545, version 2)

The page quotes them correctly. I checked:

- (3.1) and (3.2) are right for a uniform sphere, and agree with this page's formula.
- (3.8) has one power of speed. The force in (3.2) times the star's own speed gives two.
- (3.9) has 32/pi where the standard formula has (32/5)(2 pi)^(10/3). That's 288 times smaller. They write "~".
- (4.1) and the line after it are what table I seems to use. Put in a 13 km star and a precision of 1.4%, and (4.1) gives 1.05 x 10⁻³² s for the double pulsar. The table gives 1.14 x 10⁻³². (4.1) also has (2 pi)^(2/3) where (3.8) over (3.9) gives (2 pi)^(1/3), and the line after it has a factor of 3/2 that I don't think belongs.
- Done directly, the double pulsar in 2006 gives about 8 x 10⁻²⁷ s, which is 7 x 10⁵ times weaker than the table.

**So the criticism is right in kind, but "a factor of about 3 x 10⁵" doesn't explain the pulsar it's attached to.** For Hulse-Taylor I find about 6 x 10⁷, partly because their formula leaves out the orbit's eccentricity. (`yang_table.py`. The timing precisions are approximate, and other choices of input could explain part of the gap.)

**Recommendation.** In a paper, say nothing about errors. Credit them for the drag and the pulsar test, and write only: "We use our own estimate, which is weaker than their table I." INSPIRE lists no journal version, so this is a preprint's estimate, and the main point of theirs, that pulsars test this well, is right. On this page, replace the caution with:

> *Their numbers.* Their table I gives much tighter limits than ours. We get weaker ones from the same drag formula, and haven't settled why. We use our own. We'd change our mind if someone showed that the drag's power goes as one power of the speed.

## 8. Other wording that outruns its proof

- **"If gravity isn't quantum, its average law needs a preferred state of rest, or empty space glows."** Too wide. The theorems assume that averages follow from a law linear in the quantum state, that matter feels the record's noise or that gravity can't entangle, that the pull is causal, and lowest order. Write: "**Our two theorems say that, for two wide classes of theory at lowest order, ...**"
- **"The last way out"**, in "What it leaves open". Three are open here: the tuned filter, drag through derivatives, and a frame that matter carries along. Write "**this way out**".
- **"Yes, one is left"** should be "**Yes, at least one is left**".
- **"At some frequency the pull must be stronger than Newton's"** should be "than Einstein's average". It's at high frequency, where Newton's law doesn't apply.
- **Section 5's label, "The clash with the glow is PROVED given..."** Make it "PROVED given the setting, the two leaps and a weak-field star".
- "All eight powers of ten open and untested": the bottom edge moves to about 2 x 10⁻⁴ eV.

## 9. What would be worth writing

One clear statement, once someone else has checked it: *for a classical record on a fixed cosmic clock, a filter that never makes gravity stronger than Einstein's can't both darken space and let the double pulsar orbit as it does.* It would matter to people who build classical or collapse models with a delay. Theorem 4, renamed, is a remark. Showers aren't ready.

## 10. What I didn't check

The heating, fast-particle and SME rows of section 6, the order G² estimate for electrons beyond its arithmetic, the soft-emission code, and the literature searches. The measured X-ray and gamma-ray sky comes from the same published fits that the page uses.
