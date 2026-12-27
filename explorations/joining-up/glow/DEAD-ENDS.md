# Dead ends

What failed on the way, kept so that nobody repeats it. The two older lists still hold: [rest-frame](../rest-frame/DEAD-ENDS.md) and [boosts](../boosts/DEAD-ENDS.md).

## Claims we made that are FALSE

- **"The pole is Newton's combination, whatever the mix."** FALSE at finite Q. It's the static pull between two copies of the *same light particle*, with a p² term in the vertex that the first version left out. For a minimal scalar of mass m, take f2 = -(4m² - 2Q²)²/(32 m²Q²) and f0 = -(4m² + Q²)²/(8 m²Q²), relative to Einstein's. There's no pole at any Q. Yet the pull between heavy masses is Newton's times 1 - Q²/(8m²), so it isn't zero. [Section 5](PROOF.md#5-any-mix-of-spin-2-and-spin-0-at-second-order-not-yet-refereed) covers this case another way.
- **"Three directions can't all vanish, so the trace can't."** The first half is true. It doesn't prove the second.
- **"Electron pairs of 40 MeV pass the light budget."** FALSE. A factor 1/(2 pi)⁴ was missing. The right figure is about 180 MeV, and light is the wrong budget for electrons, because they take far too long to turn their energy into light. Use pions.
- **"So the average pull must have a rest frame"**, from light at order G alone. FALSE as an inference. A relativistic average that leaves Einstein's below tens of metres was still a way out. Order G² closes it, once refereed.
- **"About 70 metres (35 to 140)."** FALSE as quoted. The honest range is 20 to 150.
- **"Extra drag on matter gets round the least noise."** FALSE for drag alone. Drag needs decoherence of its own, and the two cancel at best. The real way out is a pull that the record doesn't carry.
- **"R32 is true after all."** Don't say so. R32 is about finite heating. This needs endless time, empty space and order G².
- **"It must fail above 0.7 MeV."** Too strong. Einstein's response can't hold over the whole region up to there.

- **"Noise, memory and decoherence are otherwise free."** FALSE. Noise tied to the record gets round the bound. See the next section.
- **"Two kicks have the same amplitude, whatever noise they come from."** FALSE. The square of the disturbance treats the record's noise and decoherence differently, so the contact term differs. Leaving out pairs of spin 0 repairs the proof ([section 4](PROOF.md#4-order-g²-a-pull-that-sees-only-the-trace)).
- **"The pion glow is 10⁴ eV/cm³ by 0.3 GeV."** Not a floor. Nearly all of it is pair spin 0, which depends on that contact term. About 40 is the safe figure.
- **"A trace-only pull closes the tens-of-metres way out by 25 powers of ten."** Mixed up. 25 is for any mix with Newton's pull. A trace-only pull gives 26, but it has no pull on light, so there's nothing for it to close.
- **"Einstein's law on light is tested at 52 micrometres."** FALSE. Those tests are of the pull between masses. That's a mix of spin 2 and spin 0, and light feels only spin 2.

- **"The mean of phi² is at least the integral of |F|."** FALSE. That holds for the whole noise, phi + xi. No proof used it.

## The counterexample: noise tied to the record

The final referee found this ([section 2](REFEREE-FINAL.md#2-the-counterexample-hunt), `referee-final-code/correlated.py`). It's why the setting now says that other noise is independent of the record.

Take one momentum and a real response F. Matter feels phi + chi, where phi is the record, with variance M. chi is hidden noise with variance D and covariance c with the record.

- Positivity needs only D - c²/M - F²/(4M) >= 0.
- The noise on matter is N = M + D + 2c.
- Choose c = -M and D = M + F²/(4M). Then **N = F²/(4M)**, which is as small as you like for a large M.

The average pull is still F, and the vacuum is nearly dark.

**Why it's a direct force in disguise.** With c = -M, the hidden noise is minus the record's own noise, plus an independent part. So matter feels phi + chi = F T + (a little noise). The record's noise has gone, and the pull arrives as a plain force that never needed the record. Nothing here says that such a force is impossible. It's just not a pull carried by a classical record, and it's the kind that could entangle two masses.

**In between.** Given the record, the average of chi is (c/M)(phi - F T). So the record carries a share (1 + c/M) of the pull, and the rest is direct. Then

  N = (M + c)²/M + (D - c²/M) >= (M + c)²/M + F²/(4M) >= |1 + c/M| |F|.

So the least noise is set by the share that the record carries. `repairs.py` checks it at 200,000 random settings. [A referee](REFEREE-CHANGES.md#5-independent-noise-and-the-share) derived it for any number of directions and complex F.

## Ideas that don't help

- **Louder noise.** It makes more light.
- **Newton's law at 52 micrometres against "tens of metres", at order G.** Not a clash by itself. That test sees a mix of spin 2 and spin 0, and light sees only spin 2.
- **Using the full two-kick amplitude for mixed spins.** It isn't conserved on each leg, so the answer depends on the choice of coordinates. Only pairs of spin 4 and above are safe.
- **Integrating first and taking the size after.** The integrand changes sign over the pair's directions. The bound has to be used point by point.
- **The tuned case for pions.** The proof uses a point-like vertex at timelike momentum. A pion's isn't real there.
