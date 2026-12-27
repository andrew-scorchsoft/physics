# Dead ends

What failed or had to change, kept so that nobody repeats it. 27 December 2026.

## Wordings that are FALSE

- **"If gravity can't entangle and its pull is relativistic, the vacuum glows without limit."** FALSE without the drag. If both species feel a drag that grows faster than frequency squared in one frame, the glow is finite and the pull stays exactly relativistic ([section 5.2](PROOF.md#52-drag-with-a-frame)).
- **"No entanglement in the lab, plus relativity as tested, means the vacuum glows."** FALSE. Gravity that acts only on particles already there is relativistic, can't entangle, and leaves the vacuum dark. It breaks causality only within about a Compton wavelength ([section 5.1](PROOF.md#51-the-best-counterexample-gravity-that-acts-only-on-particles-already-there)).
- **"Can't entangle, tested on the vacuum, gives the inequality."** FALSE. With both species in the vacuum the test is empty. One must start excited.
- **"A louder record stops entanglement."** FALSE if both species feel the *same* noise. Then some input entangles, however loud it is.
- **"Pure friction is still an exception."** FALSE here, though true for the glow result at order G. A cold common bath entangles excited matter.
- **"Light must glow."** Not shown. Only the two species together have a floor. Light can be quiet if the other is loud.
- **"The unequal threshold isn't written out anywhere."** FALSE. Mari, Zippilli and Vitali have it in their supplement, equations S.25 and S.33.
- **"Choose one: a rest frame in the average law, a breach of causality, or a glow without limit."** FALSE as worded. It left out kicks on both species at once, and gravity that isn't linear in the state.
- **"Gravity on existing particles only is relativistic, noise included."** Too strong. It's shown at first order only, and only if a one-species energy shift is chosen to suit. Diósi's objection to a similar model may bite beyond that ([section 5.1](PROOF.md#51-the-best-counterexample-gravity-that-acts-only-on-particles-already-there)).
- **"Drag lowers the noise."** FALSE in general. It lowers the least rate of kicks that add energy, at timelike momentum. The total noise goes up, as Angeli's thesis found for masses on springs.
- **"If the receiver's exact response is the same for every boosted packet, it makes infinitely many particles."** FALSE for bosons. The exact inequality bounds pairs, roughly the average of N², not N. Rare, violent flashes keep N finite ([joint-kicks](joint-kicks/PROOF.md)). We said this in section 6, and so did the blind report and the first referee. At first order it isn't shown either, because a loud source can leave the receiver with a finite total.
- **"The exact inequality bounds the chance of finding a packet."** True only for X = |0><a|. For a field operator such as ab, it bounds the number of pairs.
- **"The theorem holds for kicks on both species at once."** FALSE if causality isn't asked for, by the same flashes. With causality it's open.
- **"The rate can't be finite", full stop.** Too strong. It can't be both finite and first order in gravity's strength.

## Steps in the first proof that needed repair

- **Expanding in ε in endless space.** Any steady glow makes that expansion fail. Use a box, and let ε go to zero first.
- **"A smooth packet fades fast, in any field theory."** FALSE at thresholds and stable particles. Ask for smooth pair strengths on one range of s.
- **The F. and M. Riesz theorem on part of a line.** Its usual form needs the whole line. The patch argument doesn't need it.
- **The first bound (5), with |F|²/4.** True, but 2 to 4 times too weak when drag is positive.
- **Drag as w⁵ as if it were a theory.** It has runaway solutions once it's kept exactly.

## Ways out that don't work

| Tried | What happens |
| --- | --- |
| Cold monitors, zero-temperature baths | They need drag. If the drag is relativistic, so is the least glow. Smaller at each boost, still infinite in total |
| Drag that grows without limit with s | The glow at each s is smaller but positive. The boost sum is infinite at every s |
| One-way pull (1 pushes 2, not back) | Least G_1 G_2 is F²/4 instead of F², with no drag. Still infinite |
| A contact pull that's equal and opposite, so h = 0 | With no drag, positivity alone needs G_1 G_2 >= \|q\|². With drag, (4) still holds. Still infinite |
| Tied noise in the two species | It drops out of inequality (4) |
| A frame in the drag of one species only, two-way pull | Use the other species. Still infinite |
| A pull only between spacelike momenta | Works, but isn't causal. A causal pull has analytic F, so it can't vanish at timelike P |
| A frame in the noise | Doesn't help. Only the average law enters |

## Slips on the way

- In the first version of `four_rates.py` the direct force was entered at -P instead of P. The no-entangling rule then failed in 154 of 1500 cases. The rule was right and the code was wrong.
- The planned order G² proof isn't needed for "infinite". It was meant for pure friction and tuned mixes, and order G already covers them here.
