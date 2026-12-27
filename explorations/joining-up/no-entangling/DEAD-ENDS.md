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
