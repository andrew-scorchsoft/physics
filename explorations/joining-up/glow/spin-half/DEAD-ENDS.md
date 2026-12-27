# Dead ends

## Statements that are FALSE

- **"Any massive or massless matter glows, whatever the mix."** FALSE. A trace-only pull makes no massless spin 1/2 and no light at order G, and none with total angular momentum of 3 or more at order G², because a rescaling removes it. Mass is what makes the electron feel it.
- **"The electron's double pole is always there if heavy masses attract."** FALSE. Take f2 = 2m²/Q² and f0 = (8m² - 3Q²)/Q². Heavy masses feel exactly Newton's pull, and the pole vanishes at every Q. That case fails at order G instead.
- **"Compare electron pairs with a light budget."** FALSE as a method. Electrons below about 85 MeV don't cool in the age of the universe. This would have given 0.1 GeV. The honest figures are 1 GeV (X-rays) and 3.5 to 4 GeV (critical density).

- **"A trace-only pull makes none", with no limits.** Too strong. At order G² a leftover that isn't a rescaling could still make pairs with J = 2.
- **"Contact terms drop out because of the vierbein's form."** Not enough. That covers the record's noise only. Decoherence and time ordering bring other local terms. The [lemma in section 2](PROOF.md#2-keep-pairs-of-total-angular-momentum-3-or-more) covers them all.
- **"J of 3 or more is always safe."** FALSE for couplings with two or more derivatives on the electron. Their local terms reach J = 3. A minimally coupled particle has none.

## Things that don't work

- **Leaving out the spin connection.** It's easy to think that it drops out for a symmetric vierbein. That's true with one kick. With two it's needed, or the amplitude depends on coordinates by half its size. (It has J = 1 at most, so it doesn't reach the final bound.)
- **Using the full two-kick amplitude.** As for scalars, it isn't conserved on each leg. Only pairs with J of 3 or more are safe.
- **Copying "spin 4 and above" from the scalar proof.** It's valid but wasteful. For particles with spin, the cut is on total angular momentum, not on the orbit, and 3 is enough.
- **Hoping the spin sum is a sum of positive terms.** It isn't. t(n) changes sign with direction. The proof needs the double pole, and the absolute value inside the integral.
- **Testing the pole by stepping towards it.** Two steps gave only 3 to 5 digits. The mean over a circle round the pole gives all of them.
- **Slow kicks with very heavy pairs in the tensor code.** At pair masses of 40 m the large parts cancel badly, and the code is 5% off. `size.py` uses the direct formula instead.
