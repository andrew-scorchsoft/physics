# Dead ends

## Statements that are FALSE

- **"Any massive or massless matter glows, whatever the mix."** FALSE. Massless spin 1/2 and light don't feel a trace-only pull at all, because they can be rescaled to remove it. Mass is what makes the electron feel it.
- **"The electron's double pole is always there if heavy masses attract."** FALSE. Take f2 = 2m²/Q² and f0 = (8m² - 3Q²)/Q². Heavy masses feel exactly Newton's pull, and the pole vanishes at every Q. That case fails at order G instead.
- **"Compare electron pairs with a light budget."** FALSE as a method. Electrons below about 85 MeV don't cool in the age of the universe. This would have given 0.1 GeV. The honest figures are 1 GeV (X-rays) and 3.5 to 4 GeV (critical density).

## Things that don't work

- **Leaving out the spin connection.** It's easy to think that it drops out for a symmetric vierbein. That's true with one kick. With two it's needed, or the amplitude depends on coordinates by half its size. (It has J = 1 at most, so it doesn't reach the final bound.)
- **Using the full two-kick amplitude.** As for scalars, it isn't conserved on each leg. Only pairs with J of 3 or more are safe.
- **Copying "spin 4 and above" from the scalar proof.** It's valid but wasteful. For particles with spin, the cut is on total angular momentum, not on the orbit, and 3 is enough.
- **Hoping the spin sum is a sum of positive terms.** It isn't. t(n) changes sign with direction. The proof needs the double pole, and the absolute value inside the integral.
- **Testing the pole by stepping towards it.** Two steps gave only 3 to 5 digits. The mean over a circle round the pole gives all of them.
- **Slow kicks with very heavy pairs in the tensor code.** At pair masses of 40 m the large parts cancel badly, and the code is 5% off. `size.py` uses the direct formula instead.
