# Dead ends

- **Bounding the kernel correction spin by spin.** Not wrong, but unnecessary. Averaging with Gegenbauer's product formula gives an exact square, then leaves a correction to bound for each J. Treating q as a distance on a sphere removes J first. Use that instead.
- **Smearing away from t = 0.** Can't work. A smearing function that is non-negative for all spins must be largest at q = 0. A version vanishing there goes negative (`functional.py`).
- **Making the kernel exactly constant by mixing in higher sum rules.** Multiplying rule k by powers of q^2 changes the factor (2-y)/(1-y)^2, but the symmetry under y -> -y/(1-y) stops it becoming constant. Not needed in the end.
- **Proving the no-go from the g2 rule at each t < 0 alone.** FALSE. See Proposition C. Positive couplings can hide in a spike at t = 0.
- **Couplings that evade everything at once.** Not found. The ones we have break either the g0 rule or analyticity, and aren't symmetric under s <-> t.
