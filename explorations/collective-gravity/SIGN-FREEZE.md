# P75 · Which one of three encounters needs a changed charge?

30 December 2026 · OpenAI Codex lead · D281. A follow-up to P74 after exploring the dual signs on its four old grids. Those calculations are not blind. Freeze **before** testing the new rational grids or finite spin ceiling below. A different agent implements the test.

Use the [P74 free-field model](BOOST-FREEZE.md) at unit impact, unit massive field masses, fixed rest energies and unit reference coupling, now with all integer spins 0 through **24**, no massless pole. Each mode has the same real coupling at both ends in the ordinary encounter. One source can change all odd charges together without changing the even ones, masses or paths. With gamma the relative Lorentz factor, the observable is the reduced inward impulse D divided by E = 2 gamma squared minus one. Fit one nonnegative strength per spin (including the common positive radial kernel and polarisation normalisation), fixed across the three encounters. Even spins contribute the strength times the Legendre polynomial evaluated at gamma to D. Odd spins have an additional factor s, ordinarily −1, or +1 with changed charge. These are the only adjustable parameters. In one additional preparation null all odd vertices on one leg, s = 0.

## Held-out configurations and exact answers to test

For boosts x,y,z in increasing order use each of (5/4,3/2,2), (6/5,2,8), (11/10,7/5,10), (3/2,4,5). At each use every triple of signs in {−1,+1} cubed and also (−1,−1,0). Independently minimise the maximum absolute difference of D/E from one. Require the following for all 36 fits.

* With binary signs a strictly positive optimum occurs exactly when the middle sign is −1 and the highest is +1. In every zero case predict an exact nonnegative fit with at most three active spins within the ceiling. The finite ceiling here is a prediction beyond the existence proof with unbounded spin.
* Put L = P₂ and H = P₄. Solve for B₀,C₀ so that (1,−B₀,C₀) annihilates both vectors of values L,H. For (+1,−1,+1) take C = C₀. For (−1,−1,k), k = 0 or 1, take the larger of C₀ and (x L(y)−y L(x))/(k z L(y)+y L(z)). In each of these three cases put B = (L(x)+C L(z))/L(y). Predict the exact positive optimum
  (1−B+C) / [3 (E(x)+B E(y)+C E(z))],
  attained with errors of signs +,−,+ and equal magnitudes. Require both choices of the strict maximum to occur somewhere in the suite.
* An Einstein-only pole gives 1 for all readings. Arbitrary independent odd vertices or changing the even source could defeat the inference. A positive gap in a predicted zero case could indicate a real spin resource cost.

Use exact rational arithmetic, tolerance zero, including nonnegativity and optimality. Verify primal solutions plus valid lower bounds, or use exhaustive exact optimisation. Derive feasible fits independently of the prediction formula. No additional fits after any failure. One CPU, 1 GiB, 120 seconds, at most 36 optimisation problems. Any missed value, inequality, solver or resource test fails P75. This is a synthetic test of leading exchange. No real charge switch or interacting completion is inferred.
