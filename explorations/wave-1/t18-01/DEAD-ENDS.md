# Dead ends for T18-01

- **"Exactly, for any finite set of observables."** FALSE. A reading with zero spread can carry a nonzero symmetrised third moment (one qubit, PROOF.md, Theorem 2). Don't restate the claim without "to any accuracy" or "positive definite covariance". The failure was in substance published in arXiv:1308.4239, Section IV.
- **Looking for a response function that breaks the classical model at third order.** Can't work. Positive covariance leaves every causal response free, and singular covariance obstructs only through the third moment.
- **Looking for extra evidence in higher-order small-push responses of a time-ordered experiment.** Can't work against noise-driven models (Theorem 4). It is still open against Hamiltonian models and for separated regions.
- **Hoping that a lowest energy alone rules out the third-order imitator.** It doesn't. The state sits at one value of the free energy, so the energy function can be flattened off everywhere else (Theorem 2A). Demand passivity instead.
- **Using thermal (KMS) relations as a certificate without assuming classical equilibrium.** Theorem 3 gives an energy-conserving counterexample.
- **Calling the vacuum's zero-spread exception a loophole.** For any finite list of local field readings it never occurs (Theorem 2C).
- **A Leggett-Garg example with three directions in one plane.** The covariance is singular, so the solver reports "impossible" at third order for the wrong reason. Use directions that aren't in one plane.
- **Plain integer grids in the linear programme.** They miss models when one direction has a small spread. Aligning the grid with the covariance fixes it.
