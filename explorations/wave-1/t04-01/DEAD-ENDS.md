# Dead ends for T04-01

- **"Positive random walks can go below d if you break rotation symmetry."** I expected a counterexample from a lattice-like walk with a rare incommensurate jump. The argument dropped a cross-term. An optimised search (`scripts/walk_search.py`, 120 starts, 1 and 3 dimensions) found no value below d, and it led to theorem 5 instead. Note that the search only covers up to four jump lengths.
- **False alarm.** An early version of that search reported d_s - d = -1.2 in three dimensions, twice. Both were a momentum grid too coarse for a fast walk. The step has to resolve 1/sqrt(D s).
- **Deciding the graviton's sign without a gauge.** The low-energy coefficient of the transverse-traceless propagator changes sign inside the usual two-parameter gauge family. So no statement of the form "the graviton propagator is positive, therefore d_s >= 4" is gauge independent.
- **A bound using concavity.** It works, but it's stronger than needed. p^2 G not decreasing is enough.
- **Applying the theorem directly to dynamical triangulations.** Their spectral dimension comes from a walk on the geometry itself, not from a propagator, so theorem 1 says nothing about it. Theorem 4 is the relevant statement.
