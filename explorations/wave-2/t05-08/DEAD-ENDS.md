# Dead ends: T05-08

- **Claiming the headline. KNOWN.** "Classical gravity must break momentum conservation" is Theorem 5 of 2501.13030. The registry's closest-paper line had missed it. Don't restart from there.
- **A fixed minimum leak. FALSE.** We hoped for "total momentum must spread by at least X". An explicit local model makes the spread as small as you like: measure each position weakly, then give both masses equal and opposite pushes. Only the product with the single-mass noise is bounded.
- **The Markovian Gaussian bound as a result of ours. KNOWN in effect.** `D_A D_total >= (hbar K)^2` follows in one line from the determinant bound in 2603.26075 and 2605.26215.
- **Beating single-mass tests by watching the centre of mass.** No gain. The bound on the two separate masses is the same size, and ordinary noise adds to the total as well.
- **Heating as a signal.** At the threshold it's about 10^-41 watts for milligram masses. Not useful.
- **"Creates no entanglement between two bare particles" as the general hypothesis.** Too weak to prove Theorem 1 as written: swapping two particles creates none, yet isn't a mixture of local operations. The proof needs the version that allows extra systems. For Markovian position-only noise, product states are enough (Theorem 2).
- **Noise linear in position as a test case that should pass.** In the first run of `verify.py` it failed. It can only cancel a quadratic potential, and on a lattice Newton's potential has higher terms. We replaced it with noise that tells every site apart. 2603.26075 makes a related warning about Gaussian noise.
