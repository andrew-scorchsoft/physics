# Spatial gravitational witness

This is a controlled matter-source calculation on a fixed background, using the nonrelativistic limit of a free, minimally coupled real scalar in a periodic patch. The two groups of momentum modes are the two subsystems. The response and noise are predictions of the prescribed source states. No astronomical measurements enter this calculation.

Run the following command with Python 3. The calculation uses the standard library.

    python witness.py --csv witness.csv

Particle states are represented by occupation-normalised multisets of momentum labels. Acting with the full Fourier density translates one occupied momentum to any required final momentum, including initially empty modes. The calculation verifies the exact static structure factor, elastic and recoil spectral weights, equal retarded kernels on a 25-by-25 grid of probe momenta at four times, the separable controls, the fluctuating-number squeezed-state mixture, and several higher-occupation examples. Origins and number phase references are distinguished in the manuscript section.

The CSV reports the fourth falling factorial moment of the particle count in `factorial4`. Its separability floor assumes four initially occupied momentum modes and applies on the two diagonals labelled by nonempty `sep_lower_four_mode`. A finite mixture of the minus state, vacuum and a four-particle occupation gives 1.16 against a separable floor of 1.60. The control prepared by global phase averaging of a product of two local vacuum–pair superpositions gives 0.75 against a floor of 0.50. The calculation constructs that control by multiplying the local amplitudes and eliminating coherences between different total numbers. For a fixed-number classical spatial counterfeit outside the four-mode support, see the companion `classical_dimers.md`.

## References

- W. Hu, R. Barkana and A. Gruzinov, Fuzzy Cold Dark Matter, Phys. Rev. Lett. 85, 1158 (2000). Nonrelativistic scalar-gravity framework. https://doi.org/10.1103/PhysRevLett.85.1158
- B. L. Hu and E. Verdaguer, Stochastic Gravity: Theory and Applications, Living Reviews in Relativity 11, 3 (2008). Distinguishes expectation-value gravity from stress noise and metric fluctuations. https://doi.org/10.12942/lrr-2008-3
- S. D. Bartlett, T. Rudolph and R. W. Spekkens, Reference frames, superselection rules, and quantum information, Rev. Mod. Phys. 79, 555 (2007). https://doi.org/10.1103/RevModPhys.79.555
- C. Simon and D. Bouwmeester, Theory of an Entanglement Laser, Phys. Rev. Lett. 91, 053601 (2003). Related finite-particle pair superpositions in quantum optics. https://arxiv.org/abs/quant-ph/0302023
- M. Hillery and M. S. Zubairy, Entanglement Conditions for Two-Mode States, Phys. Rev. Lett. 96, 050503 (2006). General moment-witness background. https://doi.org/10.1103/PhysRevLett.96.050503
