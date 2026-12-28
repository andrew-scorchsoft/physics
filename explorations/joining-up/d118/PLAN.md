# D118. What could kill the proposed fraction?

28 December 2026. Start with D101's matched model, fixed bounded incident density, all trials charged. The receiver chooses at most m complex modes before the run and one hard comparison mode after the measurement.

1. A prior optimisation may already solve this cloud family. Search especially for Gaussian steering, separable fidelity and local asymptotic normality.
2. Test power laws with different prefactors. A grid of fixed directions becomes distinguishable and can fake perfect recovery. Vary the resolution. On a local straight patch, try mixing position readouts coherently before keeping the largest conditional eigenvalue. A gain would kill the simple quadrature proposal.
3. A general choice of m modes may focus high multipoles on parts of the packet, or use incompatible quadratures. A sharp upper bound must allow both. A mean Fisher information bound alone need not suffice.
4. With an aperture, distinguish a limit of w from meeting w at finite a. Count the fringe outside the caps too.

**NUMERICAL.** Run `OPENBLAS_NUM_THREADS=1 python mix.py`. For a one-dimensional real displacement split in proportions α and 1−α in squared norm, the columns are accessible position outcomes, the residual overlap is Gaussian and the score sums the top eigenvalues. Try 500 complex two-column rotations per setting. At α=1/4 and spacing 1/4 on [−8,8] the uniform finite window scored 0.69122. One rotation gained about 5.7 × 10⁻⁷. With a Gaussian prior of standard deviation 2 on that window the score was 0.70328 and the best gain below 2 × 10⁻¹¹. A finite uniform window is a poor proxy for proving exact optimality. Keep its edges out of any Gaussian claim.
