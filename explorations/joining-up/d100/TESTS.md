# D100. How the detector proposal could fail

27 December 2026. Before proof, try these failure tests.

* Hold a detector region fixed and refine the lattice. Check whether an apparent improvement simply removes ultraviolet noise by keeping the cutoff finite. A sharp crop can itself cost unbounded energy.
* Take the same wave in the two particles. Compare the vacuum contamination of a local oscillator, the mismatch in one-particle norm, its energy-weighted error and the signal available to a remote probe. Include both canonical variables. Test smooth as well as hard edges.
* Challenge any rate based only on the mass. A smooth packet can have a long spatial tail, or a zero at the complex mass shell. A false-positive estimate alone says little about retaining an arbitrary relative phase.
* Try to defeat a lower bound with coherent controls, an arbitrarily large local algebra, pre-shared probe states or a long measurement. Include what fits in the causal past of the readout. Demand deterministic transfer on a reference-entangled input.
* Test the upper bound with the field energy along the operation, and distinguish a bounded local operation from an implementable interaction. Do not count resetting a readout as transferring a qubit.

**NUMERICAL.** Run OPENBLAS_NUM_THREADS=1 python -B edge.py. The one-dimensional check uses mass one and a periodic interval of length 128. Set f=ω^(−1/2)g with ω=√(1−∂²), g a positive smooth bump on [−1,1] normalised so ‖f‖=1, and h=ω^(−1)g. Crop g and h with the same window and restore their canonical pairing. The spurious creation coefficient is half the difference of the resulting two one-particle smearings. At radius 2 the squared energy norm of this coefficient grew from 0.04507 to 10.79017 as the grid went from 1/16 to 1/4096 with a hard edge. For a unit-width smooth edge it stabilised at 0.0105133. This tests a coefficient, not the total work of a detector.

For radii 2, 6, 10 the smooth-edge vacuum occupations were 0.00411, 4.24×10⁻⁷ and 8.48×10⁻¹¹. The normalised overlaps with a remote translated field smear were 0.01721, 0.0002121 and 0.000003128. A second method on the line using the K₀ kernel agreed to better than one part per million at all six radii tested. Replacing g by a normalised (1+x²)^(−3/2) at radius 10 gave remote amplitude 0.00106. This second example has a spatial tail and is smooth on the line. Its periodic extension has an edge artefact at the box boundary. We do not extrapolate this grid to a universal rate.
