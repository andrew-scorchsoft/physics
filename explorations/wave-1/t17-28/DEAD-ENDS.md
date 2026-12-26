# Dead ends for T17-28

**Integrate across the wall first (the entry's own first lemma). FALSE as a general lemma.** A covariant, conserved, local 5D tensor can have a `z`-integral whose total energy depends on the shape of the box. The example is a linear improvement term built from a massless bulk scalar (PROOF.md, last section; `verify.py`, check C). Don't retry without a hypothesis that rules such tensors out. Working slice by slice avoids the integral.

**Hide the energy at exactly parallel momenta. Fails.** Kernels like `(E'-E)^2 delta^2(p'_perp)` do give a finite total, which looked like a counterexample for a while. Boost covariance forces that total to scale as `1/E` or a lower power, never `E`.

**Localise helicity two by giving a massive 5D Fierz-Pauli field a depth-dependent mass `m^2(z)`. Fails the unitarity requirement.** A massless mode needs `psi'' = m^2 psi`, so `int m^2 psi^2 = -int psi'^2 < 0` and `m^2` is negative somewhere. Substituting `h_MN = d_M A_N + d_N A_M` turns the mass term into `-(1/2) m^2 F^2` plus terms with fewer derivatives, which has the wrong sign there. This covers a free field with only its mass varying, not every spin-two model.

**Put a free 4D graviton on the wall by hand. Not a counterexample.** It exists and is unitary, but its energy tensor depends on the gauge choice, so H2 fails. The same goes for the graviton zero mode of a fixed Randall-Sundrum background.

**Linearised gravity as an edge mode of a 5D topological field (Chen, Joung and Mkrtchyan, arXiv:2604.11884). Not a counterexample, on our reading.** We searched the text and found no stress tensor discussed. We read this as another case where H2 isn't met, but the paper doesn't say so. In fairness, evading Weinberg-Witten isn't its aim.

**Zhang and Hu's quantum Hall graviton. Not a counterexample.** Its edge isn't Lorentz invariant (Elvang and Polchinski, hep-th/0209104, conclusions).

**Extend the wall beyond four dimensions the same way. Doesn't work directly.** With more dimensions the group fixing `p` and `p'` is larger, and two opposite gravitons can combine into something invariant. Step 2 is special to 4D walls.
