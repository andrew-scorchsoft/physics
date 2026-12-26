# Dead ends for T17-28

**Integrate across the wall first (the entry's own first lemma). FALSE as a general lemma.** A covariant, conserved, local 5D tensor can have a `z`-integral whose total energy depends on the shape of the box. Or the integral can diverge outright. The examples are an exact free-field one and a first-order one using an improvement term linear in a massless bulk scalar (PROOF.md, last section; `verify.py`, checks F and C). Don't retry without a hypothesis that rules such tensors out. Working slice by slice avoids the integral.

**Hide the energy at exactly parallel momenta. Fails.** Kernels like `(E'-E)^2 delta^2(p'_perp)` do give a finite total, which looked like a counterexample for a while. Boost covariance forces that total to scale as `1/E` or a lower power, never `E`, when the box shape is free. In a box of one fixed shape they **can** imitate the energy exactly (next entry).

**Check that the energy adds up in one shape of box only. FALSE as a sufficient condition.** The referee's helicity-two tensor passes in every large box with `L = R`, with a uniform bound, and fails when `L/R` changes, because its total goes as `(R/L)^2` (PROOF.md, "Why one shape of box isn't enough"; `verify.py`, check G).

**Extend the ban to blurred gravitons as a size limit: "spread in mass below mu means energy no more local than 1/mu". FALSE as we first proposed it.** Take a free massive spin-two particle and the tensor `(e.e'*)^2 (p p' + p' p - g(p.p' - m^2))`. It is covariant and conserved, and the usual extra spin term doesn't alter its light-front energy component. In light-front helicity its helicity-two part is exactly point-like at every momentum transfer, however small `m` is, and a spread of masses doesn't change that. The rotation argument is satisfied because the elements for lower helicities grow like powers of `q/m` (`verify.py`, check H). A replacement idea is in `proposals.jsonl`.

**Localise helicity two by giving a massive 5D Fierz-Pauli field a depth-dependent mass `m^2(z)`. Fails the unitarity requirement.** A massless mode needs `psi'' = m^2 psi`, so `int m^2 psi^2 = -int psi'^2 < 0` and `m^2` is negative somewhere. Substituting `h_MN = d_M A_N + d_N A_M` turns the mass term into `-(1/2) m^2 F^2` plus terms with fewer derivatives, which has the wrong sign there. This covers a free field with only its mass varying, not every spin-two model.

**Put a free 4D graviton on the wall by hand. Not a counterexample.** It exists and is unitary, but its energy tensor depends on the gauge choice, so H2 fails. The same goes for the graviton zero mode of a fixed Randall-Sundrum background.

**Linearised gravity as an edge mode of a 5D topological field (Chen, Joung and Mkrtchyan, arXiv:2604.11884). Not a counterexample, on our reading.** We searched the text and found no stress tensor discussed. We read this as another case where H2 isn't met, but the paper doesn't say so. In fairness, evading Weinberg-Witten isn't its aim.

**Zhang and Hu's quantum Hall graviton. Not a counterexample.** Its edge isn't Lorentz invariant (Elvang and Polchinski, hep-th/0209104, conclusions).

**Extend the wall beyond four dimensions the same way. Doesn't work directly.** With more dimensions the group fixing `p` and `p'` is larger, and two opposite gravitons can combine into something invariant. Step 2 is special to 4D walls.
