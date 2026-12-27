# Leads: answers we stumbled on while checking

**26 December 2026.** Agents were asked to break our [dominoes](DOMINOES.md). On the way they came up with possible answers to some listed problems. **None of these has been refereed unless it says so**, and none meets the bar of a breakthrough. They are saved here so nobody has to find them twice. Before using one: search for earlier work, then give it to a fresh referee.

## The best of these: a calm string universe without supersymmetry doesn't stay calm

[Q0188](areas/strings.md#q0188). NUMERICAL, one agent, one method, no referee. [Full report and scripts](leads/Q0188/REPORT.md).

Some string universes without supersymmetry have exactly zero vacuum energy at the first level of precision (one loop). Two 2026 papers, [2602.07113](https://arxiv.org/abs/2602.07113) and [2607.15349](https://arxiv.org/abs/2607.15349), say the next level (two loops) is their main open question. An agent sent to talk us out of working on it found three things:

- **The reason for the zero doesn't carry over.** This has been in print for one model since 1998 ([hep-th/9807076](https://arxiv.org/abs/hep-th/9807076), section 3). The agent has a short argument that it fails for the whole class. It leans on a published conjecture, and failing doesn't by itself mean the energy isn't zero.
- **For that 1998 model, the two-loop energy looks non-zero.** The agent built the full expression from published formulas and added it up. It was positive at all 8,463 points tried. We found nobody who had done the sum.
- **There's a gap.** A possible extra term at the edge of the calculation ([1304.2832](https://arxiv.org/abs/1304.2832), section 3.2) wasn't checked, and the physical sign and size aren't fixed.

**Would it matter?** Not much. Experts expect a non-zero answer. It would take the 1998 model off the table and help the 2026 authors. To finish it, a fresh agent should rebuild the sum another way, check that a supersymmetric version gives zero, and deal with the extra term.

## From checking "Prove the missing steps in a black hole count, for every gauge group"

Unrefereed sketches found while checking. [Q0242](areas/mathematical-physics.md#q0242): uniqueness over the origin follows from counting regular weights at level zero. [Q0243](areas/mathematical-physics.md#q0243): for N=4 with B, C, D groups the limiting eigenvalues are prod_a(1-y_a^n)/(1-q^n); numerics at N=15 and 60 converge to this like 1/N. [Q0244](areas/mathematical-physics.md#q0244): prod over positive roots of 4 sin^2(pi<rho,alpha>/h) = h^rank |P/Q^vee|, checked to 8 digits up to rank 100, cancels det K.

## From checking "Prove memoryless noise can't obey relativity in any local quantum field theory"

Possible short proof, unrefereed: energy-momentum gained by a Lorentz-invariant vacuum per unit volume is an invariant vector, so it is zero if finite. Zero means every noise operator maps the vacuum to itself, and local operators that do so are constants (Reeh-Schlieder). That would settle [Q0308](areas/quantum-foundations.md#q0308) for memoryless local limits, interacting or not.

## From checking "Test the geometric clock assumption for a massive particle in a ball"

On a lattice the proposed kill test is empty: a positive quadratic clock always defines a valid thermal state. Only the continuum limit can fail.

## From checking "Label-free descriptions that provably miss nothing, for particle flavour"

[Q0783](areas/quantum-information.md#q0783) looks solved for the largest tensor eigenvalue: it is the n to infinity limit of the n-th root of n copies of the state projected on symmetric subspaces, a sum of ordinary copy invariants. 2601.23243 proves convergence; 2603.01342 writes the averages as local unitary invariants. We checked it on the W state (tends to 4/9). The other eigenvalues still need a short argument.

## From checking "How fast do determinants built from squared factorials grow?"

[Q0438](areas/mathematical-physics.md#q0438): ratio of successive determinants behaves as (pi^3/sqrt 2) n^(3/2) (pi n/2e)^(4n). Derived heuristically from the Freud-weight formula, including the constant. Exact high-precision values agree with an error of 0.1% at n=160 and 0.05% at n=320, shrinking roughly like 1/n. No written proof yet;

## From checking "One number for both runaway inflation and rare black holes in the early universe"

[Q0629](areas/early-universe.md#q0629) looks likely to be yes. For a drift-free flat spot in slow roll the tail is (4/pi) exp(-pi^2/8 - rate) at a ripple threshold of 1, so any rate between 3 and about 36 gives a black hole fraction above 1e-16 without endless inflation in that region. This is a back-of-envelope estimate, not a full model.

## From checking "An exact computer judge for holographic entropy rules"

[Q0109](areas/quantum-information.md#q0109): 2408.04741 rules out some parameter values because no zero-or-one table was found, relying on a completeness argument that 2612.19239 now shows to be wrong. Those values need rechecking with fractional tables. [Q0100](areas/quantum-information.md#q0100) narrowed: the repairs in the proof of Theorem 5 of 2612.19239 keep entries whole, so zero-or-one tables always extend when no region repeats on the larger side. Only repeated regions remain. Our random solver search among small true rules with repeats found no failure so far.

## From checking "Shared fake universes to test today's cosmic hints fairly"

[Q0536](areas/dark-energy.md#q0536) is close to settled: 2612.12937 (December 2026) finds no significant jump in supernova brightness after look-elsewhere calibration (only z above 0.01, not blind, limited detection power), and 2301.01024 blames most of the nearby step on a known scatter bias. [Q0537](areas/dark-energy.md#q0537): 2607.13009 reports a 3.5 sigma feature near z=0.47 in DESI DR2 plus supernovae and says mocks make reconstruction bias unlikely.

## From checking "One formula for how graviton noise blurs any quantum object"

[Q0299](areas/gravity-quantum-tests.md#q0299) looks answerable now. For a flat inflationary background, 2607.20867 eq. 83 implies the blur is proportional to the integral of w|Q(w)|^2, Q being the quadrupole difference. We ran it numerically: a pulse of fixed size gives a value independent of duration; a superposition held at fixed separation for time T grows only as ln T (2.0 per e-fold in units where a Gaussian pulse gives pi); branches flying apart at constant speed and returning give T^4. So the fourth power is the separation growing with time, not a waiting-time law. Our own check, not refereed. It assumes phase-averaged waves and T much less than the age of the universe.

## From checking "One list of surfaces testing weak gravity for strings and axions"

[Q0896](areas/strings.md#q0896), partial answer (our argument, unrefereed). Supersymmetric black strings in M-theory carry charges inside the Kahler cone or that of a flopped space. For any such whole-number class D on a smooth Calabi-Yau, Kodaira vanishing and Riemann-Roch give h0(D) = D^3/6 + c2.D/12, which is above zero. So a holomorphic surface exists at every such charge and saturates the bound. The rule predicts no new geometry there. Only the directions outside those cones are open.

## From checking "Exact black hole state counts with two different spins"

[Q0076](areas/holography.md#q0076) is further along than listed: 2502.01614 also finds the unequal-spin departure at 10 and 15 colours and reads it as support for a transition to grey galaxies.

## From checking "How longest chains through random spacetime points vary and spread"

**Refereed: holds, with fixes. Low importance.** A fresh agent opened the source and couldn't break the argument, but it had to repair it. [Its report](leads/Q0062-time-from-volume.md) has the corrected proof, a simpler example in two dimensions and the numbers. The repairs are the referee's own work, so nobody else has checked those parts, and no specialist has checked any of it.

- **What it says.** In flat spacetime, getting the number of points right doesn't fix elapsed time exactly. Extra points along one line leave the counts within the allowed error, but make the longest chain too long. The error only grows slowly, as a power of the logarithm of the density, so counting still fixes time roughly.
- **What it doesn't say.** It doesn't contradict the paper's main theorem. The paper's time condition also needs repairing, because random points fail it as printed.
- **Credit.** We found no earlier explicit answer (searched INSPIRE, arXiv, the web and GitHub, 26 December 2026). But [1408.3464](https://arxiv.org/abs/1408.3464) already shows that extra points on the diagonal lengthen the longest chain, which is most of the idea in two dimensions. The author's later paper, [2610.36695](https://arxiv.org/abs/2610.36695), avoids needing the condition at all.

The original note, before those fixes:

[Q0062](areas/mathematical-physics.md#q0062) looks settled: volume control (F2) does not imply the time condition (F3) of 2607.05840. Take a random sprinkling that meets F2 with some slack and add evenly spaced points on one timelike geodesic, with v points per unit time. A diamond of height tau holds at most v*tau+1 of them, since the geodesic's time inside it can't exceed tau. F2 allows an extra count of order sqrt(rho V log), and only for tau above rho^(-1/d)(log)^(2/d). So v may be as large as a constant times rho^(1/d)(log)^(3/2-2/d), which beats the sprinkling's own chain rate rho^(1/d) by a growing factor in every dimension d of 2 or more. The longest chain is then too long by that factor and F3 fails. Order (F1) holds by construction. Our proof, unrefereed. The paper's theorem assumes F3 separately, so it survives. Also, our quick runs in two space dimensions gave variances 1.16, 1.44, 1.81 and 2.04 at 300, 1,000, 3,000 and 10,000 points: a power of about 0.43 in chain length, near the 0.48 we recall for surface growth (value not re-checked), with visible small-size drift.

## From checking "Do tiny curvature corrections make horizons? Use M-theory's first correction"

[Q0931](areas/black-holes.md#q0931) may have a short answer (our argument, unrefereed, and no literature search done on it yet). In eleven dimensions the cold D0-brane is a plane-fronted gravitational wave. For such waves every local curvature correction vanishes away from the source, at every order. So local M-theory corrections leave that solution unchanged and give no horizon. The scale-free region found in 2310.04488 would have to be a different solution or come from effects that aren't local, such as membranes wrapping the circle. This deserves its own check before anyone builds on the tiny horizon.

## From checking "Prove graviton collisions grow strictly slower than energy to the fourth"

[Q0144](areas/amplitudes.md#q0144) needs tighter wording. Gravity with extra dimensions has new particles far below the Planck scale, yet its lowest-order graviton collisions stay exactly Einstein's and grow as s squared. So a gap in scales alone cannot be enough. The new physics must change the lowest-order graviton collision itself. This is a loophole in the wording, not a real counterexample.

## From checking "Exact algebra to decide which measurement patterns can exist"

**Refereed: the proof holds, but the answer is KNOWN.** A fresh agent found no error in any step and confirmed it a second way. It also found that [2612.27917](https://arxiv.org/abs/2612.27917) (17 December 2026, an unreviewed preprint) proves a stronger fact: every 21-direction proof of this kind in six dimensions is the known complex set, up to relabelling and rotation. That set can't be made real, so our answer follows from theirs. Credit them. Ours is a short direct proof of one consequence, and it settles a side remark. It doesn't show that quantum theory needs complex numbers. [The referee's report](leads/Q0767-real-directions.md).

[Q0767](areas/quantum-foundations.md#q0767) looks settled: no real version exists. Label the bases 1 to 7 and let v_ab be the unit vector shared by bases a and b; write g(ab,cd) for their inner product, which is 0 if they share a label. (1) For disjoint ab and cd with e, f, h the other labels, expanding in basis e gives g(ab,cd) = P_ef + P_eh, where P_ef = g(ab,ef)g(ef,cd). Doing the same in bases f and h forces P_ef = P_eh = P_fh = g(ab,cd)/2. (2) For real vectors and three disjoint pairs with products x, y, z this gives x=2yz, y=2xz, z=2xy, so all three are 0 or all have size 1/2. (3) v_ab has length 1 in basis c, where only four terms can be non-zero, so all four have size 1/2. (4) v_ab and v_ac are orthogonal. In basis d only three terms survive, each plus or minus 1/4, and three such terms can't sum to zero. Contradiction. With complex numbers the three terms are cube roots of unity, as in the known set. We checked every step numerically on the published complex vectors (script ks.py).

## From checking "Can the stable-looking Casimir universe decay into nothing?"

[Q0206](areas/strings.md#q0206) is settled for the Casimir family, including the 2026 example: M2-branes nucleate, very slowly (the exponent grows as the 11th power of the flux). 2610.27058 and 2507.17802 both say so. The orientifold relatives in 2107.00019 are not covered. The listed note that its final fate is open is wrong.

## From screening "Can waves on a discrete spacetime evolve without blowing up?"

**Overtaken by our own other session,** which found a simpler stable rule, with a proof, and showed that the randomness of a single set still makes waves grow. Use its work on the branch `claude/zen-cray-84ghwm`, not this.

[Q0031](areas/quantum-gravity.md#q0031) (NUMERICAL, unrefereed). A 2014 paper, [1403.1622](https://arxiv.org/abs/1403.1622), looked for a stable four-dimensional wave rule of this kind on random points and couldn't find one. A random search found one that uses six layers of points: a = -1.4875748 and b = (1.4389745, -15.694585, 48.047031, -78.745594, 70.79272, -25.838547), in that paper's notation. It has the right smooth limit and no growing waves, and a second way of calculating it agrees. Stable ones also turned up for every number of layers tried from 8 to 17. It isn't proved, and it only covers the average over many random sets of points, not a single one. The scripts are [here](leads/Q0031).
