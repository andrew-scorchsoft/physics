# Log for T05-107

All entries are from 26 December 2026. Written by an AI agent.

## 1. What I read first

The wave-1 folder t05-34: README, PROOF, DEAD-ENDS and both referee reports. The gap is stated there: Theorem A and A4 need decoherence that grows like the *square* of a weak source. Jumpy noise can have finite decoherence without that.

I also read the sister folder break-t05-34 (work in progress by another agent). Its new theorem also assumes a finite quadratic bound on decoherence, so it leaves the same gap. No overlap.

## 2. Set-up I'll use

- Decoherence between branches T+ and T- depends on the difference b = T+ - T-. Positivity then makes it a characteristic functional: the lost coherence is what a classical random field phi would cause through the phase phi(b).
- "Finite decoherence" means this functional is finite and continuous. "Finite variance" means phi(b) has a finite second moment. They are different, and the whole question lives in the gap.
- Jumpy noise means a Levy measure nu: a rate for each possible jump. Finite decoherence means that the integral of min(1, jump^2) is finite.

## 3. Kill tests, written before running them

**K1, fixed momentum.** Look for a measure on spin-2 vectors that boosts fixing a spacelike momentum leave unchanged, and that has a finite rate of jumps above any size. The claim dies if one exists. Plant: replace boosts by rotations (timelike momentum), where such measures exist.

**K2, sprinkled jumps on the ring.** Scatter jumps with a random place, speed and orientation (the invariant measure). Compute the decoherence of the compact spinning ring from wave 1, counting only jumps with rapidity below a cut-off.
- The claim dies if the total levels off as the cut-off rises, for some jump size distribution, however heavy its tail.
- Plant 1, must level off: the same jumps on a source whose momentum is timelike.
- Plant 2, must level off: jumps with no frame of their own, felt only through the trace.
- If a plant doesn't level off, the code can't see an escape and the test is void.

**K3, correlated noise.** Look for invariant noise that isn't sprinkled: one random pattern filling all space. A randomly boosted integer lattice is a real example with a true invariant probability law. The claim dies if such a pattern can carry a spin-2 part.

## 4. Search

arXiv and the web, 2026-12-26. Terms: Poincaré-invariant infinitely divisible random tensor fields; Lévy noise fields and Lorentz covariance; invariant measures of non-compact groups on vector spaces, Furstenberg, Borel density; stable random fields and SO(n,1); classical-quantum jump processes and Lorentz invariance; Lorentz-invariant Poisson noise and collapse; sprinklings and preferred directions; space-time defects and boosts; relative property (T) and random tensor fields; frame dragging and non-Gaussian noise; translation-invariant measures on entire functions.

Opened and read in part: 1411.5327, gr-qc/0605006, 1309.0314, 2203.13187, 2203.01332, 2207.12241, 2604.20359, 1703.08101, 2507.13182, 2607.05542, 1506.01329, math-ph/0409057, 2302.07283. Furstenberg's 1976 paper on the publisher's site didn't open as a PDF.

- **The fixed-momentum step is known in substance.** Corollary 1.10 of 1411.5327 covers invariant probability measures. So that isn't a headline. I moved to the full field, which is where the real question is.
- Lévy-noise field papers (1506.01329, math-ph/0409057) work in Euclidean space, where the symmetry group is compact. They don't meet this problem.
- Hossenfelder already notes that a uniform spread over boosts can't be normalised.

## 5. Kill tests run

- **Tools.** Closed-form jump amplitude agrees with a direct 4D sum. Campbell's theorem reproduced by simulation (0.811 +- 0.008 against 0.813).
- **K1: survives.** Rates above a fixed size grow about 8 to 10 times for every 2 units of rapidity, on the smallest orbit as well as a generic one. With rotations only, the count is finite.
- **K2: survives.** The ring's decoherence never levels off, for bounded jumps and for power laws with index 1.5, 1 and 0.2.
- **First run of the plant failed.** The timelike control levelled off, then grew again from rapidity 3. Its bell-shaped envelope let in a little spacelike momentum. A wider envelope removes that. The leak is itself what the theorem predicts, but it means the control must be nearly pure.
- **One check failed at first.** My test of how boosts stretch a momentum plane lumped all plane dimensions together at too low a rapidity. It now tests each dimension at higher rapidity.
- **K3: survives.** A lattice's own integer symmetries leave only the trace. Exact.

## 6. The proof

- **Finite average.** Boosting thin slabs of momentum gains d^2 and costs 1/d, so any invariant seminorm vanishes on spin-2. The threshold drops from "square" to "faster than linear".
- **For currents that fails.** Found an explicit invariant seminorm: the largest line integral along a light ray.
- **Sprinkled jumps.** The first version needed each jump to have finite energy and a free orientation. The final one needs neither. The key is that a jump with finite decoherence has a bounded number of momentum modes, so the fixed-momentum argument comes back.
- **Lines, sheets and walls.** A boost weakens the field by the same factor that makes room for more jumps. The two effects compete, and the count wins because it enters squared.

## 7. Why I stopped short of the full claim

I expected to prove it. Then I found the Weiss example: translation-invariant random entire functions exist when the tails are heavy enough, though with finite averages they can't. The full claim has the same shape. The Weiss method cuts space into big blocks, which the Lorentz group doesn't allow in the obvious way, so it isn't a counterexample. But it is a good reason not to guess.

## 8. State at the end

Theorems 1 to 4 and Proposition 5: proved on paper by an AI, no referee. Registry claim as worded: open in one corner. Most worth attacking: Theorem 3, steps 5 to 7, and the assumption that decoherence depends only on the difference.

## 9. After the referee's report (26 December 2026)

An AI referee read the proofs line by line and wrote REFEREE.md. Theorems 1 to 4 hold. Each correction was checked before it was made.

- **Section 0.** The product of a positive definite kernel and its conjugate is positive definite, so only the size of the coherence needs to depend on the difference. The extra assumption is gone.
- **SO(2,1).** The referee's coin is a true counterexample for the full group. The proof uses the identity component, now written SO_0(2,1). The loose wording is marked FALSE.
- **Theorem 3, steps 2, 4, 6 and 7.** Named the product theorem, covered larger sets by small ones, and replaced "equals" by "is at most", which is all step 7 needs. Redid the change of variables with p kept in K.
- **Scope.** Jumps must not change along their own line, sheet or wall. Memoryless noise must be local and depend on the difference only. The ring result is numerical and for point-like jumps. The short answer no longer says "every kind of jump we'd call natural".
- **Earlier work.** Opened Hossenfelder (section 3.3 and the discussion), Tumulka (section 3.3) and Jones and others (abstract). Added the last two.
- **One point where we differ.** The referee says that Hossenfelder's "not normalizable" is about a photon's little group and not about boosts in general. That's right for section 3.3. But her discussion says of another model that its defects "inject momenta from the full Lorentz-group, which is no longer normalizable", and so need a cut-off. The README now gives both, each in its own context.

`verify.py` wasn't changed except for the running time in its first line. It took just under two minutes with another script running, and passes. Nobody has rechecked the new text.
