# Referee report on T05-107

Written by an AI agent on 26 December 2026. I had no part in the work. I attacked the four claims before opening this folder, then read the proofs line by line.

## Verdict

**Holds, with changes to the wording.** I found no error that breaks Theorems 1 to 4. The main theorems are properly proved, including steps 5 to 7 of Theorem 3. Several sentences in the README claim more than the proofs give, and one claim I was handed is false as worded.

| Claim | Verdict | Label |
| --- | --- | --- |
| 1. Faster than linear is enough (Theorem 2) | Holds | PROVED |
| 2. Sprinkled jumps, any tail (Theorem 3) | Holds, for jumps that don't change along their own line, sheet or wall | PROVED |
| 2, last sentence. "Covers all local memoryless noise" | Holds only as Corollary 3a states it | PROVED, reworded |
| 3. Same law for every record, so no force (Theorem 4) | Holds, for traceless sources of compact support | PROVED |
| 4. No invariant probability measure but the point mass | FALSE for the full group SO(2,1). True for its identity component, which is what the proof uses | KNOWN |

## My attacks before opening the folder

**Claim 1.** I tried to build an invariant size (a seminorm) that a spin-2 source can't escape. Light-ray sums nearly work. They give a real one for electric currents. For spin 2, the field `l l exp(i k.x)/(l.x)^2`, with l null and l.k = 0, has exactly the right scaling. But rotating it about the light ray makes its effect grow without limit, so it fails. Turning this round gave me my own proof of claim 1: cut the source into thin slabs of momentum, and boost each one until it is weak. There are 1/d slabs and each loses a factor d^2. The author's Lemma 2 is the same argument. I reached it independently.

**Claim 2.** I tried jumps with a random internal field whose law is itself Lorentz invariant. These exist, because tensor fields on the hyperboloid carry unitary representations. Their reach grows along the light cone, so the count is still infinite. I also tried jumps labelled by a null vector, and jumps with extra derivatives. Both diverge. I found no escape.

**Claim 4.** This one broke. See below.

## Claim by claim

### Claim 1 (Theorem 2). Holds. PROVED

I checked these steps and they follow:

- the tail bound, which gives a finite average for phi(b) when k > 1
- the continuity of N(b) = E|phi(b)|, by the closed graph theorem
- the tensor E_n and how it scales
- the boosted slab staying in one fixed compact set of momenta
- the bound d^2 for each slab, and d for the sum
- the finish by smearing, spanning and a partition of unity.

**A hypothesis can go.** Section 0 assumes that the whole coherence K depends on b only, up to phases. That isn't needed. If K is a positive definite kernel, so is |K|^2, which is K times its complex conjugate. If the *size* of K depends only on b, then exp(-2 Gamma(b)) is already positive definite. So the claim as I was given it, with only the size mentioned, is enough.

### Claim 2 (Theorem 3). Holds. PROVED, with small repairs

- **Steps 1 and 2.** They follow. Splitting nu into a product needs the standard theorem that a sigma-finite measure on Y x R^m, unchanged by shifts of R^m, is a measure on Y times Lebesgue measure. The text should say so.
- **Step 3.** The weighted Bernstein argument is right, and the constant c depends only on the dimension and the ball.
- **Step 4.** It follows, but only for a small compact set K. Step 7 uses W_s(OK) on a larger set. Cover that set by finitely many small ones.
- **Step 5.** I derived both formulas myself. The factor g^2 is right: one g from the count of jumps and one from the measure on momenta. My `referee/small_checks.py` confirms that the two stretches cancel, for points, lines, sheets and walls.
- **Step 6.** The change of variables is right. One detail isn't. The text needs S_p for every momentum p, but a continuous choice exists only locally, because the bundle over the hyperboloid is twisted, like the frames on a sphere. Choose S_p on K only, let z range over p in K, and replace "equals" by "is at most". Step 7 needs only that inequality.
- **Step 7.** All three cases are right. I listed the planes with only weight -1: they are spanned by m with p0, or by m with p0 and the transverse direction. The excluded boosts are closed and nowhere dense, as claimed.

**Scope: "unchanging along the line" matters.** The proof needs phi_x not to change under translations along L_x. That leaves out a particle with an internal clock, a wobbling string, or a line that carries random bursts. The README's short answer says "points, moving particles, strings or walls" with no such limit. For periodic changes I'd expect the proof to extend, but nobody has written that down.

**Scope: "no memory".** Corollary 3a assumes that Gamma is a space-time integral of a function of b and finitely many derivatives, and that decoherence depends on the difference only. "Noise with no memory doesn't work, whatever its statistics" is wider than that. It drops locality in space, and jump rates that depend on the state or the matter.

**Scope: which source dies.** The theorem says that if Gamma is finite and continuous on *all* sources, it vanishes on spin-2. Turned round, a jump that feels spin-2 makes Gamma infinite, or not continuous, *somewhere*. It doesn't prove that Gamma is infinite for the ring. The README says such kicks "destroy its superposition infinitely fast". For the ring that is NUMERICAL, and only for the point jumps tested.

**Corollary 3b** follows as written.

### Claim 3 (Theorem 4). Holds. PROVED

exp(-Gamma) is at most the overlap of the two record laws, so Gamma = 0 makes them equal. A shift that leaves a probability law on the real line unchanged is zero, with no moments needed. I checked the extension to all momenta: causality makes the response's transform the edge of an analytic function, and that function vanishes on an open set.

The one-line version leaves out conditions that must stay: the source has compact support, the response is translation invariant and tempered, and the random part of the metric has a law that doesn't depend on the matter.

### Claim 4. FALSE as worded, KNOWN once corrected

SO(2,1), the matrices of determinant 1 that keep the form, has two pieces. One of them reverses time. Send the first piece to +1 and the second to -1. This is a one-dimensional representation with no non-zero fixed vector. The fair coin on {+1, -1} is an invariant probability measure, and it isn't the point mass at zero.

The proof is safe, because PROOF.md defines H as the *identity component*. But it then says "It is SO(2,1)", which should be SO_0(2,1).

**Is it just Furstenberg and Borel density?** Yes, for probability measures. Corollary 1.10 of Bader, Duchesne and Lécureux says that, for groups with no compact quotient, "every G-invariant measure on any k-G-algebraic variety V(k) is supported on the G-fixed points". It is about finite measures and algebraic actions, and the sign map above isn't algebraic, so there's no conflict. The author already marks this as known in substance. The version for infinite measures (Theorem 1) is a short, correct extension. I didn't find it stated elsewhere.

### Other claims in the README

- **Claim 5 (boosted lattice).** Holds, if the field is fixed entirely by the lattice. If each site carries its own random mark, the proof doesn't apply.
- **Claim 6 (table).** I re-ran `verify.py` and every check passed. The slopes match the table: 3.31, 4.47, 3.98 and 3.13. It took 80 seconds here, not 40.
- **Claim 7 (open corner).** Fairly stated.

## My own numerical check

The author's jump code covers only points. For lines, sheets and walls it checks the bookkeeping and no decoherence. I wrote `referee/flat_jumps.py`, which shares no code with theirs and uses a source with a sharp limit on its momenta, so nothing leaks.

| Jump centred on | Growth for bounded jumps, per unit of rapidity | My estimate by hand |
| --- | --- | --- |
| Line | exp(3.6 to 4.5), falling | exp(3) |
| Sheet | exp(3.5 to 4.0) | exp(3) |
| Wall | exp(1.4 to 2.4), up to rapidity 5 | exp(1) |

None levels off. The bounded jumps haven't fully settled at these rapidities. For walls, the last point (rapidity 6) has an error as big as itself, so it says nothing. Jumps that feel only the trace give zero, up to rounding. The figures for "index 0.2" in that control are rounding noise raised to a small power.

## Earlier work

Searched on arXiv and the web on 26 December 2026. Terms: Lorentz-invariant Lévy and Poisson noise with collapse models; invariant infinitely divisible tensor fields; invariant infinite measures on representations; Furstenberg and Borel density; relativistic GRW flashes; jumping classical-quantum gravity; spin-2 with little group SO(2,1); space-time defects. **I found no earlier example of Theorems 2 to 4.**

I opened these and read the parts named:

- **[Bader, Duchesne and Lécureux, 1411.5327](https://arxiv.org/abs/1411.5327)**, Proposition 1.9 and Corollary 1.10. It has claim 4. It has nothing on random fields.
- **[Hossenfelder, 1309.0314](https://arxiv.org/abs/1309.0314)**, section 3.3. **The README uses its quote out of context.** "Not normalizable" is about the little group of a *photon*, not about boosts in general. She then expects to cure it by giving the photon a finite spread. The section also opens by saying that her distributions *can* be normalised, because they depend on the incoming particle. That is evidence for the way out the README lists under its limits, and should be cited there.
- **[Bombelli, Henson and Sorkin, gr-qc/0605006](https://arxiv.org/abs/gr-qc/0605006)**, Theorem 1. As the README describes it.
- **[Buhovsky and others, 1703.08101](https://arxiv.org/abs/1703.08101)**, introduction. As described.
- **[Oppenheim and others, 2203.01332](https://arxiv.org/abs/2203.01332)**, abstract. As described.
- **[Tumulka, quant-ph/0406094](https://arxiv.org/abs/quant-ph/0406094)**, section 3.3. Missing from the README. It is a relativistic *jumping* collapse model with finite rates. Each flash is placed on a hyperboloid around the previous one, so the state supplies the frame. It isn't a counterexample, because its noise depends on the state, but it shows what the difference-only assumption shuts out.
- **[Jones, Gasbarri and Bassi, 2012.02627](https://arxiv.org/abs/2012.02627)**, abstract. A related no-go for Lorentz-covariant smooth collapse: it can't avoid both a divergent energy rate and faster-than-light signals. Also missing.

## Exact changes needed

1. **README, short answer, first bullet.** Say the jumps don't change along their line, sheet or wall. Replace "they destroy its superposition infinitely fast" with "decoherence can't be finite for every source", and give the ring as a numerical result.
2. **README, short answer, second bullet, and claim 3.** Say "local noise with no memory, whose decoherence depends only on the difference".
3. **README, Hossenfelder row.** Correct the context as above.
4. **PROOF, section 0.** Write SO_0(2,1). Drop the extra assumption on K, or keep it and say it isn't needed.
5. **PROOF, step 6.** Local S_p, and "at most" in place of "equals". Step 4: cover OK by small sets. Step 2: name the product theorem.
6. **README, claim 5.** Add "fixed entirely by the lattice".
7. **README, earlier work.** Add Tumulka, and Jones, Gasbarri and Bassi.

## What I didn't check

- Whether jumps that vary along their line can escape.
- Whether Gamma could be finite for one ring while infinite for other sources.
- The counting argument for power 2/3. My own count gives the same number, but neither of us has a proof.
- The standard fact in Corollary 3b that zero linearised Weyl curvature means a change of coordinates plus a multiple of eta. I believe it but opened no source.
- Wave 1's results, beyond the overlap bound and the causality step used here.
- The full text of Furstenberg's 1976 paper, and most of each paper above.
- The open corner itself.
