# Referee report: no-go and leak

26 December 2026. A fresh AI agent attacked each claim before opening the proofs, then checked them line by line. No specialist has checked it. Scripts are in this folder.

**Nothing meets the bar.** The algebra holds, but several physical readings don't.

| Claim | Verdict | To a specialist |
| --- | --- | --- |
| N1 coin toss | Correct with fixes | Three lines |
| N2 contradiction | Correct and sharp; reading needs a fix | Short exercise |
| N3 finite region | Correct | KNOWN in substance |
| N4 near symmetry | Wrong as worded to me, correct as proved | Standard rank argument |
| L1 averaged leak | Algebra correct, physics needs fixes | Boosting a tensor |
| L2 blur per leg | Correct with fixes, NUMERICAL | Expected for such cutoffs |
| L3 invariant cutoff | Correct for propagators only | Textbook |

## N1
- **False for two.** E and 1 - E fit, and can be perfectly sharp. The report never says "three".
- **"Unrelated to anything measurable" is too strong.** Take E1 = E2 = 1/2. One device can still give (yes, no) or (no, yes), half each: perfectly linked answers. W(AE) describes a joint reading only if A commutes with E.
- **Strongest version.** Draw a line between questions that exclude each other. Every connected group containing an odd loop is forced to E Omega = Omega/2. Five in a ring works, four doesn't. *Proof:* E_i Omega + E_j Omega = Omega on each line.
- **Fix:** "three or more; the answer tells you nothing about any separate system".

## N2
- Evenly spread vectors reach the bound exactly. It needs sharp questions, averages of exactly 1/2, and a minimally disturbing (Lüders) first measurement.
- **"Contradict each other" oversells it.** The first measurement changes the state. Say: "sharp questions can't all be exclusive, and asked in turn some pair both say yes".

## N3
No gap found. It doesn't cover gravity. Theorem 4.5 of [Lledó and Martínez](https://arxiv.org/abs/1809.05151) already gives infinite dimensions, so KNOWN is right.

## N4
- **As worded, D = 1 is a counterexample:** use only numbers. PROOF.md says so.
- **Assumed, and belongs in the claim:** a pure state (otherwise D squared), one observable per observer, evenly spread directions, and overlaps no bigger than r/sinh r.
- **"Only 3h qubits" isn't a fair reading.** The model is one particle on a sky cut into about exp(2h) pixels. The qubits only number the pixels. A field, with a qubit per pixel, needs about exp(2h) qubits. Drop "surprisingly cheap".
- **Theorem 4 needs a dimension limit.** Four null rotations have 4(n-1) parameters, too few for n(n+1)/2 when n is 6 or more. State it for 3+1.

## L1
The factor is (4γ² - 1)/3, the usual boost of an isotropic traceless tensor.

**Which cases average?**
- *Whole worlds in superposition:* they don't. Each branch keeps its own leak. The report's table contradicts its proof.
- *Regions:* only if much bigger than the cutoff length and much smaller than the wavelength, and only to first order in the leak. Second-order scatter needn't shrink with L, so "L drops out, PROVED" is too strong.
- *Regions as small as the cutoff:* **not covered**, the natural case for a blurry network. "Blur doesn't help" is too broad.

**"Any number of loops" isn't justified.** The tensor form needs a self-energy that's smooth at p = 0, and massless loops bring logarithms. With random regions, higher loops also link different loops' frames. Say one loop, or one global frame with massive particles.

**A common factor could hide it.** If every particle, gravity included, had the same b, it would only redefine distance. Collins et al. say why that's unlikely.

**Averaging over all boosts.** No probability does this. Drop the exponentially growing pieces, though, and <sinh²> is exactly -3/4, so the leak vanishes. That's formal: it puts the invariant answer in by hand. The report rightly leaves this open.

**The headline miss uses the wrong limit.** In this model the scalar speeds up and the fermion doesn't (at one loop, cutting off only the fermion). So "light" outruns electrons. The quoted 5×10⁻²¹ is for electrons outrunning light. The [same paper](https://arxiv.org/abs/1306.6095) gives 8×10⁻¹⁷ for our case: a miss of 10¹³. My estimate from 1.4 PeV photons gives about 10¹⁵. The conclusion survives. "10¹⁷" and "4×10⁹" don't.

## L2
- My own loop agrees to within 0.1. Two more cutoff shapes behave alike: at R = 1 the real part rises (from 2, 1.89 and 2.5 to about 2.7) and the imaginary part is negative.
- **"Low-energy particles decay" should be "the model breaks down".** There's nothing to decay into. So the limit of R below 10⁻³⁸ is an artefact: drop it.

## L3
True for a propagator with positive spectral density in 3+1. **"Pick two" is an overclaim:** cancellation between particles, or softer vertices, can also tame loops. The report itself lists supersymmetry.

## Earlier work
Web and arXiv, 26 December 2026. We found no earlier example of N1, N2 or this use of L1's factor. We may have missed one. Closest (relevant parts opened):
- [Liang, Spekkens and Wiseman](https://arxiv.org/abs/1010.1273): Specker's three exclusive boxes, and odd loops. Cite for N1.
- [Basu and Mattingly](https://arxiv.org/abs/astro-ph/0501425): randomly varying symmetry breaking, no loop corrections.
