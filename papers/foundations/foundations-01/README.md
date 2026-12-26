# The price of a conspiracy

Andrew Lee Ward · 26 December 2026 · AI-assisted working paper for external review

[Foundations 01 (PDF)](the-price-of-a-conspiracy.pdf)

Quantum entanglement can't be explained by hidden instructions carried by each particle, unless those instructions somehow know which measurements will be made. You can't rule that out, but you can count what it takes. How many bits about the settings must the instructions hold?

1. **For many copies of a pure state, the price per copy is exactly the entanglement entropy.** For a single pair it can be as low as 0.046 bits in the usual test. Measure many pairs together and the discount disappears.
2. **A simple test already makes the price large.** The test uses only Clifford circuits, which quantum computers handle well. One perfect run with 60 entangled pairs has a classical chance below 6.6 in a billion, worth 27 bits. Sixty ideal CHSH tests are worth 2.8.

**What isn't ours.** Grudka and others proved that price equals evidence. Horodecki and Murta proved the ceiling. [Leon Bankston](https://arxiv.org/abs/2212.09933) published the Clifford game in 2022, proved that classical players win it exponentially rarely, and asked for a better bound. We supply one. We found no earlier example of that bound, or of the limit in point 1.

**No specialist has checked this.** AI wrote it and AI refereed it.

## Limits to know about

- Both tests need the two sides' settings to be correlated with each other. For independent settings the limit is lower: [Foundations 02](../foundations-02) puts it between a sixth and a half of the entanglement, which answers this paper's open question 3 with a no.
- Point 1 needs joint measurements on thousands of pairs before our bounds say anything.
- Point 2 allows for bad pairs, but not for faults inside the measuring circuits. Foundations 02 simulates those.
- It doesn't say whether conspiracies are real. Ordinary quantum mechanics explains every result here and needs no bits at all.

## Check it

You need Python 3 with NumPy, SciPy and Matplotlib, and LaTeX for the PDF.

```bash
python ../../../explorations/price-of-conspiracy/scripts/spectral.py   # Lemma 6 by brute force, and the numbers for the Clifford test
python ../../../explorations/price-of-conspiracy/scripts/clifford.py   # Lemma 4 by brute force, up to three qubits
python ../../../explorations/price-of-conspiracy/scripts/verify.py     # Theorems 1, 10 and Lemma 11
./build.sh                                                             # the figure and the PDF
```

| Folder or file | What it holds |
| --- | --- |
| `conspiracy.tex`, `*.pdf` | The paper and its figure |
| `reviews/` | What the last two AI reviewers found, with their code. The first read an earlier draft, with a weaker bound |
| [explorations/price-of-conspiracy](../../../explorations/price-of-conspiracy) | Full proofs, code, literature search, earlier referees and failed attempts |

## What to try to break

1. **Lemma 4.** The Clifford result rests on it. Pick one state from every stabiliser basis, more consistently than it allows, and the result falls.
2. **Lemma 6.** It's the newest step.
3. **Theorem 10.** The many-copy limit rests on it, and it can't be tested by computer at the sizes where it has content.
