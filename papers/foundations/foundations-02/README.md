# Independent settings cost at least half

Andrew Lee Ward · 26 December 2026 · AI-assisted working paper for external review

[Foundations 02 (PDF)](independent-settings-cost-at-least-half.pdf)

[Foundations 01](../foundations-01) counted how many bits hidden variables must know about the measurement settings to fake entanglement. Its strongest result needed the two sides' settings to be correlated with each other. Careful Bell tests choose them independently. What changes?

1. **Independent settings can demand at most half the entanglement.** That holds for every state and every test.
2. **They can demand at least a sixth.** A magic square over larger number systems gets there. When its size is a multiple of 4 pairs, it can't get past a quarter.
3. **The correlated version looks playable now.** In a simulation with one 98-qubit computer's published error rates, 20 pairs win about half the runs, and separate classical players win at most 1 in 150. We [registered that prediction](../../../PREDICTIONS.md) before looking for any run.

**What isn't ours.** Perfect games with independent settings were known, and so were ones that classical players win exponentially rarely. The Clifford game is a variant of [Leon Bankston's](https://arxiv.org/abs/2212.09933). We found no earlier example of the half limit, or of this version of the magic square.

**No specialist has checked this.** AI wrote it and AI refereed it.

## Limits to know about

- Nobody knows where between a sixth and a half the true limit lies.
- The predicted range of 45% to 65% is widened by hand and isn't an error bar. Waiting errors could push the result well outside it.
- Ordinary magic squares do better than our game at 40 pairs, and allow independent settings.
- Both halves would sit on one machine, so a run couldn't rule out one half influencing the other.

## Check it

You need Python 3 with NumPy, SciPy and Stim, a C++ compiler, and LaTeX for the PDF.

```bash
cd ../../../explorations/price-of-conspiracy
python scripts/half_cap.py       # both local models behind Theorem 1
python scripts/field_square.py   # the game of Theorem 2
python scripts/ceiling.py        # the classical strategy of Theorem 3
python scripts/hardware.py 0.0025 0 0.00048 1000 "model B"
g++ -O3 -march=native -fopenmp scripts/six_pairs.cpp -o six_pairs && ./six_pairs 47   # a few minutes
```

| Folder or file | What it holds |
| --- | --- |
| `independent-settings.tex`, `*.pdf` | The paper |
| [reviews/cold-read.md](reviews/cold-read.md) | What the last AI reviewer found in the draft, then called "Free choice costs half" |
| [REFEREE-3.md](../../../explorations/price-of-conspiracy/REFEREE-3.md) | The referee's report on the proofs |

## What to try to break

1. **Theorem 1.** Find a test with independent settings that beats half the entanglement.
2. **Theorem 2.** Find a classical strategy that beats the bound. Sizes 16 and 32 can be searched by computer.
3. **The step from chances to bits**, before Theorem 3. It was added last.
