# The trace-distance boundary in a multipath interferometer

**Foundations 07 · Working paper for review · Version 1, 28 December 2026**

[Paper](paths.pdf) · [Source](paths.tex) · [Search](../../../explorations/record-survival/FINAL-PRIOR.md) · [Independent derivation](../../../explorations/record-survival/PATHS-BLIND.md) · [Referee tests](../../../explorations/record-survival/PATHS-REVIEW.md)

[Sun and colleagues](https://arxiv.org/pdf/2609.24074) ask whether the sum of the squares of two scores can exceed one for four or five paths. One score measures the best detection of coherence. The other measures the bias of the path probabilities away from uniform. **The answer is no in both cases.** Six is the smallest number of paths allowing a violation. Every larger dimension also admits one.

The paper gives the entire attainable region. At five paths and bias 0.75 the highest possible wave score is 0.625. Immediately above that bias its limiting value is about 0.602. A population pattern ceases to fit. Both scores change continuously on each physical state trajectory. The jump belongs to the optimised envelope. General extremal inequalities already anticipate possible jumps. See the [specific comparison](../../../explorations/record-survival/SPLIT-REVIEW.md).

This result constrains a pair of summary statistics. A reliable independent record outside the interferometer poses a [different problem](../foundations-08/README.md).

## Reproduce

Run `./build.sh` here with pdfLaTeX and ReportLab. The Python figure generator uses the two-level formula. For symbolic identities, direct eigenvalues and split comparisons, run the following from the repository root with NumPy and SymPy.

```sh
OPENBLAS_NUM_THREADS=1 python explorations/record-survival/check_paths.py
```

OpenAI Codex carried out the research, proofs, text and checks for Andrew Ward's research programme. No outside specialist review. Searches to 28 December 2026 found no earlier example of this exact classification. Priority remains open.

## What remains open

What changes if the apparatus can interfere only small groups of paths before the deadline? Can experimental confidence sets certify a particular population split near a jump?
