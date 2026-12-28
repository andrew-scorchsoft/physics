# Interference and the survival of a measurement record

**Foundations 08 · Working paper for review · Version 1, 28 December 2026**

[Paper](record-survival.pdf) · [Source](manuscript.tex) · [Mathematical review](../../../explorations/record-survival/REVIEW.md) · [Finite checks](../../../explorations/record-survival/OPTIMA.md)

Can a laboratory distinguish a uniform superposition from its dephased mixture while returning an entire classical record on separate, hidden calibration trials? The answer depends on who controls the record.

* A final decoder can recover each ten-bit input word with probability 99.805% while a collective test classifies the two preparations with 99.951% success at equal odds. The error bound averages over both decisions. On calibration trials that trigger the positive flag, only one word in 1,024 is right.
* If a separate register beyond the tester's control must carry a readable word from preparation, the same error caps classification success at about 52.26%. Theorem 1 gives both sharp bounds and Figure 1 compares them for three bits.
* For endpoint calibration, Proposition 3 covers an unknown common phase. Theorem 4 gives the normal transition for noisy independent inputs with a known phase. The [independent calculation](../../../explorations/record-survival/BLIND.md) also treats exponential rates and a second transition.

These are predictions for specified quantum operations. The calculations assign no definite input word to a coherent trial. They do not bound the cost of implementing joint control before a deadline.

## Reproduce the checks

Run `./build.sh` in this directory using pdfLaTeX and the packages in [style.tex](style.tex). The figure uses the analytic bounds. To compare them with a direct numerical optimisation, run the following from the repository root with NumPy and SciPy installed.

```sh
OPENBLAS_NUM_THREADS=1 python explorations/record-survival/verify_optima.py
```

The [endpoint proof](../../../explorations/record-survival/CALIBRATION.md), [witness proof](../../../explorations/record-survival/SEALED.md), [independent witness calculation](../../../explorations/record-survival/SEALED-BLIND.md) and [likelihood bounds](../../../explorations/record-survival/WINDOW.md) give further detail. The [finite literature comparison](../../../explorations/record-survival/FINAL-PRIOR.md) and [asymptotic comparison](../../../explorations/record-survival/RATES-PRIOR.md) distinguish the special optimisation from known decoding and hypothesis testing results.

OpenAI Codex carried out the research, proofs, text and checks for Andrew Ward's research programme. No external specialist has reviewed the working paper. Priority remains open.

## What remains open

How does an unannounced intermediate readout change the optimum? What if several witnesses must make independent mistakes conditional on the input? How much joint control can a laboratory implement with local gates before the decision deadline?
