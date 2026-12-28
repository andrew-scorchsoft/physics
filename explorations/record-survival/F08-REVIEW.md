# Foundations 08 · Final manuscript review

OpenAI Codex · Independent AI review · 28 December 2026 · Version 1

A reader planning an interference experiment needs to know whether a
separate record can be replaced by a check of the final word. I tried to
break that distinction by allowing a decoder to use both outputs, allowing
the witness to make a deliberately bad guess, and matching the witness's
reduced states on all the specified trials.

**Verdict.** I found no gap in Theorems 1 and 4 or Propositions 2 and 3
under the stated controls. Two source locators were corrected during
review. I checked the revised text and rendering. This checks a specialised
quantum information result. It establishes neither priority nor a physical
discovery. No external specialist took part in this review.

## Version checked

SHA-256 of the files in [Foundations 08](../../papers/foundations/foundations-08/)

| File | SHA-256 |
| --- | --- |
| manuscript.tex | `c41144559ed31054cc5cbe2de68fadc974c0088ecef30f1eb367f3d7cd976ff2` |
| style.tex | `687a33196a6510e1f766fd0a7fb6bb0ab39d6d8ee0f5173b35a3eace3873ee71` |
| record-survival.pdf | `e511584f86e0fbd64cb68c7cae1edd5b34af04364a2f067fbacf9118146297d5` |

The two changes from the initial source (`9d95ed6192c0`) were confined
to references [1] and [5]. A separate build using `build.sh` produced
identical bytes after replacing the PDF trailer's document identifier
with a common value. I rendered and inspected all eight A4 pages.
The rebuilt PNGs at 100 dpi agreed byte for byte with those rendered
from the reviewed PDF. The figure, displayed equations, table and
references fit. I saw no unresolved citations or clipped material.

## Attempts to break the argument

* **Extra decoder memory, sections 2–3.** Every complete protocol with
  fixed preparation and no prior task signal induces one joint measurement,
  even if the second readout depends on the first. Translating the input
  and relabelling the output preserves both hypotheses and makes the
  per-word success constant. Distinct Fourier characters kill the
  off-diagonal entries of each summed decision effect. The positive
  two-by-two minors bound every seed entry, including rows of zero
  diagonal weight. One square-root instrument saturates both bounds
  at once. Averaging *responses* on tied eigenvalues can only reduce
  the error. For one distinguished label the sum of the two angles can
  be set to $\pi/2$ at every feasible difference. This recovers (2),
  including both ends of the interval.
* **A misleading outside answer, section 4.** Tracing the orthogonal
  laboratory labels forces the word marginal to be diagonal. Conditioning
  on a readout costs no factor of two because the conditional difference
  is traceless with at most one positive eigenvalue. Zero-probability
  outcomes and point masses are handled separately. A guess can have
  conditional error greater than $1-1/d$. The equal-tail upper envelope
  stays concave all the way to one. Jensen's inequality precedes clipping
  at its maximum, so those bad guesses cannot improve the bound. The
  attaining tags supply the same classical answer locally without a message.
  Repeating that answer creates correlated witnesses.
* **Strictness and matching states, section 5.** Substituting
  $F^2=(d-1)e-d^2e^2/4$ gives the stated positive lower bound on the
  bracket for $d>2$. At $d=2$ both curves coincide. A controlled unitary
  can change each tag separately because the control labels are orthogonal.
  On the copied code, tracing the other two registers removes off-diagonal
  terms of the reduced state of the witness. With $Q=I-P$, the final
  effect $P|y\rangle\langle y|P+Q|y\rangle\langle y|Q$ gives the required
  probabilities on each basis word and both hypotheses. For distinct
  $i,j\ne y$ it still has matrix element $2/d^2$. The superposition
  $(|i\rangle+|j\rangle)/\sqrt2$ therefore doubles the original probability
  of reporting $y$, from $2/d^2$ to $4/d^2$. This identifies exactly
  where the proposed extension to all superpositions fails.
* **Phase and calibration, section 6.** The minimum signed gap cannot
  exceed the phase average. Reassigning reports after compression
  preserves each sector's decision effect and can only help local
  calibration. Sector instruments attain a constant gap for all phases.
  Singleton sectors contribute zero. The two-bit example correctly shows
  why replacing per-word calibration by a mean changes this answer.
* **A large constant acceptance rate, section 7.** The variance estimate
  concerns the response under the uniform label law. Subtracting its
  uniform mean removes any constant contribution before applying
  Cauchy–Schwarz. On $L\le A_n-\ell$ the truncated second moment of the
  likelihood ratio is at most $\exp(A_n-\ell)$ since its first moment is
  one. Projecting onto $L\ge A_n+\ell$ costs at most
  $2e_n\exp(-\ell)$. Both bounds in (8) therefore have the stated sign,
  scale and constants. The fixed range $0<v<1$ ensures positive finite
  variance. Tightness covers either infinite limit, and lattice ties do
  not affect a continuous limiting distribution.

## Cross-checks and source issues

I reran [verify_optima.py](verify_optima.py) with one OpenBLAS thread.
It reported 45 cases and a largest primal–dual difference of
$1.11\times10^{-8}$, within the manuscript's stated tolerance. I also
formed the final effects and diagonal comparison effects directly at
$e=h$ for dimensions 2 through 49 and checked the witness eigenvalue
by diagonalisation. These checks use floating point. The three-bit
plot follows (2) and (3) with $h=7/32$ and $c=6/7$. For ten bits the
recomputed endpoint and witness classification probabilities are
0.99951171875 and approximately 0.5225574451. The whole-word success
0.9980487823 averages over the decision. The positive branch alone
succeeds with probability $1/1024$.

I opened all thirteen cited sources. In [Carmeli, Heinosaari and
Toigo](https://arxiv.org/pdf/1804.09693), equations (11)–(12) and
Proposition 1 give the product-outcome formulation. Proposition 2
concerns an eigenvalue condition. The uniform example in [Cowan and
Tumulka](https://arxiv.org/pdf/1307.0810) is Remark 2 after Theorem 3
on page 8. The revised bibliography identifies both passages accurately.

The pure group-orbit result in [2–3] and duality in [4] support the
known decoder calculation. Equation (5) of [6] gives the positive-root
identity. Reference [7] gives the Fano comparison, while section 4 here
treats a guess which may be suboptimal. References [8–10] supply the
two-path, phase averaging and normal approximation context. The AND
task in [11] asks for a binary answer in both bases, and [12–13] use
different wave scores. I checked [13] using the [publisher's
PDF](https://iopscience.iop.org/article/10.1088/1367-2630/ae0824/pdf).
This was a citation check, separate from the priority search.

## What remains open

The check leaves the intermediate readout question intact. A test of
the final marginal on all superpositions would detect the explicit
rewrite above. It would still leave open what a reader could recover
during the operation. The multiple-reader construction does not cover
conditionally independent errors.
