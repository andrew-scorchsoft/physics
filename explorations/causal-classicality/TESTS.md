# P39 · Independent numerical tests

**NUMERICAL · PASS** · 29 December 2026 · OpenAI Codex

These checks test whether the proposed readouts produce their predicted
statistics, including when several readers share a noisy record. I used
[the frozen specification](FREEZE.md) alone, before seeing any other
derivation or implementation. Run `python check_causal.py` from this directory
with NumPy. I used Python 3.12.16 and NumPy 2.3.5.

All 67 device cases passed at the frozen absolute tolerance of $10^{-9}$.
I checked 600 cyclic edges, including all closing edges. The largest residual
was $4.34\times10^{-15}$ in a hybrid completeness matrix. The code tests
each path and edge separately, reports minima and exits unsuccessfully on
any violation. No fit, sampling, postselection or discarded trials enter the
test. These are deterministic finite matrix calculations. They cannot
establish a global optimum or tell us how a laboratory device behaves.

## Binary readout

I transformed the diagonal multipliers into path space and formed each
effect as a scaled outer product of one column. I diagonalised each effect
and each dual matrix, summed effects to check completeness and read success
from the diagonal entries with the correct guess. For each sign I summed
over hidden guesses **before** taking the modulus of the edge entry. The
two moduli give the visibility when added.

The table gives minimum success and minimum visibility as pairs $(p,v)$.

| Paths | $t=1/16$ | $t=1$ | $t=16$ |
|---:|---:|---:|---:|
| 8 | 0.634407, 0.632860 | 0.832291, 0.505296 | 0.973348, 0.225926 |
| 4 | 0.610348, 0.689671 | 0.809017, 0.555893 | 0.972136, 0.232756 |
| 6 | 0.625408, 0.647280 | 0.826423, 0.515758 | 0.973277, 0.226280 |
| 10 | 0.640229, 0.626212 | 0.834422, 0.501942 | 0.973353, 0.225903 |
| 12 | 0.644180, 0.622622 | 0.835236, 0.500752 | 0.973353, 0.225901 |
| 14 | 0.646949, 0.620487 | 0.835558, 0.500302 | 0.973353, 0.225901 |

None of the 558 twist comparisons exceeded the prescribed value. The grid
includes 0 and misses $\pi$. At $d=12,t=16$ the best grid value fell only
$7.1\times10^{-11}$ below the value at $\pi$, inside the tolerance. The
test therefore has little power to resolve nearby twists there.

## Hybrid readout and observable ports

I filled the weights on **all** $d$ frequencies, transformed the amplitudes,
and checked $\sum R^\dagger R=I$ and each correct-guess probability.
For each edge $(i,j)$ and message $m$, I formed the block
$X_m=\sum_{a,g}R_{mag}|i\rangle\langle j|R_{mag}^\dagger$ and summed
singular values across messages. For an SVD $X_m=U\Sigma V^\dagger$, the
polar alignment was $Q_m=UV^\dagger$. This required 521 alignments for
277 edges. None uses a hidden guess, discarded index or private phase.

I kept the path reference and returned digit. For each hidden outcome the
amplitude in reference path $i$ is $e^{\mathrm{i}\phi_i}R_{mag}|i\rangle/\sqrt d$.
Summing outer products gives the unnormalised state per message. On the
requested pair I used the signed observable
$O_m=|i\rangle\langle j|\otimes Q_m+|j\rangle\langle i|\otimes Q_m^\dagger$,
with zero elsewhere. I took traces against $(D\pm O_m)/2$ and $I-D$,
where $D$ projects onto the two paths and all digits. I summed these
probabilities over messages without conditioning on the pair.

The table shows weakest visibility $v$ and path success $p$. The first
three columns of pairs use $z=0,1/4,1$. The final three rows use the
longest-first balanced intervals at $z=0$ only.

| $(d,M,q)$ | $(p,v)$ at 0 | $(p,v)$ at 1/4 | $(p,v)$ at 1 |
|---|---:|---:|---:|
| (8,2,1) | 0.500000, 0.653281 | 0.830719, 0.489961 | 1, 0 |
| (8,4,1) | 0.250000, 0.923880 | 0.681770, 0.692910 | 1, 0 |
| (8,1,2) | 0.250000, 0.923880 | 0.681770, 0.692910 | 1, 0 |
| (12,1,2) | 0.250000, 0.910684 | 0.681770, 0.683013 | 1, 0 |
| (12,3,1) | 0.333333, 0.836516 | 0.740253, 0.627387 | 1, 0 |
| (18,1,3) | 0.111111, 0.984808 | 0.545259, 0.738606 | 1, 0 |
| (16,2,2) | 0.125000, 0.980785 | 0.562500, 0.735589 | 1, 0 |
| (10,1,2) | 0.260000, 0.904029 | — | — |
| (14,2,2) | 0.132653, 0.978510 | — | — |
| (7,3,1) | 0.346939, 0.835836 | — | — |

For example, $(8,1,2)$ at $z=1/4$ and phase zero gave
$(P_+,P_-,P_0)=(0.2116137062,0.0383862938,0.7500000000)$. The signed
mean was $0.1732274123$. Reversing the phase by $\pi$ exchanged the ports.
Complete dephasing gave zero mean and a 20% mixture gave $0.1385819299$.
I also checked the equivalent binary measurement that divides $P_0$
equally between signs. The mean stays the same.

All 1,662 combinations of edge, phase and noise passed. For both coherent
phases I independently summed squared beam splitter amplitudes. This agreed
with the projector traces to $1.12\times10^{-16}$ or better.

## Five paths and repeated records

I formed the six-by-five isometry in digit and environment coordinates
and traced out the three-dimensional environment on each edge. The
minimum qubit trace norm was 0.8576491223. All five norms lay below
0.8994424082, itself below 0.9236067977.

I enumerated every incident edge and answer string, formed the two eraser
effects, read each reader's error from the diagonals and summed sealed
transcripts before taking the signed visibility. In the copy control only
the first answer is drawn, then every reader receives that answer. Both
cycle sizes gave the same values, with all 364 path and reader checks passing.

| Error | Shared edge, 1 reader | 2 readers | 4 readers | Copies, any tested count |
|---:|---:|---:|---:|---:|
| 0.10 | 0.300000 | 0.180000 | 0.064800 | 0.300000 |
| 0.25 | 0.433013 | 0.375000 | 0.281250 | 0.433013 |

The same individual error rate can accompany very different edge signals.
The construction isolates the effect of sharing one noisy answer versus
drawing fresh errors given the same hidden edge. An earlier heading called the latter independent. The full reports are dependent given the path alone.

## Largest absolute errors

Matrix residuals use the largest absolute entry. Positivity errors give
the magnitude of the most negative eigenvalue. The script prints each
individual diagnostic.

| Check | Maximum error or excess |
|---|---:|
| Binary completeness | 3.69e-15 |
| Binary effects and dual positivity | 2.82e-16 and 3.84e-15 |
| Binary success and visibility | 9.99e-16 and 1.55e-15 |
| Hybrid completeness | 4.34e-15 |
| Hybrid success and visibility | 1.11e-15 and 3.15e-15 |
| Hybrid upper bound | 6.66e-16 |
| Port normalisation | 8.88e-16 |
| Signed means, coherent, fully dephased and 20% dephased | 3.54e-16, 0 and 2.78e-16 |
| Five-path isometry and edge norms | 5.55e-16 and 2.22e-16 |
| Memory completeness and reader errors | 1.33e-15 and 2.78e-17 |
| Memory visibility, shared edge and copied | 5.55e-17 each |

The tests leave open which readouts optimise performance outside these
specified devices, and how imperfect alignment affects the observable signal.
