# Q0070 screen: does the Page geometry have exactly one unstable direction?

**Verdict: DROP. Somebody else has already done it.** Screened 26 December 2026. This page is a search and a small check, not a result of ours.

## What was asked

[arXiv:2504.00900](https://arxiv.org/abs/2504.00900) (Shi and Turiaci, section 4.4.5) says "it is reasonable to conjecture that the Page geometry has a single negative mode". It asks for an analytic or numerical demonstration.

The object is the number N of negative eigenvalues of L = Δ_L − 2Λ on transverse-traceless tensors, counted over every symmetry sector, on Page's Einstein metric on CP²#C̄P². Their phase rule is Z = (−i)^(N−1)|Z|. So N = 1 makes the contribution real and positive.

## Who has answered it

| Source | What it has | Status |
| --- | --- | --- |
| [arXiv:2412.19879](https://arxiv.org/abs/2412.19879), section 3 | One negative mode, but only in the SU(2)×U(1)-symmetric sector. Value −1.98928Λ | NUMERICAL. We get a different value (below), but the same count in that sector |
| [arXiv:2310.10109](https://arxiv.org/abs/2310.10109) | At least one negative mode on every conformally Kähler, non-Kähler Einstein metric, including Page and Chen-LeBrun-Weber | PROVED lower bound |
| [Liu, Zenodo 23598158](https://zenodo.org/records/23598158) | N = 1 for Page, with angle-dependent deformations up to torus charge 3. Also N = 2 for Chen-LeBrun-Weber and 3 for the dP3 metric. Δ_L = 0.37010Λ, so L = −1.6299Λ | NUMERICAL. Uploaded 23 October 2026. Says the upper bound is still unproved |
| [certified-page-instanton](https://github.com/Hashirama1337s/certified-page-instanton) ([Zenodo](https://doi.org/10.5281/zenodo.24638248), posted 28 November 2026) | N = 1 in all sectors. A closed-form bound covers left spin 4 and above, and interval arithmetic covers the rest. The mode is −1.62990Λ | A computer-assisted proof, made with AI help. No outside referee |

The arXiv papers citing 2504.00900 don't mention the last two, which are on Zenodo and GitHub. That may be why the list has this as open.

We read the certified proof's argument (its sections 2 to 4.2) but did **not** audit or run its code. We found no gap in the logic:

1. Split by left SU(2) spin and U(1) charge.
2. Bound every trace-free deformation from below, which covers the transverse ones too.
3. Only the fully symmetric sector has negative modes, and it has two.
4. One of the two is a change of coordinates. The Lichnerowicz-Obata bound says any such mode lies above −2Λ/3, and an explicit trial function shows one exists below zero.

## Our own check

NUMERICAL, not a proof. We wrote [separate code](page.py) from the published metric: curvature from the frame's structure constants, all nine trace-free components, and cubic finite elements in the polar angle. The metric satisfies Ric = Λg to 10⁻¹⁵ in it.

Lowest eigenvalues of L on **all trace-free** tensors, in units of Λ (each occurs 2j+1 times). They are the same to about 10⁻⁵ at 12 and 24 elements.

| Left spin j | Lowest eigenvalues |
| --- | --- |
| 0 | **−1.62990**, −0.11700, 3.579 |
| 1/2 | 0.458 |
| 1 | 0.201 |
| 3/2 | 2.877 |
| 2 | 3.591 |
| 5/2 | 7.048 |
| 3 | 9.261 |

- The −0.11700 mode is pure gauge: it equals λ₁ − 2Λ, with λ₁ = 1.88300Λ the first scalar eigenvalue Liu reports.
- For j from 3/2 to 8 the smallest eigenvalue of the potential term at the 201 points we sampled is positive (2.164 at j = 3/2) and grows with j. The certified proof gives 2.1637 there.
- So we agree with N = 1 and with −1.6299Λ, and **not** with the −1.98928Λ in 2412.19879. The repository traces that to two slips in the printed equation. We didn't check that, so all we can say is that three separate calculations give −1.6299Λ.

## What is left, and is it worth doing?

- **An outside referee for the certified proof.** Useful to its authors, but it wouldn't change what anyone does.
- **An upper bound for the Chen-LeBrun-Weber metric.** Its two negative modes are proved as a lower bound and computed as the count. There is no formula for the metric, so this is a hard two-dimensional computer-assisted proof.
- **Higher-dimensional versions of the Page metric**, which Shi and Turiaci also ask about. We found no count. It is a finite set of ordinary differential equations and would fit our machine. But it fixes the phase of a subleading contribution in a theory nobody observes. We'd rate it 1 out of 5.

Even the original question had modest stakes. It sets one sign for a saddle weighted by exp(0.637 S_dS), against exp(S_dS) for the sphere.

## Corrections for the open-problems list

- Q0070 should be marked as answered: numerically by Liu, and by an unrefereed computer-assisted proof.
- Don't use −1.98928Λ as a check value. Use −1.62990Λ.

## What we searched

On 26 December 2026: INSPIRE citations of 2504.00900 (37) and 2412.19879 (3), and web searches for the Page metric with stability, index, negative modes and Lichnerowicz. We opened 2504.00900, 2412.19879, Liu's main text and the certified proof, and searched the text of 2310.10109, [2610.10425](https://arxiv.org/abs/2610.10425) and [2505.11330](https://arxiv.org/abs/2505.11330). We did not open Young's 1983 paper.
