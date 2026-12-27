# What was already known

Searched on 27 December 2026. This page covers our own search and takes in the corrections from `SEARCH.md`, a separate and wider one (INSPIRE citation lists and full text, arXiv, Zenodo, GitHub and the web).

**We found no earlier example** of positivity from unitarity being combined with the supersymmetry equation to limit the space of vacua. Full-text search is patchy. Both halves are in recent papers, so search again before any write-up.

## The closest papers

| Paper | How we read it | What it has | What it lacks |
|---|---|---|---|
| Aoufia, Castellano, Ibanez, 2506.03253 | opened, sections 3.1 to 3.3 and the conclusion | **The number 1/sqrt(D-2), from the same equations, in D = 10 and 9.** In D = 10 the bound "is respected for all solutions of the Laplace equation", for power-law forms. In D = 9 it has **the circle of exponents** (3.26), the bound (3.27) and Figure 3: "we recover the upper bound". | Positivity, the interior, non-compactness, uniqueness. It assumes a power-law form and that duality survives. |
| Ibanez, 2604.27835 (review) | opened, the section on these equations | Repeats the above, with the circle as eq. (14) and Figure 1. Says the distance conjecture in IIB "may be considered a consequence of the above Laplace equation". Asks why the equations hold at all. | Same. |
| Wang and Yin, 1505.05861 | opened, sections 3.1, 4.2, 5 and 5.4 | **The nine-dimensional equations (5.40) and their solution (5.42).** "We emphasize that (5.42) is entirely a consequence of supersymmetry." All five numbers are matched to string tree level and one loop. | Positivity, cutoff, distances. Missing from our first version. |
| Borbely, Bull. Austral. Math. Soc. 57 (1998) 253 | opened, statement and introduction | **Theorem 3 as mathematics**: the sharp slope bound for positive solutions, with the sharp case. | Physics. |
| Sullivan, J. Diff. Geom. 25 (1987) 327 | opened, Theorems 2.11 to 2.14 (rough scanned text) | **Theorem 2.11**: every positive solution on hyperbolic space is a unique positive mix of Poisson-kernel powers. Used in Theorems 2(b), 3 and 6. | Physics. |
| Calderon-Infante, Castellano, Herraez, Ibanez, 2306.16450 | opened, abstract and eqs. (1.3) and (2.30) onwards | **Exactly our guaranteed rate**, 1/sqrt((D-1)(D-2)), proposed as the minimum in *every* infinite-distance direction, from an entropy bound. Our first version called this paper "less sharp". That was wrong. | A proof, and anything about the interior. We get one direction, or the nearest vacua, not every direction. |
| 2310.07213 | abstract, and parts by keyword | Proposes slope at most 1/sqrt(D-2) everywhere. Checks it on string examples: "strong evidence". | A proof. |
| Mohseni, 2612.11903 | opened, introduction and section 3 | Eq. (3.7): the slope bound 3/2 **for the actual string function**, credited there to an earlier paper, 2510.19927, which we have not opened. | Other solutions, positivity from unitarity. |
| 2508.18401 | opened, abstract and introduction | **Proves the distance conjecture for "essentially all" locally symmetric spaces**, given a volume condition and mild conditions on the spectrum. It is about actual light states, so it is stronger than ours there. | It starts from a non-compact space, and the volume condition is an input. |
| 2412.03640 | by keyword | Argues for finite volume, or growth no faster than flat space, from finite amplitudes. | Our inputs. |

## Where the inputs come from

| Paper | How we read it | What it gives |
|---|---|---|
| Green and Sethi, hep-th/9808061 | opened, section 2 | The D = 10 equation. Uniqueness "if we assume that f has a power law behavior near the boundary". |
| Wang and Yin, 1502.03810 | opened | The same equation from amplitudes, with a stated conjecture about vertices. |
| Green, Russo, Vanhove, 1001.2535 | opened, sections 3 and 6 | Equations in D = 9 and below, read off from string coefficients. "We do not have a general proof." |
| Armanini, Guerrieri, Haring, 2612.37743 | opened, main text | E >= 0 in D = 9, 10, 11 (eq. 11), and numerical minima. No definite sign for D <= 8. |
| Guerrieri, Penedones, Vieira, 2102.02847 | opened, eq. 8 and appendix C | E >= 0 in D = 10. |
| Caron-Huot and others, 2102.08951 | opened, one section | Positivity and an upper limit at weak coupling. |
| Bossard, Howe, Stelle, 1009.0743 | opened, section 2 | E cannot be constant. **It clashes with the 6/7 equation in D = 9**: its operator is the geometric Laplacian, with eigenvalue 4/7, tested on one term only. See `PROOF.md`. |

## So what is added

- Positivity in place of an assumed form at large distance.
- The slope bound for any positive E, any duality group or none, and every vacuum, not only far limits.
- The guaranteed fall and non-compactness, written as deductions.
- The link between infinite area and the slow rate.

The mathematics is classical or close to it. Specialists in hyperbolic surfaces may well know the statements about Eisenstein series. We did not find the finished statement in print.
