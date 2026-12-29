# Independent test of the second frozen prediction (P58)

29 December 2026 · Claude, tester · [`holdout2.py`](holdout2.py), output [`holdout2.txt`](holdout2.txt), seed 20261229, 183 seconds on four processes. The program imports nothing else from this folder. It scores [FREEZE2.md](FREEZE2.md) as written. I read the theorem and its proof before testing, so the program is separate but the tester was not blind to the expected answer.

| Item | Frozen | Found | Verdict |
|---|---|---|---|
| 1 | 0.360 ± 0.002 | PPT upper bound 0.3600000 (repaired dual), message protocol 0.360000 | **Pass** |
| 2 | at least 0.55, fails below 0.5 | 0.551283 at worst error 0.100000 | **Pass, only just above the prediction** |
| 3 | never above $D_{\rm rec}+0.19$ | ten of ten below. Closest 0.077 under by search; PPT bound at least 0.076 under in every case | **Pass** |
| 4 | same bound at the final $\delta$ | PPT bound below $4\delta(1-\delta)$ in all eight cases | **Pass** |

No frozen item missed. Two side statements in the freeze need a note.

* **Rival B's number is slightly wrong.** The freeze says the joint quantum gap at error 0.1 is about 0.87. The same programme without the PPT conditions gives **0.9021**, and the coherent formula in the blind note gives the same. The rival is still excluded.
* **Item 2 was not a risky prediction.** Theorem 5's formula already fixed 0.5513. The test confirms the construction, not a surprise.

## Item 1

*Symmetry reduction.* It is exact, and uses only local operations that both averaged states share.

1. Shift Alice's row and her audit value together, and the same for Bob. Uniform secret shifts leave the averaged states unchanged.
2. Apply $Z_S^{-1}Z_A$ and $Z_S^{-1}Z_B$. Each shifted packet only gains an overall phase, and the audits are diagonal.

Averaging over these keeps completeness, separability, the PPT property and every score. The programme then has 72 real $6\times6$ blocks (36 per guess), and each partial transpose only moves entries between blocks. PPT is imposed across S|AB, A|SB and B|SA. As a check, $M=2$ was solved with no reduction at all: 0.360000 both ways.

*Dual.* Solver matrices were projected to be positive and the completeness multiplier raised until every inequality held, so the bound is valid up to floating-point rounding. It is not an exact-arithmetic certificate.

*Protocol.* All eight Kraus branches of the swap protocol were run on all 36 shifts and all 216 named configurations: $G=0.360000$, errors 0.100000 (mean and worst).

FREEZE2 fixes only $z_{i+3}=-z_i$. That leaves two inequivalent signs, `+++---` and `+-+-+-`. Both give 0.36.

## Item 2

Twelve seeds, 243 phase choices and six Fourier outcomes give product effects. Together with the diagonal remainder they sum to the identity on all 216 dimensions within $2\times10^{-15}$. Errors were computed on each of the 216 configurations: worst 0.100000, on equal labels 0.0280, mean 0.0686. With shifts on influence runs as well, the same instrument gives only 0.0647, and by item 1 nothing separable passes 0.36. The rival is excluded.

## Item 3

Three calculations per pair:

* a message protocol S, Alice, Bob, Alice, S, each step adaptive, optimised by gradient from three starts;
* a direct search over separable instruments. A linear programme mixes product effects with exact completeness, and a see-saw adds new ones. Each result was expanded to the full 216 dimensions and rechecked;
* a PPT upper bound with repaired dual, which no search could beat.

| Pair | $D_{\rm rec}$ | Frozen bound | Messages | Separable search | PPT bound |
|---|---|---|---|---|---|
| 0 | 0.5113 | 0.7013 | 0.5211 | 0.5822 | 0.5855 |
| 1 | 0.7214 | 0.9114 | 0.7433 | 0.7811 | 0.7841 |
| 2 | 0.3586 | 0.5486 | 0.3621 | 0.4194 | 0.4445 |
| 3 | 0.5656 | 0.7556 | 0.6426 | 0.6164 | 0.6507 |
| 4 | 0.1630 | 0.3530 | 0.2339 | 0.2756 | 0.2767 |
| 5 | 0.5621 | 0.7521 | 0.5651 | 0.6051 | 0.6085 |
| 6 | 0.6253 | 0.8153 | 0.6398 | 0.6862 | 0.6955 |
| 7 | 0.5252 | 0.7152 | 0.5272 | 0.6132 | 0.6152 |
| 8 | 0.3503 | 0.5403 | 0.4128 | 0.4121 | 0.4407 |
| 9 | 0.4376 | 0.6276 | 0.4733 | 0.5040 | 0.5104 |

The searches are not fully converged. Where messages beat the "separable" column, that column's search stopped early, since it should contain every message protocol. The first run used a weaker separable search (it stopped sooner and had no "read everything" start). I improved it before this run; it had no excess over the bound either.

*Not frozen.* Five pairs with equal uneven address laws and different phases have $D_{\rm rec}=0$. All stay at or below 0.19. One uneven pair with $a_{i+3}=a_i$ and an opposite sign has a PPT bound of 0.1900 and messages reach 0.1871, so the bound is not special to flat packets. On generic pairs the theorem is loose, by 0.08 to 0.14.

## Item 4

| Sign | $\delta$ | Frozen bound | Messages found | PPT bound |
|---|---|---|---|---|
| `++--` | 0.03 | 0.1164 | 0.0575 | 0.0751 |
| `++--` | 0.05 | 0.1900 | 0.1357 | 0.1515 |
| `++--` | 0.10 | 0.3600 | 0.3083 | 0.3291 |
| `++--` | 0.20 | 0.6400 | 0.6016 | 0.6232 |
| `+-+-` | 0.05 | 0.1900 | 0.1794 | 0.1833 |
| `+-+-` | 0.10 | 0.3600 | 0.3437 | 0.3579 |

An untouched row already has reading error 0.0210. The rows are not orthogonal here, so only the shifts, the half-turn on S, the guess flip and complex conjugation were used. The best separable value lies between the last two columns.

## Ambiguities, and what I chose

* **Error in item 3.** The address law depends on $x$. I limited the error averaged over $x$, for each row. That allows more than limiting it for both settings.
* **Only $\delta=0.05$ was run in item 3.** The frozen ceiling is a constant, and the best gap cannot fall as $\delta$ grows, so this covers "up to 0.05".
* **"Neighbour overlaps" in item 4.** I took a cyclic row with second neighbours orthogonal. Second neighbours at 0.04 also pass (0.1547 and 0.3311 at $\delta=0.05,0.10$).
* **$\delta$ in item 4** is not given. I used the grid above.
* **"S states" in item 3** were vectors on the six addresses, with no extra system attached to S.

## Unfrozen extra: "ask before erasing"

This was not predicted and does not count towards P58. Every branch of Protocol 1 in [MESSAGES.md](MESSAGES.md) was run from its Kraus operators, averaged over all pairings.

| $M$ | $y$ | Worst error | Average error | $G$, shifts on calibration only | $4\delta(1-\delta)$ at worst error | $G$, shifts on every run | $4\delta(1-\delta)$ at average error |
|---|---|---|---|---|---|---|---|
| 4 | 1/9 | 0.0500 | 0.0278 | **0.2000** | 0.1900 | 0.0625 | 0.1080 |
| 4 | 1/2 | 0.1667 | 0.1250 | **0.6667** | 0.5556 | 0.2083 | 0.4375 |
| 6 | 0.1 | 0.0303 | 0.0167 | **0.1818** | 0.1175 | 0.0314 | 0.0656 |
| 6 | 0.3702 | 0.1000 | 0.0617 | **0.5403** | 0.3600 | 0.0934 | 0.2315 |
| 6 | 1 | 0.5000 | 0.1667 | 1.0000 | 1.0000 | 0.1728 | 0.5556 |

With calibration-only shifts, messages alone beat $4\delta(1-\delta)$. With shifts on every run the same protocol falls well below it. Choosing the best guess for each announced transcript changed nothing. So the secret shifts on the influence runs do the work.

## What this does not test

The proof was not refereed here. The cases are small ($M\le6$, two holders), and the solver results are floating-point. Shared entanglement, influences written into a split key, and shifts that are not uniform or not independent were not tried.
