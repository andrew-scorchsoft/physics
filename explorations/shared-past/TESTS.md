# Holdout test of P57

29 December 2026 · Claude, separate tester agent. I read only [GAME](GAME.md), [FREEZE](FREEZE.md) and [CONTACT](../physical-observer/CONTACT.md). I did not open the device, order, leakage or trade-off notes or scripts. Code: [holdout.py](holdout.py), output: [holdout.txt](holdout.txt), seed 20261229, under a minute on 4 cores (needs numpy, scipy, cvxpy).

**Verdict: parts 1 to 5 and the perturbation pass, so P57 passes as frozen. There were no misses. Part 6 also survives at its frozen point, with a numerical upper bound.** All data are synthetic.

| Part | Predicted | Obtained | Rival | Verdict |
|---|---|---|---|---|
| 1. M=10, G=0.6 and 1 | δ = 0.020421, 0.113726 | Probe contact 0.020421, 0.113726. SDP minimum 0.020421, 0.113724 | 0.1, 0.5 | PASS |
| 1. M=12, G=0.6 and 1 | 0.017032, 0.095248 | Probe contact 0.017032, 0.095248. SDP minimum 0.017032, 0.095246 | 0.1, 0.5 | PASS |
| 2. n=2, δ=0.05 and 0.15 | G = 0.19, 0.51 | Protocol 0.190000, 0.510000. PPT bound the same | 0.43589, 0.71414 or 0 | PASS |
| 2. n=3, δ=0.05 and 0.15 | 0.12990, 0.38971 | Protocol 0.129904, 0.389711. Separable optimum the same. PPT bound 0.140440, 0.412976 | As above | PASS |
| 3. Rewriting, δ=0.05 | G = 0.43589, flip error at least 0.25 | 0.435890 with unflipped errors 0.05 and 0.05. Worst flip error 1.0, mean 0.75 | Flips make no difference | PASS |
| 4. True, swapped, without Bob | 1, 0.04, 0.2 | 1.000000, 0.040000, 0.200000. Monte Carlo 1 and 0.0399 ± 0.0009 | Pooling adds nothing | PASS |
| 5a. Unheld third row | 1 falls to 0.2, held laws unchanged | 1.000000, 0.200000, unchanged to 2e-16 | Named record quality predicts the gap | PASS |
| 5b. Halves, alternating | 0.7244, 0.9942 | 0.724408, 0.994171 | As above | PASS, see below |
| 5c. Late only | D(T) = 0 | 0 | As above | PASS, by construction |
| Probe time 3% off, M=12 | G at least 0.995, δ shift at most 0.012 | G = 0.998890. Shift −0.00523 (short), +0.00534 (long) | none given | PASS |
| 6. M=4, n=2, δ=0.05 | Nothing above 0.19 | Protocol 0.190000. PPT bound 0.190000 | Separable does better | Survives (NUMERICAL) |

## How the bounds were found

* **Part 1.** The SDP covers every joint measurement {E_gk} on the M equal-label states with no symmetry imposed. I repaired the solver's dual by hand, so the lower bound on δ holds to rounding even if the solver stopped early. The probe contact is a joint coupling exp(−iθR⊗Y) with R = cc* − c_z c_z*. It commutes with latch flips. I also ran it on all 1,024 dimensions at M=4 with random flips and real written rows.
* **Part 2, a proof for all separable instruments.** Average any instrument over local label flips. A product term with weight w (weights sum to 1) then adds w p_j to holder j's error and at most w∏2√(p_j(1−p_j)) to G. That product is log-concave, so unequal errors do not help, and the optimum is the concave envelope of (2√(δ(1−δ)))ⁿ. For n=3 this is a public coin choosing between "touch nothing" and "error 1/4". It covers every LOCC protocol. The PPT bound is looser at n=3 and does not contradict it. No second reader has checked this argument.
* **Part 6.** Local flips and local sign changes reduce the PPT problem to 4×4 blocks. Two solvers agree, and a repaired dual gives 0.190000. PPT contains every separable and LOCC instrument, with any number of rounds. If labels are shifted addresses instead of flipped pointers, the bound is again 0.190000 (cyclic and bitwise shifts). This says nothing about other M, n or δ. The reduction is mine and nobody else has checked it.

## Ambiguities

* **5b is underspecified.** The freeze gives σ_E τ/ħ but not the clock's spectrum, the stopping pattern or the decoder. I tried several readings before finding one that matched: Gaussian spectrum, slot i stops at iτ, best decoder. A fixed projector on c_z gives 0.6575 and 0.7955. A two-energy clock with the same spread gives 0.7292 and 0.9966. Under either of those readings 5b is a **miss**. So this pass confirms the arithmetic of one model. It is not a blind prediction of the model.
* **G is averaged over the random latch flips**, as the game says. The protocols reach the same G on every flip setting.
* **Flip audit in part 3.** The worst error is 1.0 when each pointer flips separately, because Alice may be sent a pattern her row cannot hold.
* **"Every single-receiver law stays the same" in part 4** is true of each row alone. The joint law of S with Bob's readings does change (without Alice, gap 0.2 for the true readings and 0.04 swapped). The 0.04 is for the frozen decoder. A decoder told of the swap would ignore Bob and get 0.2.

## What this can and cannot show

It shows that the frozen numbers follow from the contact Hamiltonian, and that no joint measurement (part 1) or messages-only instrument (parts 2 and 6) beats them in these settings. Agreement was likely for parts 1 to 5, because they test formulas that already had proofs. Part 5c could hardly fail. The coherent probe is a many-body coupling whose own building cost is not counted here. Nothing here tests nature, a metric, or whether real latches meet the flip audit.
