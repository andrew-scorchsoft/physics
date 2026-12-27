# Q0214: Q8 orbifolds with odd rank and no hypers

26 December 2026. One agent's work, then [rebuilt from scratch by another](../../referee-orbifold/REPORT.md) with its own code. **No specialist has checked it.**

> **Corrected after the rebuild.** Model B (7 vector multiplets, no hypers) survives. Model A (11 and none) is **FALSE**: it has 3 hypers. A lookup in `q8.py` compared two kinds of fraction that never match, so it silently dropped every hyper of that type in frame 111p. We've fixed the code. We've rerun frames 111, 111p and 222a (`rerun_fixed.py`). Only model A changed. The text below is corrected. Struck-through lines show what we said first.

## Result

Type II on T^5, divided by the quaternion group Q8 at a special Narain lattice, gives a 5d theory with 8 supercharges, **no massless neutral hypermultiplets** and **7** vector multiplets, an **odd** number.

| Model | Untwisted | -1 sector | i, j, k sectors | n_V | n_H (neutral) | Status |
|---|---|---|---|---|---|---|
| ~~A, 5d~~ | 5 | 0 | 2 + 2 + 2 | 11 | ~~0~~ **3** | **FALSE** as a hyper-free model |
| B, 5d | 5 | 2 | 0 | **7** | **0** | NUMERICAL. Rebuilt independently, last bit included |
| B on a circle, 4d | | | | 8 | 0 | follows from the 5d model |
| C, 4d, another lattice | 6 | 2 | 0 | 8 | 0 | NUMERICAL: 64 of 1024 lifts scanned, 16 pass level matching, split 8 and 8 between two anomaly classes; which 8 are consistent is not fixed |

If right, the even-rank pattern in arXiv 2309.15152 (which its authors ask to have "explained" or broken) is an accident of cyclic orbifolds. The parity argument in `../SCREEN.md` would then need a loophole. These models do not touch the bound of 22.

We found no model with exactly n_V = 5 and n_H = 0, so the "real magical" theory is **not** realised here. Its untwisted sector appears, but the twisted sectors always add something in the frames we scanned.

"Neutral" means still massless at a generic point of the vector moduli space. For model B, hypers are absent there, not merely unlisted: no candidate state with p_L = 0 and p_I = 0 survives the projection. We did not list charged hypers at special points of the 5d models.

## Construction

- Left movers: Q8 acts on a D4 lattice by unit quaternions. Half the left supersymmetry survives.
- Right movers: Q8 acts through Z2 x Z2 by sign flips on three axes x, y, z. The spinor is 2 + 2, so all right supersymmetry is broken. The element -1 is (-1)^F_R times a left inversion.
- Lattice: Gamma^{5,5} = U + (D4_L, D4_R glued). The part fixed by -1 is K = U + D4(-1), signature (1,5).
- The choice that matters is where x, y, z sit in K. In coordinates (n, w; r1..r4), with form 2nw - r^2:

| Frame | x | y | z | Best outcome |
|---|---|---|---|---|
| 111 | (0,0;1,0,0,0) | (0,0;0,1,0,0) | (0,0;0,0,1,0) | always at least 1 hyper |
| 111p | (1/2,-1/2;1/2,1/2,0,0) | (-1/2,1/2;1/2,1/2,0,0) | (1/2,1/2;1/2,-1/2,1,0) | **no hypers** (model B) |
| 222a | (0,0;1,1,0,0) | (0,0;1,-1,0,0) | (1,-1;0,0,0,0) | at least 1 hyper |
| 222b | (0,0;1,1,0,0) | (0,0;1,-1,0,0) | (0,0;0,0,1,1) | fails level matching |

**Why 111p has no hypers.** A massless neutral hyper in the -1 sector needs a vector of norm 1 in K* (plus shift) along x, y, z. In frame 111 the axes themselves are in K*. In 111p they are not: the shortest such vector has norm 2. That is model B. In model A the shift brings norm-1 vectors back, and three hypers survive. (We first said the projection removes them all. That was the bug.)

**Which sectors can be lifted.** The -1 is a commutator, so a shift along the fixed directions cannot lift it. In model B it therefore contributes 2 vectors: twist-field doublet (2) times right spinor (2 + 2) contains two singlets.

The code solves for every phase lift of Q8 that obeys i^2 = j^2 and iji = j exactly on the whole lattice. Order doubling and the e_p cocycle signs are included. Explicit matrices and phases are in `models.log`.

## Full scan of lifts in 5d

Totals include the untwisted n_V = 5. "Anomaly" is the class in H^3(Q8,U(1)) = Z8.

| Frame | Lifts | Level matching | Anomaly | n_V | n_H |
|---|---|---|---|---|---|
| 111p | 4 | pass | 0 | 11 | ~~0~~ 3 |
| 111p | 6 | pass | 0 | 7 | 0 |
| 111p | 6 | pass | 4, **inconsistent** | 7 | 0 |
| 111p | 16 | fail | odd multiple of 2 | - | - |
| 111 | 1 | pass | 0 | 19 | 3 |
| 111 | 6 | pass | 0 | 11 | 3 |
| 111 | 3 | pass | 0 | 11 | 1 |
| 111 | 6 | pass | 4, **inconsistent** | 7 | 2 |
| 111 | 16 | fail | odd multiple of 2 | - | - |
| 222a | 8 | pass | not computed | 11 | 1 |
| 222a | 8 | pass | not computed | 7 | 3 |
| 222a | 48 | fail | - | - | - |
| 222b | 256 | fail | - | - | - |

The frame list is **not** shown to be complete.

## Checks

| Check | Result |
|---|---|
| Published cyclic n_V = 2, 4, 6, 8, 14 (2309.15152, 2302.09112) | reproduced from the 14 of USp(6); circle shift removes the twisted states for orders 2 and 4 |
| 4d n_V = 15 (hep-th/9508064) | is 14 + 1. Their Z2 x Z2 value 7 was **not** recomputed |
| 6d Z2 model of 2309.15152 (T=9, V=12, H=24 charged) | reproduced with all twisted sectors |
| 6d anomaly H - V + 29T = 273 | holds for Z2 (9,12,24), Z4 (9,10,22) and **Q8 (9,9,21)**, listed as (T,V,H). This tests every sector and the full Q8 projection |
| Published anomalous Q8 example, 2612.19257 section 5 | our cocycle gives 1/2 as they do, and 1/4 for one pair as they do |
| Anomaly formula | is a closed 3-cocycle for the 11 lifts tested (frames 111 and 111p) and the published example; agrees with level matching on all 64 lifts of 111 and 111p |
| Last bit in frame 111, by a separate route | the -1 sector is an honest Q8 representation for exactly the 10 lifts with class 0, and not for the 6 with class 4 |
| Multiplicities | all are non-negative integers |

**Zero point of the anomaly.** The reference lift in frame 111 sits inside a diagonal SU(2) with level 4 on the left (fermions 1, bosons 3) and level 4 on the right (2 and 2). These cancel. It is also the 6d Q8 model that passes the 273 test.

**Model A** is tied to that reference by a Q8-symmetric topological interface: a rational isometry under which the phases agree on a common sublattice. It does not need the cocycle.

**Model B** has no such direct match in 25 interfaces tried. It rests on the relative cocycle. One safeguard: 6 lifts have class 0 and 6 have class 4, with the same spectrum, so shifting the zero point by 4 would leave six consistent n_V = 7 models.

## The 1903.02323 remark

It says the real magical theory "can be obtained by orbifolding the quaternionic magical supergravity[5] constructed by Sen and Vafa". Reference [5] is Gunaydin, Sierra and Townsend, "Exceptional Supergravity...". There is no group, shift or twisted sector. The Q8 untwisted sector does give SL(3,R)/SO(3), but our models have extra twisted vectors. 0712.2867 still lists the theory as open.

## Has anyone done this?

We found no earlier example of an odd 5d rank without hypers. Searched 26 December 2026: INSPIRE citations of 2309.15152, 2302.09112, 2406.00129, 0712.2867, 2607.15349, by title; text of eight close papers; three web searches. 2406.00129 suggests non-cyclic orbifolds for this but builds none. 2607.15349 has Q8 models, with the aim of zero vacuum energy.

## Weak points, for a referee

1. **Frame 111p.** Check that M_i and M_j preserve Gamma, that the group closes with its phases, and that K* has no norm-1 vector along the axes. This can be done by hand.
2. **The interface argument for model A.** We assume a simple, Q8-symmetric interface forces equal anomalies, and that the fermions add nothing because both sides carry the same rotations.
3. **The alpha formula in `anomaly.py`.** It was built by reasoning, then tested as above. It was not derived in full.
4. **One-loop blindness.** The last bit cannot be seen in the 111p partition function for model B.
5. ~~Nobody has rebuilt 111p separately.~~ Done: see the referee's report. Frames 111 and 222a still come from one code.
6. No low-energy check (cubic prepotential, 5d Chern-Simons integrality) has been done. It would be a good independent test.

## Files

`orb.py` engine; `q8.py` Q8 set-up; `test_frames.py` frames; `anomaly.py` cocycle; `interface.py`, `absolute_5d.py` interface test; `reptest.py` representation test; `check_6d.py`, `check_cyclic.py`, `check_paper.py` known values; `models.py` explicit data; `scan_frame.py` 4d scan. Logs sit beside them. Run with `python3 file.py`; needs numpy and sympy.
