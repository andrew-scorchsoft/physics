# Independent referee: Q8 asymmetric orbifold on T^5

Written before opening `../q0214/`. Own code. No specialist has checked this.

## 1. Symmetry
- PROVED (exact arithmetic, `core.py`): the ten listed vectors are a basis of an even unimodular lattice of signature (5,5). M_i, M_j are isometries, close to Q8, act on the left by left quaternion multiplication, and flip pairs of x, y, z on the right.
- PROVED (exact): with cocycles, both supplied phase choices satisfy i^2=j^2, iji=j, i^4=1 on every vertex operator. The fermion lifts sit in Q8 inside SU(2), with -1 = (-1)^F_R on the right, so the full group is exactly Q8.
- PROVED (Smith form, `lifts.py`): there are 32 phase lifts up to torus conjugation.

## 2. Consistency
- 16 of 32 lifts fail level matching in the i, j, k sectors. 16 pass in every cyclic sector.
- The kernel of H^3(Q8,U(1))=Z8 to all cyclic subgroups is {0,4}. Test: the trace of i, j, k on the -1 sector is fixed by an SL(2,Z) map from the untwisted sector. Class 4 gives rho(i)rho(j) = -rho(k), class 0 gives +. Argument: the sign is multiplicative, and four copies of chiral SU(2)_1 (class 4) give -1.
- `operators.py` builds the zero-mode operators (cocycles, twisted module) and compares them with the modular traces at 24 random momenta per element. The phase is constant each time. Both supplied lifts give +1. Of the 16 cyclic-consistent lifts, 10 give +1 and 6 give -1 (count corrected after a miscount; the log always said 10 and 6), so the test does discriminate. The sign survives a random torus conjugation.
- Verdict: both supplied lifts are anomaly free. NUMERICAL (machine precision on finite sums), with the argument above.

## 3. Massless spectrum, generic vector moduli
| model | untwisted n_V | twisted n_V | n_V | n_H |
|---|---|---|---|---|
| Z2, shifted | 14 | 0 | 14 | 0 |
| Z2, unshifted | 14 | 8 | 22 | 0 |
| Z4, twisted sectors lifted by a shift | 8 | 0 | 8 | 0 |
| Q8, supplied lift 0 | 5 | 2+2+2 from i,j,k | 11 | 3 |
| Q8, supplied lift 21 | 5 | 2 from the -1 sector | 7 | 0 |

The untwisted 14 and 8 match arXiv:2302.09112 sec. 5.2.3 and 2309.15152 Table 3.
The eight supercharges are the only ones: no twisted sector has a massless right-moving vector.

## 4. Cross-checks
- 6d anomaly, unshifted Z2 on the D4 lattice: T=9, V=12, H=24 at the lattice point, and 24-12+29*9=273.
- Constant term (`constant_term.py`): on a further circle, the right-moving BPS index contracted with the theta series of a rank n+7 positive lattice in the dual genus is a scalar form of weight 2, so its constant term is zero. The polar terms alone then fix n_H-n_V-2.

| model | predicted from poles | counted |
|---|---|---|
| Z2 shifted, unshifted | -16, -24 | -16, -24 |
| Z4 lifts 0, 21 | -12, -14 | -12, -14 |
| Q8 lift 0 | -10 | -10 |
| Q8 lift 21 | -9 | -9 |

This check found a slip of mine (the right NS ground state in the i sector is one state, not two). It changes only the polar terms.
It cannot see the order-2 anomaly class, which is invisible on the torus. It uses twisted-sector poles, so it is not fully independent of the worldsheet.

## 5. Verdict
Lift 21 is a consistent perturbative type II vacuum in 5d with 8 supercharges, n_H=0 and n_V=7. NUMERICAL plus argument. Perturbative only.

## Not done
No 5d Chern-Simons integrality test. No non-perturbative check.

## 6. Comparison with `../q0214/orbifold/REPORT.md` (opened after the above)
| Item | Theirs | Mine |
|---|---|---|
| Lifts, frame 111p | 4 with n_V=11; 6+6 with n_V=7; 16 fail | same |
| Anomaly classes | 0 for the 4; 0 and 4 for 6 and 6 | same, by a different method |
| Model B (lift 21) | n_V=7, n_H=0 | same |
| **Model A (lift 0)** | n_V=11, **n_H=0** | n_V=11, **n_H=3** |

**Model A is FALSE as a hyper-free model.** The cause is a type bug in `q8.py`, `Setup.count`. In frame 111p the axis coordinates are sympy halves, so `-n/2` is a sympy Rational. The lookup `rn.get(-n/2,0)` uses keys of type Fraction, whose hash differs, and silently returns 0. Every norm-1 hyper in that frame is dropped, even in the trace of the identity. Converting the axes to Fraction and rerunning their own code gives n_H=3 for the 4 model A lifts, and leaves all 12 n_V=7 lifts at n_H=0.

A hand argument agrees. In lift 0 there is a momentum p0=(-1/2,-1/2;-1/2,1/2,0,1) of norm -1, fixed by all of Q8, with x-p0, y-p0, z-p0 in K and trivial phases on them. So i, j, k act at x, y, z exactly as on the doublet at p0, where they are signs (each trace has size 2). For class 0 those signs multiply to +1, so one or three axes survive, never none. The modular trace gives +,+,+.

Their stated reason ("the Q8 projection removes them all") is therefore wrong, and the 4d model with n_V=12, n_H=0 falls too. Frames with integer axes do not hit this bug.

Their weak point for model B, the last bit, is now supported by a second method that does not use their cocycle or interfaces.
