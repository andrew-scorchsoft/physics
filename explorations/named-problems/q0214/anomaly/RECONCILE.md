# Reconciling the parity rule with the Q8 orbifolds (odd n_V, n_H = 0)

## 0. Written to disk before any computation in this file

Known to me when writing: the vector and hyper counts of every lift, and the anomaly classes for frames 111 and 111p
(all in `../orbifold/REPORT.md`). Not known: the 222a classes, and whether right multiplication survives in any lift.

**Prediction P1 (222a classes).** All 16 level-matched 222a lifts have even n_V+n_H (12 or 10).
In frame 111 even total went with class 0 and odd with class 4. If that pattern is general, all 16 lifts of 222a have
class 0. Finding any lift with class 4 kills the pattern as a general rule.

**Survival criterion, stated in advance.** Let R_i, R_j be right multiplication by i, j on D4_L, trivial on K, with
arbitrary phases. The R-symmetry survives when all of these hold:
- S1: phases exist so that R_i and R_j commute exactly with both orbifold generators.
- S2: R_i^2 = R_j^2 and R_i R_j R_i = R_j up to translations in the connected part of the unbroken U(1)s.
  (H^2(Q8,U(1)) = 0, so such a leftover can be absorbed.)
- S3: the same relations close on the twisted sectors.

**Prediction P2 (from the parity rule).** Every class-0 lift passing S1-S3 has n_V+n_H even, once vectors and hypers odd under
the central element are left out. So models A and B must fail S1, S2 or S3. If one passes, the rule is wrong in at
least one of A2, A3, A4.

## 1. Answer

26-27 December 2026. One agent, then [checked by another](../../referee-loci/REPORT.md) with separate counting code. No specialist has checked it.

> **What the referee found.** Every total here is right, including the four that changed from odd to even. The central element is +1 on the lone hyper of lift 21, computed directly. **One claim is FALSE:** the R-symmetry we named at the (7,7) loci fails on the fermions. A different Q8, of the kind used at the (7,3) loci, does close there. So those loci are special points on (7,3)-type walls, not a separate test. The referee checked lift 21 only (plus the count for lift 30).

**The parity rule survives model B, and model B turns out to be a test of it.** The rule is not weakened, but one sentence of `REPORT.md` was wrong and the frame-pattern was not a general rule.

- At a generic point, model B (n_V = 7, n_H = 0) has no Q8 R-symmetry. The rule says nothing there.
- On special loci in its moduli space a Q8 R-symmetry does appear. It is not plain right multiplication.
- On those loci (and some others), extra charged hypers become massless. The totals become 7+3 or 7+7. Both are even, as the rule needs.
- Model A has n_H = 3 after a bug fix elsewhere (see the referee rebuild), so its generic total is even. We dropped it.

If model B is right, "hyper-free 5d theories always have even n_V" is **false**. The rule never implied it, because it needs the R-symmetry.

## 2. Which R-symmetries survive

**Right multiplication, trivial on K** (`rsym.py`). NUMERICAL, exact arithmetic on all level-matched lifts:

| Frame | Lifts | Commutes with the orbifold? |
|---|---|---|
| 111 | 16 of 16 | yes, for both i and j; closes to Q8 (`closure.py`) |
| 111p | 0 of 16 | never both. In the 12 lifts with n_V = 7, one of i, j or k survives alone |
| 222a | 0 of 16 | no |

What breaks it: conjugating by R_i multiplies the orbifold phases by a D4 glue character, and no shift of K can undo that. This criterion (S1 above) was written down before the test.

**A wider class** (`search_r.py`, `closeB.py`, `loci.py`). Let R also act on the left by an octahedral element, swap two of the three axes, and reflect one vector f of the three-dimensional invariant space I.
- These exist for all six class-0 lifts with n_V = 7. The six class-4 lifts have only one rotation axis each in our search.
- They act on the right-movers with determinant +1 and don't reflect any left direction. Their fermion lifts close: the extended group has order 64, not 128 (`extgroup.py`).
- They are symmetries only where f is purely right-moving. That is why the vacuum has to sit on a locus.

**Twisted sectors and anomaly, lift 21 (model B), f = e4** (`extgroup.py`, `lastbit.py`). NUMERICAL:
- All 63 elements of the order-64 group pass level matching for 8 of the 16 phase choices.
- The group splits: it contains a Q8 that maps onto the R-symmetry.
- The mixed anomaly is one bit. It would show as a level-matching failure, so it is zero. So Q8_R is not extended in the i, j, k sectors.
- The last bit of the pure Q8_R class is zero for the choices (0,1,0) and (0,1,2). It is one for others, such as (0,0,0), so this test can fail.
- So lift 21 has an honest, anomaly-free Q8_R there, with gravitini in rho. For the other five lifts we checked closure on the lattice only: twisted sectors **CAN'T TELL**.

## 3. The test

The rule counts every massless multiplet at the fixed point, charged ones included. We wrote the prediction (P3, notes below) after seeing one locus and before the rest.

| Lifts | R-symmetric loci | (n_V, n_H) there | Total |
|---|---|---|---|
| 111p class 0: 21, 22, 25, 27, 30, 31 | 18 | (7,3) | even |
| 111p class 0: 21, 30, wider search | 4 more (**not a separate test**, see the top) | (7,7) | even |
| 222a class 0: 8, 16, 32 | 9 | n_V 7 or 11, n_H odd | even |

**Controls** (`control.py`). On model B loci chosen without asking for a symmetry, totals are often odd: (7,0) on four of 14 loci and (7,2) on three. So evenness is not automatic.

**Two false starts, kept on record.**
- The first count on the locus gave (7,0). It used the buggy counting code and is void.
- The four (7,7) loci first came out as (7,0), which would have refuted the rule. That run stepped momenta in eighths, but those loci need fifths. We replaced the grid by an exact enumeration (`loci_grid_void.log` keeps the old output). We changed the method after an unwelcome result, so a referee should check this first. The change left every other locus the same. (Checked: the referee's own exact count also gives (7,7).)

**Limits.**
- Many of the loci are related by dualities, so these are far fewer than 31 independent tests. For 222a we checked closure on the lattice only.
- Each hyper only counts if the central element c acts trivially on its scalars. We computed c in frame 111, lift 0. We carried it to lift 21 by argument. The referee has since computed it there directly: c = +1, for all 16 phase choices.

## 4. Is the frame pattern an independent confirmation?

**Partly in frame 111. As a general pattern, no.**

**P1 is FALSE.** The 222a lifts have both classes, all with even totals (`class222a.py`, `check222a.py`):

| 222a lifts | (n_V, n_H) | Class |
|---|---|---|
| 8, 10 | (7,3) | 0 |
| 16, 18, 32, 34, 48, 50 | (11,1) | 0 |
| 0, 2 | (11,1) | 4 |
| 24, 26, 40, 42, 56, 58 | (7,3) | 4 |

The cocycle gives relative classes. The zero point comes from the -1-sector representation test, which fails for 40, 42, 56 and 58. The two methods agree wherever the second one can see the class. So parity does not detect the anomaly in general. (222a class-4 lifts also have R-symmetric loci with even totals: the rule simply misses them.)

**In frame 111** the Q8 does survive in the class-4 lifts too, and there the total is odd. So the rule rejects the same six lifts as the world-sheet anomaly.
- There is a simpler reason. The i, j and k sectors always give even numbers. The -1 sector gives 2 vectors, plus one hyper for each axis on which a sign is +1. The product of the three signs *is* the anomaly bit.
- So it is one check that the two calculations agree, not sixteen.
- The mixed anomaly was shown to vanish for lifts 0, 4, 8, 12, 16 and 28 (class 0) and 20 and 24 (class 4). For the other eight: **CAN'T TELL**. We tried only one phase choice, and stopped the longer run.

## 5. What survives

1. **The conditional rule stands**, in this form: at a vacuum fixed by a Q8 R-symmetry, n_V + n_H is even, counting charged multiplets. It is still conditional on A2 to A4.
2. **It does not say hyper-free theories have even n_V.** Model B, if right, is a generic counterexample to that.
3. **`REPORT.md` was wrong** that a hyper-free theory cannot break the R-symmetry. An R-symmetry that also acts on vector moduli is broken by them. That is what happens in model B.
4. **Model B is not refuted by the rule**, and does not refute it.
5. The rule is a consistency check, not a bound. It misses anomalies (222a). It has not met the project's bar.

**What would still refute it:** a class-0 lift with a checked Q8_R and an odd total on its locus, or a direct calculation showing c = -1 on the lone hyper in lift 21.

## 6. Files

`rsym.py`, `closure.py`, `mixed.py`, `central.py` (frame 111; `central.py` finished for lift 0 only), `class222a.py`, `check222a.py`, `search_r.py`, `closeB.py`, `extgroup.py`, `lastbit.py`, `loci.py`, `control.py`, with logs. `locus.py` and `locus2.py` are the first, coarser version of `loci.py`. All import the scripts in `../orbifold`.

## 7. Working notes, as saved at the time
- P1 is FALSE: relative classes 0 and 4 both occur among 222a lifts, all even.
- Right multiplication commutes with every frame-111 lift, no 111p lift, no 222a lift.
- WARNING for the rule: model-B-type class-0 lifts (21,22,25,27,30,31) allow three mutually orthogonal right pi-rotations
  once paired with left octahedral elements and axis swaps (`search_r.py`). Model A allows only three axes at 60 degrees (S3, no V4).
- Lift 21 (class 0, n_V=7, n_H=0): R1 = right k, R2 = (left i+j, right i+-j, swap of two axes with signs, one invariant axis flipped)
  obey R1^2 = L_{-1} R2^2 and R1 R2 R1 = R2 exactly, so modulo the orbifold group they close to Q8 on the untwisted sector.
  Twisted sectors and anomaly of the extended group still to be checked. If those pass, the rule is refuted.
- For lift 21, 8 of the 16 leftover phase choices give an order-64 group in which every element passes level matching, and
  strict sections Q8_R -> group exist. Remaining question: the last bit (0 or 4 mod 8) of the pure Q8_R class.
- Lift 21, phase choices (0,1,0),(0,1,2): the lifted Q8_R is honest on the ground states of its central sector, so its last bit is 0
  (`lastbit.log`). The R-symmetry is then a non-anomalous Q8 on every sector.
- Loophole noticed after that: R2 flips one direction e4 of I, so it is a symmetry only on the locus where e4 is purely right-moving.
  States with momentum along e4 can become massless there. The parity rule counts those too. Spectrum on the locus still to be computed.
- Coordinator correction: model A has n_H=3 (bug in q8.py count, now fixed). Work on A dropped. My first locus run used the buggy count
  and showed (7,0); it is void. With the fix, lift 21 on the e4 locus has (n_V,n_H) = (7,3): total EVEN.
- PREDICTION P3, written before computing: for every other class-0 lift (111p and 222a) and every locus in the moduli space of I where a
  Q8-type R-symmetry closes, n_V+n_H counted ON THAT LOCUS (charged states included) is even. One odd case refutes the rule.
- loci.py (momentum grid in steps of 1/8): 18 loci of the six class-0 111p lifts all give (7,3), EVEN. A wider box found two loci per lift with
  moved vectors of norm -20 that gave (7,0), ODD. The 1/8 grid can't see momenta with denominator 5 there, so this needs an exact enumeration.
- Exact enumeration (no grid): the norm -20 loci give (7,7), EVEN; the norm -1 and -4 loci are unchanged at (7,3). P3 holds so far.
