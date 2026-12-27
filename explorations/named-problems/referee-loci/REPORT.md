# Independent recount on special loci, lift 21 (Q0214)

27 December 2026. One AI agent. **No specialist has checked this.** My own numbers (`own_numbers.out`, `walls.out`) were on disk before I opened `../q0214/`. None of its counting code is used. I took from it only the vectors f, the lift phases and the wording of the R-symmetry.
Shared with the earlier referee folder: the lattice, the phase lifts and the canonical twisted trace. So this is independent of `../q0214/`, not of `../referee-orbifold/`.

## Verdict
**Yes for lift 21: every locus I found with a Q8 R-symmetry has n_V + n_H even.** NUMERICAL (exact lattice arithmetic; the search over loci is in a box). All (n_V, n_H) values in `RECONCILE.md` that I recounted are right. The central element acts as **c = +1** on the lone hyper's scalars, so it does count. One claim in `RECONCILE.md` is **FALSE**: the R-symmetry it names at the (7,7) loci doesn't close on the fermions. A different one does, so the test there still stands.
This supports the parity rule in one model. It doesn't prove it.

## 1. The count
Let I be the rank-3, signature (1,2) lattice of invariant momenta (discriminant 16), and f its left-moving direction. Massless needs p.f = 0 and:

| Sector | Right-moving state | Condition | Gives |
|---|---|---|---|
| untwisted | V or S class | p = 0 | 5 vectors, no charged states |
| -1 | spinor | p = 0 | vectors |
| -1 | NS vacuum, energy -1/2 | p^2 = -1 | half-hypers, twofold, then the Q8 projection |
| i, j, k | spinor | p = 0 | vectors |
| i, j, k | NS vacuum, energy -1/4 | p^2 = -1/2 | one half-hyper each |

**The enumeration is exact** (`exact.py`). PROVED: write p in K*+v by its integer pairings with a basis of K, plus the fixed fractional shift. The condition p.f = 0 is a linear equation over the integers, solved by Smith form. On what is left, -p^2 is positive definite, because f is the only positive direction. Completing the square bounds each integer in turn, using exact fractions. So the list is finite and complete for any denominator. A generic or irrational f is handled by imposing p.v = 0 on the rational hull.

**Vector counting makes no difference.** PROVED within this perturbative count: a massless vector needs a right-moving spinor or an untwisted state, and both force p = 0. So no charged vector ever becomes massless and the gauge group stays U(1)^n. "All massless vectors" and "Cartan only" are the same number, 7, everywhere. The parity doesn't depend on the choice.

**Checks.**

| Model | Result | Expected |
|---|---|---|
| lift 21, generic | (7,0) | (7,0) |
| lift 0, generic | (11,3) | (11,3) |
| Z2 unshifted, D4 point | n_V = 22, n_H = 24; with T=9, V=12: 24-12+261 = 273 | 273 |
| Z2 shifted, D4 point | (14,0) | no hypers |

Also checked every time: whole-number projections, and equal counts for charges q and -q.

## 2. Loci

| Locus (lift 21) | -1 | i | j | k | (n_V,n_H) mine | theirs |
|---|---|---|---|---|---|---|
| f = e4, norm -1 | 1 | 0 | 0 | 2 | (7,3) | (7,3) |
| (0,0,1,-1,-1,1), norm -4 | 1 | 2 | 0 | 0 | (7,3) | (7,3) |
| (0,0,-1,1,1,1), norm -4 | 1 | 0 | 2 | 0 | (7,3) | (7,3) |
| norm -20 pair, first | 3 | 4 | 0 | 0 | (7,7) | (7,7) |
| norm -20 pair, second | 3 | 0 | 4 | 0 | (7,7) | (7,7) |

- Lift 30 has the other two norm -20 loci: also (7,7). Their first value, (7,0), was wrong and the correction is right.
- Lifts 22, 25, 27, 30 and 31 give (7,3) on the same three walls (`loci_theirs.out`).
- Their 14 control loci: I get (7,3) seven times, (7,0) four times and (7,2) three times. Same as theirs.
- My own controls, chosen before reading theirs, include odd and even totals: walls with (7,0), (7,1), (7,2), (7,3), and points from (7,0) to (7,9) (`own_numbers.out`). So evenness is not automatic.

## 3. Which loci have a Q8 R-symmetry?
- PROVED: such a symmetry must act on I by involutions fixing f, so by a reflection or by -1 on the plane at right angles to f. Reason: Q8 maps to the rotations and reflections of a plane only through Z2 x Z2.
- PROVED (finite check of the discriminant group): every reflection of I is in a vector a of norm -4, with divisor 2 or 4. The -1 type needs f^2 = 4.
- For all classes of a mod 4L1, where L1 is the part of I with trivial phases (`walls_all_classes.out`): divisor 2 always gives n_H = 3, and divisor 4 always gives n_H = 2. The counts depend only on the class, so this covers every wall of these types.

| Locus | (n_V,n_H) | Q8_R closes? | Tested |
|---|---|---|---|
| divisor-2 walls | (7,3), even | yes | 23 of 23 |
| divisor-4 walls | (7,2), **odd** | **no** | 14 of 14 |
| f^2 = 4 points | (7,7), even | yes, through a reflection | 8 counted, 4 searched for closure |

- The odd (7,2) walls could have broken the rule. On the 9 I looked at in detail, only one axis, r = k, is available, so there is no Q8. NUMERICAL.
- Extra states appear at points inside the symmetric walls, where Q8_R still holds. All 224 points tried on the three named walls are even: (7,3), (7,5), (7,7), (7,9) (`onwall.out`).

## 4. The central element and closure
**c = +1 on the lone hyper's scalars.** NUMERICAL (`central.py`, `t3.out`). I built the zero-mode operators of R1 and R2 on the light states at p = +e4 and -e4, tensored with the two-dimensional fixed-point space. I projected onto Q8 singlets and took the commutator R1 R2 R1^-1 R2^-1. This equals c, and doesn't depend on any phase choice for the operators. The momentum and fixed-point part gives -1, and the scalar doublet gives another -1.
- c = +1 for all 16 phase choices, on all three walls and on all three -1-sector hypers at both (7,7) points. The hyperinos then have c = -1, as the rule needs.
- The orbifold's own operators match the canonical traces at every momentum tested.

**Closure at f = e4.** Agrees with `RECONCILE.md`: 16 discrete phase choices, group order 64 with fermions, and 8 strict Q8 sections. For 8 of the 16 choices, all 63 elements pass level matching. For those 8, c is fermion number (l = r = S = -1) with no translation part, as they said. The other 8 have a half-unit translation. Same result on the other two walls.

## 5. Disagreements
1. **FALSE in `RECONCILE.md`: the symmetry named at the (7,7) loci closes.** `loci_111p_b3.log` pairs right multiplication by k with an element that inverts both right-moving directions of I. The lattice and phases close, but both spin lifts square to +1 where one must be -1. The group has order 128 and contains (-1)^F_R alone (`p1.out`). Their order-64 test was run only at f = e4. `loci.py` doesn't test this relation. No sign choice for that pair closed in my search.
   The loci are still symmetric. Each lies on a divisor-2 wall whose reflection-type Q8_R closes with order 64 and passes level matching for 8 of 16 choices.
2. So the (7,7) points are not a separate kind of locus. They are special points on the (7,3) walls. Count them as one kind of test, not two.

I found no disagreement in any (n_V, n_H).

## 6. Limits
- The Q8_R search is for lift 21 only. For the other five lifts I checked counts, not symmetry. I did not look at frame 222a.
- Level matching tests cyclic subgroups only. I did not recheck the mixed anomaly or the last bit of the pure Q8_R class.
- Closure was searched in boxes: entries up to 8 for walls, 4 for points. The counts on walls cover all classes; the closure statement does not.
- The sign of the canonical trace comes from `../referee-orbifold/`. It passes the 6d and constant-term checks there.
- Perturbative states only.

## Files
`exact.py` count; `t1.py`, `cyclic.py` checks; `walls.py`, `loci_own.py` my loci; `loci_theirs.py` their loci; `symm.py`, `allsym.py`, `points.py`, `roots.py`, `w2.py`, `diag.py` symmetry search; `central.py`, `t3.py`, `walls_c.py`, `p1.py` c and closure; `onwall.py` points on walls. Logs are the `.out` files.
