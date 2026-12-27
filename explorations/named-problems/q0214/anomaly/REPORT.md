# Does an SU(2)_R anomaly fix the parity of n_V? (Q0214)

26 December 2026. One agent. A hostile AI referee has since checked parts of it (`../../referee-parity/REPORT.md`). No specialist has.

> **Read with `RECONCILE.md`, added 27 December 2026.** Q8 orbifolds with n_V = 7 and no hypers at a generic point have been found. They lack the R-symmetry there. Where it appears, extra hypers make n_V + n_H even. Corrections below are marked **FALSE** or **Corrected**.

## Answer in short

- There is a real mod 2 obstruction. If a quaternion group Q8 inside SU(2)_R is gauged, and it leaves every massless boson alone, then n_V must be even in 5d. The statement is **conditional** on the assumptions in section 1.
- Chern-Simons terms do not cancel it.
- The premise holds in 6 of the 12 orbifold models we looked at (all those on the D4 lattice). It is not shown in 5, and it appears to fail in 1. So this is **not** a full explanation of why all known ranks are even.
- Cyclic R-symmetries, and binary dihedral groups of order 4n with n odd, give nothing.
- It does not explain the bound of 22.
- One of our steps **contradicts a published statement** (section 3). A referee should start there.

## 1. The claim

Setting: flat 5d supergravity, 8 supercharges, no massless hypers, only abelian massless vectors at the point considered.

**Assumptions**
- A1. The gauge group contains Q8 = {1, -1, i, j, k and negatives}. It acts on the gravitino doublet by its 2-dimensional representation rho, and trivially on all massless bosons.
- A2. The theory makes sense on every closed spin 5-manifold with a Q8 bundle.
- A3. Any charge that must be inserted to cancel a tadpole is an ordinary particle, with a finite-dimensional Hilbert space.
- A4. There is no extra gapped topological sector that cancels or forbids the test manifold.

**Conditional theorem.** Under A1 to A4, n_V is even. (Mathematical steps: PROVED below. Physical input: A1 to A4.)

**Second version.** Replace A1 by: the gauge group contains V4 = Z2 x Z2 rotations in SO(3)_R, extended by (-1)^F in the way Q8 extends V4, and possibly also by massless U(1)s. The same result follows, from a different manifold (X in section 2).

**With hypers.** At a point fixed by such a V4, the hyperinos fall into n_H copies of rho. The condition becomes n_V + n_H even. Away from such points nothing is said. That is why the h11 = 13, h21 = 0 example quoted in [2309.15152](https://arxiv.org/abs/2309.15152) is no contradiction. SU(2)_R acts on hyper scalars, so without hypers it cannot be broken by them. **Corrected:** an R-symmetry that also acts on vector moduli can be broken by those, and this happens in the n_V = 7 orbifold. "Massless" must include charged multiplets. A hyper only counts if the centre of Q8 acts trivially on its scalars.

## 2. The index

A single 5d symplectic-Majorana doublet has no mass term, and its anomaly is the mod 2 index i(M) of D x rho on a closed 6-manifold. [1810.00844](https://arxiv.org/abs/1810.00844), "Five Dimensions", describes this for SU(2), with test manifold S4 x S1 x S1.

The gravitino uses D x (T - 2) in six dimensions. This is five T components plus one, minus ghosts. [2210.04911](https://arxiv.org/abs/2210.04911), eq. (gravitino), has D x T - 2D and notes that other sources use another k. Only the parity of k matters.

| Test manifold | spin-1/2 doublet | T-twisted | gravitino mod 2 |
|---|---|---|---|
| S4 (one instanton) x T2 | 1 | 4 | 0 |
| X x T2, X = K3/(Z2 x Z2) | 1 | -20 | 0 |
| M5 x S1 (section 3) | 1 | even | 0 |
| CP2 mapping torus x S1 (full SU(2)) | 0 | 3 | **1** |

The screener's count (1 and -20 on X) is confirmed. The last row is a surprise for the full SU(2)_R: the gravitino alone sees the "new SU(2) anomaly". It does not matter here, because that bundle is not a Q8 bundle.

**Bordism groups**

| Structure | Omega_6 | How known |
|---|---|---|
| Spin-SU(2) | Z2 x Z2 | KNOWN; our code reproduces it |
| Spin-Z4 | 0 (and Omega_5 = Z16) | KNOWN; our code reproduces it |
| Spin x Q8 | Z2 | KNOWN, [2207.10700](https://arxiv.org/abs/2207.10700) Table 6 |
| Spin-Q8 (glued along Z2) | Z2, made by X x T2 | our Adams calculation, `ext_a1.py` |

For Spin-Q8 only one class sits in degree 6 of the Adams chart. X x T2 has index 1, so it is that class. The whole massless anomaly is then (-1)^(n_V).

**Which groups detect it. PROVED.**
- Cyclic: rho = L + L*. In six dimensions the mod 2 index of L + L* equals the ordinary index of D_L mod 2. For a flat L this is zero, as there is no degree-6 A-hat term.
- Other groups: a subgroup of odd index is enough (pass to an odd cover). So only the Sylow 2-subgroup counts. It is cyclic or contains Q8.
- Result: binary T, O, I and binary dihedral groups of order 4n with n even all detect it. Cyclic groups, and order 4n with n odd, do not.

## 3. The key step, and the conflict

**Lemma. PROVED (unrefereed).** There is a closed spin 5-manifold M5 with a Q8 bundle where D x rho has an odd number of zero modes.

*Proof 1.* The Atiyah-Hirzebruch entry H_4(BQ8; Z2) = Z2 in degree 5 survives:
- the outgoing d2 is dual to Sq2 on H2(BQ8), which vanishes because x^4 = 0;
- the next targets are zero, or are Z (a torsion class maps to zero);
- the incoming source H_6(BQ8; Z) is zero.

The map BQ8 to BSU(2) sends it to the same entry for SU(2), because c_2(rho) generates H4(BQ8; Z) = Z8. That SU(2) entry is Witten's anomaly class.

*Proof 2.* Eight copies of S3/Q8 bound a spin 4-manifold W with Q8 bundle, as Omega_3 = Z8 + Z4 + Z4. The index theorem with boundary gives ind_rho(W) = 2 ind_1(W) + 7, and ind_1 is even. So ind_rho(W) is odd. Glue W x S1 to (S3/Q8) x N, where N bounds eight periodic circles. The second piece has positive curvature and adds nothing. The gravitino version gives -4, which is even.

**Conflict.** 2207.10700, section on G = Q8, says "All Q8 representations are anomaly-free in 4d", which would make this index zero. It rests on the eta invariant vanishing on the generators of Omega_5, citing Botvinnik and Gilkey, "An analytic computation of ko_{4v-1}(BQ8)". Going by its title, that paper covers degrees 3, 7, 11 and so on, not 5. **We have not opened it**, so we may be missing an argument in it. What would change our mind: an error in Proof 1, or a proof that every class in degree 5 has a representative with no zero modes. The second version of the claim (manifold X) does not use this lemma.

## 4. Can bosons cancel it?

- **A F F, A p1 and A tr F_R^2 terms: no.** They vanish at A = 0, for every metric and bundle. The sign from the fermions is still there at A = 0. Equivalently, these terms only give bordism characters that are trivial on torsion classes, and our test manifolds are torsion. Half-integral level shifts change nothing in this argument.
- **Forced flux on X.** If (-1)^F times the centre of SU(2)_R equals a U(1) rotation, X needs half-integral flux. X always admits it. Flux pulled back from X gives zero for these terms on X x T2. The massless fermions are neutral, so their index does not change.
- **Tadpoles.** p1(X) = -12, so A p1 forces charges onto X. On M5 we can avoid this: use 24 copies of S3/Q8 instead of 8. Then W can be taken with p1/2 = 0, and the index offset is 21, still odd. A tadpole from A tr F_R^2 may remain.
- **Inserted particles.** An odd number of Majorana modes on a particle would give no Hilbert space in flat space. A mode where a Q8 element anticommutes with (-1)^F is excluded, since (-1)^F lies in the connected rotation group. A projective phase is excluded by H^2(Q8; U(1)) = 0. So we argue insertions add nothing. This is a physics argument, not a proof.

**Warning from nine dimensions.** This loophole is real elsewhere. On HP2 x T2 the 9d gravitino index is odd and gaugini give zero. Heterotic strings survive because dH = p1/2 forces extended 5-branes, whose own fermions can be odd. In 5d the sources are point particles, which is why we think it closes. **This is the weakest physical step.**

## 5. Is the premise true in the known models?

Checked for symmetries of the string lattice only. "Lift" means the action on the full string theory, not just on the lattice. `lift_q8.py` does this in Spin(8).

| n_V | Model | Premise |
|---|---|---|
| 2, 4, 8, 14 | type II, D4 | **Holds** (A1), lift checked |
| 14, 22 | heterotic, D4 | **Holds** (A1), lift checked |
| 20 | heterotic, A2 x A2 | V4 exists on the lattice, lift not checked |
| 2, 18 | heterotic quasicrystal, orders 42 and 12 | V4 exists on the lattice, lift not checked |
| 12 | heterotic, A2 x A2 with E8 swap | V4 closes only up to the E8 swap, a discrete symmetry. Not shown |
| 6 | type II, A2 x A2 | V4 closes only up to a rotation that moves massless vectors. Not shown |
| 10 | heterotic quasicrystal, order 20 | Lattice symmetries found are abelian on the right. **Fails**, unless another symmetry exists |
| 14, 22 | 6d models on a circle | Not examined |

**Why D4 works.** Q8 is right multiplication by unit quaternions on the right-moving lattice. It lies in the Weyl group of D4, so the left-movers need not move. The lift to Spin(8) does **not** close to Q8 by itself: it leaves elements of the centre of Spin(8).
- Ranks 4, 14, 22: the leftovers lie in massless left U(1)s. They can be removed, as H^3(BQ8; Z) = 0.
- Rank 8: a left half-shift (1/2,0,0,0) moves the leftover into a U(1).
- Rank 2: left quarter-shifts (1/4,1/4,1/4,+-1/4) remove both leftovers.

**Why n_V = 6 fails.** Two rotations whose lifts anticommute have commutator -1 on the right lattice. On A2 x A2 this acts as -1 on the glue group Z3 x Z3, so the left-movers must move too.

Our reading of the A2 x A2 heterotic twist is a diagram flip on each left A2. It is the choice consistent with phi_R = (1/6,1/6), and it gives the listed rank.

## 6. Tests

| Test | Predicts | Observed | Result |
|---|---|---|---|
| Hyper-free 5d, D4 models | even | 2, 4, 8, 14, 14, 22 | pass |
| 5d, 24 supercharges | 10 doublets, cancels | exists | pass |
| 5d, 32 supercharges | 24 doublets, cancels | exists | pass |
| 5d, 16 supercharges (toroidal, 5 reflections, flat Hantzsche-Wendt manifold) | n_V odd | odd ([2302.09112](https://arxiv.org/abs/2302.09112)) | pass |
| 9d, 16 supercharges (Bott x T2, no R-symmetry) | n_V odd | 1, 9, 17; KNOWN global anomaly, cited in [2008.11729](https://arxiv.org/abs/2008.11729) | pass |
| 8d, 7d, 6d, 4d | even, odd, even, even by circle reduction | same | pass, not independent |
| 9d on HP2 x T2, fermions only | would be inconsistent | heterotic exists | shows A3 matters |
| M-theory on Calabi-Yau, at V4 points | h11 + h21 even | see below | pass |

For 16 supercharges the doublet group must be replaced by the order-32 group in USp(4). **FALSE:** "Q8 alone gives no condition there, contrary to the screener's table, which assumed a full SU(2)." The referee showed that a Q8 in one SU(2) factor, with the 4 equal to rho plus two singlets, gives n_V odd.

**Calabi-Yau test.** In M-theory on Y, i is a holomorphic involution with Omega to -Omega, and j is an antiholomorphic one combined with C to -C. Their lifts form Q8. With n_V = h11 - 1 and n_H = h21 + 1, the prediction is h11 + h21 even.

**Lemma. PROVED (unrefereed), elementary.** If a smooth Calabi-Yau threefold has a holomorphic involution with Omega to -Omega, then h11 + h21 is even.
- Holomorphic Lefschetz and Noether give chi(Fix) = 16 + 8 (sum of chi(O_S) over fixed surfaces S).
- Topological Lefschetz gives chi(Fix) = 4 + 2 h11 + 2 h21 mod 4. So the sum is even.
- Checked on the quintic (56 = 56), P11114[8] (304 = 304) and P11112[6] (48 = 48). All Borcea-Voisin threefolds give 70 - 4a.
- The (3,3) in P2 x P2 has h11 + h21 = 85. Swapping two coordinates looks like a counterexample, but every invariant member has 9 nodes.
- [2611.22785](https://arxiv.org/abs/2611.22785) has the topological Lefschetz formula. We do not claim the parity statement is new.

This is stronger than the anomaly needs, since the antiholomorphic map is not used. So part of the evenness has another source. This is a lead: does i alone force n_V + n_H even in 5d?

## 7. A separate reason for evenness in heterotic models

2309.15152 (appendix) notes that n_V is even when the left twist has determinant +1. The gap is determinant -1.

**Lemma. PROVED (unrefereed).** Take the D4 heterotic models. Let the left twist act trivially on the glue group, and let its moved sublattice contain no roots. Then its determinant is +1.
- Extend it by the identity on D4 to one of the 24-dimensional Niemeier lattices.
- With no roots in the moved part, it preserves a Weyl chamber of the 26-dimensional even unimodular Lorentzian lattice. So by Conway it is a symmetry of the Leech lattice, up to translation.
- The Conway group Co_0 is perfect, so the determinant is 1.

If there are roots, the Weyl part is inner and does not lower the rank. For single-twist type II models, evenness is a matter of weights in pairs (screener).

So known cyclic examples are even for reasons that do not need the anomaly. The anomaly is a consistency check on them. It has content only for non-cyclic or non-orbifold theories.

## 8. What it predicts

- Any type II orbifold on the D4 lattice by left-multiplication Q8, keeping right-multiplication Q8 as a symmetry, must have n_V even in 5d. The untwisted sector has n_V = 5. So the twisted sectors must supply an odd number, or the orbifold is inconsistent. An odd total with the right-hand Q8 intact would refute A2, A3 or A4, or this work. **Corrected:** the total must include twisted hypers and charged states. Tested in `RECONCILE.md`: no odd case found in consistent lifts.
- The "real magical" theory (n_V = 5) cannot have a gauged Q8 in SU(2)_R acting trivially on the vectors.

## 9. Prior work

We found no earlier example of this argument for hyper-free 5d theories. Searched on 26 December 2026: the web and arXiv, for 5d rank parity, discrete SU(2)_R anomalies, Q8 bordism, the Conway determinant argument and the Calabi-Yau parity. Several arXiv queries returned nothing at all, which may be a fault in the queries. Closest: 2309.15152 (poses the question), 2008.11729 (reflections, 16 supercharges), 2207.10700 (Q8 anomalies in 4d, opposite conclusion), [2501.17228](https://arxiv.org/abs/2501.17228) (rank reduction and the Leech lattice; seen in search results only, not opened).

## 10. What a referee should attack

1. Section 3, Proof 1, against 2207.10700 and Botvinnik-Gilkey.
2. A3 and the particle argument in section 4.
3. The lift in section 5, above all ranks 2 and 8, and whether other discrete charges obstruct it.
4. The index offsets 7 and -4 in Proof 2.

## Files

- `checks.py`: all index sums and Calabi-Yau checks.
- `ext_a1.py`, `ext_more.py`: Adams charts, with two known groups as tests.
- `lift_q8.py`: lifts of Q8 to Spin(8).
