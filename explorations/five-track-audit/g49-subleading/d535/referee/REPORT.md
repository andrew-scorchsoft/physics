# Hostile referee report: the complete massive row reduced to its massless faces

2 January 2027. Claude sub-agent, told to break the claim. No specialist has checked this.

All numbers below come from a separate engine (`engine.py`, `t2engine.py`) written for this report. It uses product formulas, a literal point-split of every ∂c, ∂ξ and e^{2φ} branch at 230 digits, antighosts as residues, and no determinants. Nothing is imported from `../row`.

## Verdicts

| item | verdict |
|---|---|
| (1) exactness | **HOLDS.** Stronger than claimed: Ω = +dβ on the full space, PCO motion included |
| (2) surviving face | **HOLDS WITH CONDITIONS** (A, B below) |
| (3) T2 integral | **HOLDS** for the difference. The separate word values depend on the reference |
| (4) match to −g1 | **HOLDS WITH CONDITIONS.** The size matches. The sign is not fixed in the files, and the "confirmation" is mostly the same Stokes theorem used twice |
| (5) single cell is chart dependent | **HOLDS** |

No number in the claim was found to be wrong. The overstatement is in (4).

## (1) Exactness

- `beta.py` never evaluates Ω, so the row folder asserted Ω = ±dβ without testing it. I built Ω with all PCO branches (two e^{2φ} plus c∂ξ, one e^{2φ} plus a matter pair) and the dp∂ξ terms, and differentiated β. At two random points, with every puncture, log a_D and all three PCOs moving, Ω/dβ = 1 to 1e-15. NUMERICAL (`check_exact.py`). The matter-pair function was derived again from the 4 ND and 6 DD directions.
- **Vertical segments cost nothing.** β has no dp component, because two ξ insertions leave too little φ charge. PROVED by charge counting.
- **PCO order.** All orders and relabellings tested agree. No jump arises when the order changes.
- **Collisions.** β has a double pole when two PCOs meet and a simple pole when a PCO meets D. It is a single-valued rational function, so going round such a point changes nothing. A section must still avoid them.
- **Reference.** Ω vanishes with the PCOs on Ȳ, Y, W. The reason is exact: X·W has no component of φ charge −1, which is what the disk needs. The argument is local, so it holds near degenerations too. Checked at generic points and next to Y–μ.
- "All closed cochains exact" is **not** used here. It enters only in (4).

## (2) Faces

There are 12 codimension-one faces per word: {Λ} (four edges), {Λ,one open} (four), {two neighbouring opens} (four). All are on the list. A disk with one closed insertion has no closed-string degeneration.

| face | referee result |
|---|---|
| {Λ,μ} | β → −0.2500000 dlog ζ ∧ T2 |
| {Λ,W}, {Λ,D}, {Λ,Y}, {D,μ}, {D,W} | vanish as the cluster shrinks |
| {Λ} | one image 1.04, image difference falls to 8e-6 |
| {D,Y} | equal in the two words to 1e-5 |
| {Y,W} against {Y,μ} | equal to 1e-6 |
| {W,μ} | **not zero**; see B |

- **Absolute factor.** The elementary disk ⟨Λ μ W̄\*⟩ from the same engine is +¼ dlog ζ. So the face is exactly minus (leading cubic) ∧ T2. Both mirror halves make one closed ζ contour in each, so 2πi and the factor 2 cancel in the ratio. There is no double counting: the two sides of this neck are W̄\* and W̄.
- **Gap in `check_other_faces.py`, now closed.** When D sits in the cluster, the script drops d log a_D along the face. It also never lets the node frame rescale. Both really occur. With only one of the two changed the faces look nonzero (my first runs gave 0.05 and 0.2). With a consistent rescaling they vanish, or cancel, as claimed.
- **Corners.** The factor −¼ is uniform when Y meets W inside the lower disk, with the two sizes in either order. The {D,Y} corner has the same 1/r pole in both words at the same r, so no finite constant survives.

**Condition A: the face list depends on the reference.** Attach the third PCO to μ instead of W. Ω(ref) is still zero, but β changes by a closed form and T2 changes pointwise. By Stokes that closed form also puts a dlog ζ ∧ dlog a_D term on {Λ,W}. I did not integrate that term; the unchanged total below implies it cancels. Only the signed total has a meaning.

**Condition B: {W,μ | Λ,D,Y}.** The row scripts never evaluate this face. It is nonzero pointwise.
- I find it even under exchange of W and μ inside the cluster (+1.00000002). With reflection z→−z̄, the relative sign of the mirror image and the face orientation, this makes the two words cancel, **if** the pure section [Λ,D,Y;·] is reflection symmetric.
- No such section was written down. Without it the single row is −g1+g2, and only the average with the conjugate row is −g1.
- The conjugate row was not computed. It must be quoted as "by symmetry".

## (3) T2 integral

I rebuilt the chart by plumbing SWY B.1 cubics and integrated my own T2 (`check_t2_chain.py`).

| case | word1 | word2 | difference / (−8P) |
|---|---:|---:|---:|
| α=3 | 2.4780396 | −3.0273458 | 0.99999995 |
| α=5 | 6.5018480 | −7.3065669 | 0.999999999 |
| α=3, third PCO on μ side | 3.0273459 | −2.4780397 | 0.999999997 |
| α=3, compact stub deformed | 2.4553731 | −3.0046792 | 0.9918 |

- The formulas −4P−¼log α and +4P−¼log α hold for the stated reference. With the other one the log and the pole −1/8 change sign in both words. Do not quote the word values as meaningful.
- The sewing radii agree: after moving D to 0 and W to 1, both words have a_D = 4r/[α(1−r²)] on the left neck.
- **word1−word2 is right.** In the frame D=0, W=1, μ=∞ both words lie on one line in y with one orientation, and t runs backwards in word2. The absent c\*cc coupling of U(1) requires the same sign, and the {D,Y} face shows it. Only D(−1) edges carry this c, so there are no other orderings.
- The last line shows that −8P is a property of the chosen lower section, not an invariant.

## (4) What the match tests

**Size.** HOLDS. Row / leading cubic has modulus |∫T2| = 8|P|.

**Circularity.** D534's surviving edge is (W dx+V dlog a_0)/4, the same T2 on the same lower chain with the same ¼. So both sides are (leading cubic) × ∫T2. The value of P, the lower chart and the lower PCOs drop out of the comparison. Put the lower PCOs on Y and W and it reads 0 = 0.

What it does test:
- that no other face contributes, including the level-zero Ramond residue, which X₀ must kill;
- that γμ̄W̄\* and w\*cw couple to the same lower object with the same factor;
- with the exact algebra, that no massive-Ramond remainder survives in this row.

That is a real check of the bookkeeping and of factorisation. It is **not an independent numerical test of the master equation**: closure, Stokes and factorisation are the ingredients from which MSV derive that equation. "H1 is verified at disk order in this row, for sections meeting condition B, up to the sign below" is supported. "Confirmed" without those words is not.

**Sign.** NOT FIXED. My literal signs are Ω=+dβ, face = −(cubic)∧T2, ∫T2=+5.505. To get a signed action row one still needs the outward orientation of the face, the extraction signs of c, c\*, γ, μ̄, W, and the antibracket sign. `CONVENTIONS.md` strips one overall phase and nothing in `row/` restores it. D534's calibration fixes the all-active row, not this one. `check_bv_tie.py` proves the algebraic relation but contains no string sign. The general identity would force the sign, but using it assumes what is being tested. A calibration needs a second term of known sign in the same literal correlator.

**H2, fluxes, c_half:** nothing follows. Agreed.

## (5) The single cell

HOLDS. D531 itself moves from −0.00033 i, −0.0072 i at R=0.4 to +0.0016 i, −0.0206 i at R=0.6. The complete row cannot depend on R, by (1). The cell is still a useful check of code against the Stokes prediction. It says nothing about the master equation.

## What failed or remains unproved

1. Sign of (4): unproved.
2. A reflection-symmetric pure section [Λ,D,Y;·]: assumed, not built. The conjugate row was not computed.
3. Face limits are NUMERICAL at sample points, with counting arguments. There is no uniform bound over whole faces; I tested one corner type in two regimes.
4. The absence of light poles in the Ramond necks (b₀X₀P₀=0) is taken from D474. I did not derive it again.
5. That all weight-six closed cochains are exact, and that the light space is exactly the D502 list, is taken from D502. It enters g1, not the string calculation.
6. My attempts that failed to break the claim: a nonzero {D,W} and {Λ,D} face (FALSE: inconsistent rescaling of the node), a nonzero {Λ,W} face (FALSE: I had let the lower a_D vary with the upper modulus), and doubling of the {W,μ} face (FALSE: I had dropped the orientation reversal of z→−z̄).

## Suggested wording

"At disk order, for a lower section common to both rows and a reflection-symmetric pure upper section, the γcc\*μ̄W row equals in size the value −g1 that the extended master equation requires. Both reduce to the same lower transgression, so this checks factorisation and the absence of other faces, not the number P. The relative sign has not been calibrated."

## Reproduce

Needs python-flint and numpy. Run side by side; the longest takes about 75 s.

    python3 -B check_exact.py 1 ; python3 -B check_exact.py 2
    python3 -B check_face.py ; python3 -B check_regular.py
    for f in ZBX ZBY ZBD DX DR ZB DY XYR XR; do python3 -B check_zero_faces.py $f & done; wait
    python3 -B check_t2_chain.py 3 14 ; python3 -B check_t2_chain.py 5 30
    python3 -B check_t2_chain.py 3 16 YN ; python3 -B check_t2_chain.py 3 16 YX 1.0
