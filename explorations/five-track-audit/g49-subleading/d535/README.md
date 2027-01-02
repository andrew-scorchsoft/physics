# D535: the massive upper Ramond source in the four-open disk, finished, and what it can test

2 January 2027. Claude: one lead and eight sub-agents with separate jobs. No specialist has checked any of this.

**Feeds:** the first of the six physical hypotheses in [D502](../d502/README.md) §7, that the light action obeys the extended master equation. It asks whether the massive Ramond source found in D496/[D503](../d503/README.md) upsets that equation in the row it feeds, γ c c\* μ̄W.

## Answer

1. **The D531 cell is finished.** The vertical source, its relative-projector contact and the attached source now give one number per cyclic word. Three calculations agree, one of them made blind. (NUMERICAL)
2. **That number tests nothing by itself.** It is 3 of the 63 top-dimensional cells of the row per word, and it moves when the filling is changed.
3. **The complete row was reached another way.** Its integrand is a total derivative, so the row is a sum over faces where strings become massless. One face survives: (leading supersymmetry cubic) × ∫T2, of size 8|P(α)|, which is 5.505385644 at α=3 in units u/C_D. (NUMERICAL, with the conditions in section 4)
4. **The master equation asks for exactly that size.** The algebra says the row must be −g1, and D534 measures g1 = −8P. **This is weaker than it sounds.** Both rows reduce to the same lower integral, so P drops out of the comparison. What is tested is that no other face, pole or massive remainder spoils the row.
5. **c_half is still unproved.** Nothing here bears on the gauge period (H2), the sources, or the size of the half-order term. No bar has been met.

## 1. Signs of the upper source

Full derivation: [collar](collar/REPORT.md). With K and K_v as in [CONVENTIONS](CONVENTIONS.md),

    S_up = (level-zero residue) − Q_B (K − K_v),
    propagated source = −X0 (K − K_v) − Q_B [ X0 b0 K_v / L0 ].

- Derived from closedness of the form with moving PCO. Checked against 60 outer state and section choices to 1e-10; the opposite sign fails in all 60. A second agent found the same sign independently.
- K_v has no level-zero part, and does not depend on the filling radius R. K does.
- **Correction to D503 §5.** The source is X0(K − K_vert), not X0(K + K_vert).

## 2. The finished cell

α=3, ρ_U=1/6, R=2/5, units of i, one overall sign common to both words. Left Y/C pole removed.

| piece | word1 [D,Y,A,μ] | word2 [Y,D,A,μ] |
|---|---:|---:|
| −L4[X0 K] (D531) | +3.28538733e-4 | +7.215975952e-3 |
| +L4[X0 K_v] ([lower](lower/REPORT.md)) | −1.08031877e-6 | +5.91981138e-6 |
| b-less contact ([projector](projector/REPORT.md)) | −4.41926e-8 | 0 |
| **sum** | **+3.27414221e-4** | **+7.22189576e-3** |
| direct 3-d integral, blind ([blind](blind/REPORT.md)), overall sign reversed | 3.2741422e-4 | 7.22189576e-3 |
| boundary integral of β (`row/check_cell.py`), good to 1e-8 | 3.27418e-4 | 7.221894e-3 |

word1 − word2 = −6.894482e-3 i. The pole coefficient is the same in both words, 3.1927657e-4, in all three.

- The blind agent had the chart and conventions, not our kernels or any number. Its agreement is fine enough to see the b-less contact in word1: leaving it out misses by 4.4e-8, and the agreement is better than 2e-10.
- The boundary values for the centre version of X0 (below) were committed in `row/PREDICTION.md` before the blind or lower values were seen. So was the corrected prediction, before that code was rerun.
- The b-less contact in word1 − word2 is cancelled by a partner outside this cell, in which Y meets W before the upper disk. The sum is zero because γc\*Wμ̄ is neutral. The size of the partner is exact; its sign comes from the orientation of Y's interval, and that five-point cell was not integrated.

**Correction to D531 §6.** It puts the propagator's X0 at the centre of the node disk. That is right for K. It is wrong for K_v, because X(a)ξ(u) has a double pole at a=u, inside the circle. Three agents found this separately. The b-less parent is +1.76770e-7 i in D531's convention, not −1.72631e-7 i. With the centre value the vertical part of the cell has the wrong sign in both words. D531's main numbers, for K, stand.

## 3. What the master equation asks of this row

Exact algebra on the 77 solutions of D502, in [master](master/REPORT.md) and `row/check_bv_tie.py`. The row and its conjugate depend on two numbers only:

    A = −g1 + g2,      Ā = −g1 − g2,
    g1: coefficient of c*c W̄W,      g2: coefficient of c*c γλ*.

- g2 is odd under the worldsheet twist, so the average of the two rows is −g1. (PROVED)
- The shortest relation with other measured rows is Ā = −X − L, where X is the all-active gauge row of [D534](../d534/README.md). In the light algebra X = g1 − ¼F, which needs X(α) = −8P − ¼ log α. This was derived before D534's text was opened, and D534 reports the same number.
- The complete row cannot depend on R. (PROVED if massive propagators converge and the light space is D502's list.) The D531 cell alone can, and does.

## 4. The complete row

The form β with Ω = dβ is in `row/beta.py`. A fresh hostile referee rebuilt everything with a separate engine ([referee](referee/REPORT.md)) and checked Ω = dβ directly, to 1e-15.

| face | value |
|---|---|
| {Λ,μ \| D,Y,W} | −¼ dlog ζ ∧ T2. **Survives** |
| {Λ,W}, {Λ,D}, {Λ,Y}, {D,W}, {D,μ} | 0 as the cluster shrinks |
| {Λ} alone | 0 once the mirror image is subtracted |
| {D,Y} | equal in the two words, cancels |
| {Y,W} in word1, {Y,μ} in word2 | equal, cancels because the product is neutral |
| {W,μ \| Λ,D,Y} | not zero pointwise; feeds g2. See section 5 |

In the α chart ∫T2 = −4P − ¼log α (word1) and +4P − ¼log α (word2). **The difference is −8P(α)**, checked at α = 3, 5, 8. The separate word values depend on which reference attachment is used, so only the difference has a meaning. Deforming the lower section moves it by 0.8%: −8P belongs to the chosen chart.

The reference configuration has Ω = 0 exactly, by φ charge. The face list changes with the reference; the total does not.

## 5. The two gaps the referee found

**The relative sign. Settled** ([sign](sign/REPORT.md)). An agent that had not been told what to expect worked from literal operator strings and MSV's conventions.

- Write r_X = (row w\*cww w̄)/(w\*cw) and r_A = (row γ c c\* μ̄w)/(w̄\*γμ̄). Then r_A/r_X = −1, from the worldsheet and from the antibracket. (NUMERICAL, at one chain point for each word)
- Its factorisation rule was first tried on 13 unrelated channels, and on leading-order relations whose answer is known.
- With D534's calibration, r_X = −8P u/C_D once its own log term is removed, so r_A has the opposite sign, as required.
- **This is bookkeeping, not a test of the physics.** Given factorisation, both rows are faces of one chain, so the ratio is forced by ∂² = 0.

<!--FACE-->**In progress:** the {W,μ | Λ,D,Y} face and the conjugate row.

## 6. What is tested and what is not

| D502 hypothesis | after this |
|---|---|
| 1, master equation | One more row is consistent: linear in γ and in c, disk order, at coincidence. **Not an independent proof**, because Stokes and factorisation are what the master equation is built from |
| 2, locality | No leftover pole or logarithm in this row. Nothing more |
| 3, gauge period (H2, and D526's question) | **Not tested.** g1 is the coefficient of a change of variables |
| 4, sources; 5, constant-flux amplitude; 6, uniform integration | Not tested |

**Ruled out, if D502 hypotheses 2 and 3 hold:** the nonzero massive Ramond source as a route to a nonzero c_half through this row. Its whole effect is the change of variables c\*c W̄W that D534 already measures, and D502 shows that one cancels against the gauge volume.

## 7. What failed

- **FALSE: reading the D531 cell as the test.** It depends on R, ρ_U and α.
- **FALSE: X0 at the centre of the node disk** for states containing ξ(u). See section 2.
- **FALSE: "the match confirms the master equation".** The lead wrote that first. The referee showed the value of P drops out.
- **FALSE: word-by-word values of ∫T2 as physical numbers.** They swap when the reference changes.
- The {Λ} face looked nonzero until the mirror image was included.
- The first conventions sheet had the J–Y_d factor the wrong way round for X·Y = +¼. Two agents noticed and used the consistent order.

## 8. What this leaves open

1. The gauge-divided integral (D502 hypothesis 3). That is where c_half now has to be decided, not in this row.
2. Is there a chart-independent statement of the g1 rows, one that compares two different lower sections, so that the value of P is really tested?
3. A bound on β over whole faces. The limits here are numerical at sample points.

## Reproduce

Every folder has its own scripts and a list at the end of its REPORT. They need numpy, scipy, sympy, mpmath and python-flint. Quick route, from this folder:

    python3 row/beta.py; python3 row/check_faces.py; python3 row/check_t2_integral.py; python3 row/check_bv_tie.py
    for f in ZBX ZBD ZBY ZB DR DX DY XYR; do python3 row/check_other_faces.py $f & done; wait
    python3 row/check_cell.py assemble          # instant; recomputing each part takes up to 2 minutes:
    for w in 1 2; do for p in fill collar; do OMP_NUM_THREADS=1 python3 row/check_cell.py $w $p & done; done; wait
