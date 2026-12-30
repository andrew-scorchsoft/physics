# Final referee: the theorem for the empty solution

**30 December 2026. A fresh AI agent (Claude), told to break it. No specialist has checked this.**

**I couldn't break the theorem.** The −4.45 margin and the verdict table stand. Some wording needs changing.

| Item | Verdict |
| --- | --- |
| 1. Shared assumptions | **PASS**, with a new outside check away from the symmetric point |
| 2. Physical mode | **PASS** |
| 3. Scope | **PASS**, once "no branes or other sources" is added |
| 4. Second proof | **PASS WITH CHANGES.** Sound, but the text skips two steps |
| 5. Wording | **PASS WITH CHANGES** |

## 1. Shared assumptions

[My program](checks/f1/coords11d.py) puts the metric and flux in explicit coordinates and differentiates the full nonlinear equations numerically. It uses no linearised formula, and no formula for the curve, fluxes or constraints. Everything here is NUMERICAL.

**A known spectrum, with no Kähler–Einstein metric.** AdS₅ × CP² × T² is dual to AdS₅ × S⁵. Before running it, I wrote down the masses expected in the 8: −4, 0, 0, 12, 12, 12, 32, 32, 32, 60 ([cp2t2.py](checks/f1/cp2t2.py)). The program gave exactly those ten. The mass formulas come from hep-th/9806074 and hep-th/9905111, which I opened. I worked out which 8s occur myself.

**The flag space.** There are 15 modes at every point tried. The lowest are:

| p1 | p2 | (3.2017, 1.3986) | (2, 2) | (4, 4) |
| --- | --- | --- | --- | --- |
| −5.95515365 | −6.77358791 | −4.45275812 | −4.46737588 | −5.95650117 |

**The determinant.** The product of the 12 masses agrees with the paper's ρ_s(u), for both values of s, at seven values of u, to 2 × 10⁻⁷ or better. I also rederived [step 1](checks/f1/step1.py) and redid both sign tests in whole numbers.

**Could a wrong coefficient sink it?** No.

- **Size of the G² term:** no effect. G∧G drops out, so rescaling G absorbs it. The wrong sign would make 1/L² negative.
- **Ratio of 1/12 to 1/144:** the equations would contradict each other. With 1/144 raised by 10%, only 3 of the 15 modes still solve them all, and the unstable one isn't among them. The action R − G²/48, read in hep-th/9803061, fixes the ratio.
- **Chern–Simons term:** no effect. The masses at p1 are the same with its coefficient at 0, 1 or 5. The c_npq equation has three internal legs, and G∧δG has at least four.

## 2. Is the mode physical?

- **Gauge.** With no gauge fixed there are 50 unknowns, including h_μm and c_μnp. There are 20 null directions at an ordinary mass and 21 at the unstable one, at p1 and at the worst point. The extra one isn't gauge.
- **Kinetic sign.** I reduced the action by hand: −¼|∂h|² − (1/12)(∂ tr h)² − (1/12)|∂c|². That's healthy. In this form, modes with different masses come out orthogonal to about 10⁻⁷. With either relative coefficient changed, they overlap by 0.2 to 0.3.
- **Reality.** The 8 is real, and so are the equations and all the masses found.
- **Counting.** The program finds 15 modes, and h_μν = −⅓g_μν h, without being told either. One bad mode is enough for the theorem, so a miscount elsewhere couldn't rescue it.
- **Growth.** Ishibashi and Wald (hep-th/0402184, opened) show that below −4 the energy operator is unbounded below for every self-adjoint boundary condition.

## 3. Scope

The classification holds.

- The three root planes are inequivalent and none has zero weight, so there are no invariant one-forms or off-diagonal terms, even when sizes coincide.
- AdS₅-invariant forms have degree 0 or 5, so G is internal. Reversing orientation only flips G.
- The Einstein equations always fix the f_a². One f = 0 does no harm.
- u = 48 gives infinite e₃. u = 26 and 5 − 22e₂ = 0 give e₃ = 0. None is a metric. The sign tests cover both end points and u = ∞.

## 4. Second proof

A quotient bounds an eigenvalue only if the operator also *keeps* the constraints. And the exact symmetry was checked on the 12 modes, so the trial must lie among them. It does. The proof also reuses steps 1 and 2. I reran the whole-number step, but not the calculation of the quotient, which T1 checked.

## 5. Exact changes

**manuscript.tex, required**

1. *Second proof.* Replace "The operator above" up to "is the operator." with: "On the 12 modes of step~2 the operator $\mathcal O$ is symmetric in a positive inner product and keeps the constraints. So any non-zero fluctuation $v$ among them that obeys the constraints gives an upper limit on the lowest $m^2$, through its quotient $\langle v,\mathcal Ov\rangle/\langle v,v\rangle$."
2. *Same paragraph.* Replace "It stays below $-4.07$ on both pieces, which whole-number arithmetic confirms" with "Computer algebra gives the quotients, and whole-number arithmetic then shows that they stay below $-4.07$ on both pieces". Replace "That proves" with "With steps~1 and~2, that proves".
3. *Theorem.* After "eleven-dimensional supergravity" add ", with no branes or other sources,".
4. *Abstract.* Replace "one $12\times12$ determinant" with "one $12\times12$ matrix and its determinant". The operator's symmetry is a computer check too.
5. *End of step 4.* Replace "The matrix and its determinant need" with "The matrix, its symmetry and its determinant need".

**manuscript.tex, recommended**

6. *Section 2.* After "and grows" add ", whatever energy-conserving boundary condition is used at infinity", citing hep-th/0402184.
7. *Section 2.* "Matches one on $\CP^3$" could mean the same space. Replace with "has the same form as one on a different space, a stretched $\CP^3$,".
8. *How this was made.* Add: "A last referee evaluated the full nonlinear equations in coordinates. The program reproduced known $\AdS_5\times S^5$ masses through $\CP^2\times T^2$, and then our masses at several points of the family."

**README.md here, required**

9. Replace "The outside check on the equations is Martin and Reall's formula, and that only covers one point of the family." with "There are two outside checks on the equations. Martin and Reall's formula covers one point of the family, and the known AdS₅ × S⁵ masses test them on CP² × T² (F1)."
10. Replace "says that for these spaces" with "says that for the flag space at its symmetric point". The quotation is only about that point.

**TRIAL.md, required**

11. Replace "The outside check on those is Martin and Reall's formula at the symmetric point." with "The outside checks on those are Martin and Reall's formula at the symmetric point, and the AdS₅ × S⁵ masses (F1)."

**Verdict table.** PASS is right for the theorem and for −4.45. PASS WITH QUALIFICATIONS fits novelty as recorded, but I ran no new search.

## What I didn't check

- The determinant's expansion as a proof. My agreement is numerical, at seven values of u.
- The exact interval around −4.45275812.
- The **1**, **10** and **27**, the other spaces, the dualities and the wall.
- Anything beyond classical supergravity.

Code: [checks/f1](checks/f1), with [output](checks/f1/output). Run `sh run_all.sh`.
