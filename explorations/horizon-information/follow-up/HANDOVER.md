# Horizon follow-up · 27 December 2026

Base 5397de9, after [#51](https://github.com/andrew-scorchsoft/physics/pull/51) merged at 22f1e23. No intervening changes to the five manuscripts on that main. Claim 905b117 on research/horizon-fixed-load. Leave the independent review and all v1 sources intact. No observational predictions or external contacts.

## Checkpoint 1 · Read before using the old claims

The [independent AI findings at f85eb4b](https://github.com/andrew-scorchsoft/physics/blob/f85eb4b4735f17dc700acdcb3735d3554a93bb11/explorations/horizon-information/independent-review/FINDINGS.md) predate this work. No theorem refuted in its literal class. The following qualifications govern this round.

* **G26 §3–4.** We require a single regular ingoing chart on the whole record, with future-increasing advanced time and strictly negative transverse expansion at the initial cut. Thus $C=-R_0^2\theta_n(0)>0$. This follows within the chart from $C=2R_0/v'_0$, but is a physical restriction absent from the intrinsic record. A white-hole extension with a sign change is outside the optimisation. No need to assume regular-centre formation. Keep Kodama time and the same positive cosmological constant. Distinguish flux starting at an intermediate cut from flux starting at the last cut.
* **G27 §6.** [de Cesare and Oliveri, (3.12), (3.14), (4.1)–(4.2)](https://arxiv.org/pdf/2305.04970) already predict the derivative quotient for slowly varying profiles in perturbation theory. They give the factor $4r_h^2$ after division by incident flux. This does not justify uniform optimisation over variable profiles with abrupt ends. The nonlinear comparison and attainability are the tests. The [blind lag analysis](https://github.com/andrew-scorchsoft/physics/blob/f85eb4b4735f17dc700acdcb3735d3554a93bb11/explorations/horizon-information/independent-review/blind/B4-eventual-absorption.md) has priority here for the two delayed linear limits. Its nonlinear extension was open. Neither a same-time fraction nor a fixed lag measures all future absorption.
* **G24–25, G28.** Do not repackage de Sitter geometry, the pressure inequality or differentiation rates as discoveries. [Haimovich et al., Thm 1](https://arxiv.org/pdf/2106.05320) already describe the three differentiation regimes on a uniform grid. The review's G28 F3 notes the generic recovery of slopes by commuting the Hessian system. Seek actual degeneracies. Angular curvature or extra radius data may separate them. G28 is a local inverse experiment, not a deduction from the other papers.

## Decisions and tests set before derivations

| ID | Minimum useful result | Strong target and failure test |
|---|---|---|
| D81 | Nonlinear lower bound after the input stops | Match at **exact** fixed energy for free and returning radiation, including delayed readout. Fixed-duration small-data limits do not count. |
| D84 | Scalar uniqueness, or an explicit pair in one action | Match the whole local G28 packet and vary the sign with the couplings fixed. Two assigned stresses do not count. Distinguish fixed exterior. |
| D82 | Compute the one-source response rank for a specified spacetime | Uniform conditioning with finite incoming energy. Check whether the traces could actually be calibrated without knowing the target. |
| D83 | Identify which retimed products have a bound | A coupled one-exterior encounter. Avoid quietly inserting independent interior data or dropping high frequencies from an energy class. |
| D85 | Compare the dust family with arbitrary admissible records | Optimise over missing slopes too. Try a last-moment change of slope before claiming positive cost. |
| D86 | Find an earlier obstruction at bounded rate of change | Give an exact control test. Include the cost of stopping, matching the initial jet and smooth, subextreme final stationarity. |

Search records, final status and further checkpoints follow below.
## Checkpoint 2 · Independent calculations

The pre-proof searches are in [scalar pulses](prior81.md), [matter and sources](prior84.md), [finite cuts and caps](prior85.md). Read [the extra programme questions](connections.md) as proposals only. D81 has a [fixed-sphere construction](absorption/proof.tex) at 0f3fcfe and an [independent moving-sphere calculation](second-route.md) with the same terminal penalty. Use the former for review. For the latter, treat the moving-coordinate existence details as supporting notes only. D84 includes the ordinary positive-target example, a separate constrained extension and an expanding reference. D82's response matrix holds the induced incoming traces fixed during prediction. D85–86 start with the explicit sign assumption above. The files on this branch are working arguments pending the checks recorded below. D83 is testing unequal pulse sizes using a controlled near-horizon trace and an actual one-exterior preparation.

## Checkpoint 3 · Results and priority for the next session

D81–86 are complete in their registered scopes. See [the results and reproduction guide](README.md) and [proposed manuscript passages](revisions.md). R233–238 and N129–134 follow the order D81 through D86. Gravity 29 and 30 are review drafts. The six results do not need six papers. All verification here was by AI or code. The branch leaves Gravity 24–28 and the independent review unchanged.

[PR 56](https://github.com/andrew-scorchsoft/physics/pull/56) merged the review. We also checked the separate [revisions through d96dfad](https://github.com/andrew-scorchsoft/physics/blob/d96dfad725f3685ee08d28e653d1cfa61c63bbd0/explorations/horizon-information/independent-review/REPAIRS.md). G24 absorbs the main radial points of G25 and G28. G26 now states the sign explicitly. Its Vaidya argument needs zero mixed matter stress after subtracting the vacuum term. G27 v2 gives the endpoint limits under a ceiling and a uniform transfer lemma, both credited in G29. R232 belongs to that work. Use the pinned G27 v1 references when consulting old proofs because the delay argument moved. The hashes in [the final report](final-referee.md) refer to the checked sources at [8bc1df0](https://github.com/andrew-scorchsoft/physics/tree/8bc1df03f2a024e99b0cc5fcf325807af25f10b8/explorations/horizon-information/follow-up). The later G30 bibliography pointer and G29 introductory attribution change no proof. The G30 text before the bibliography and both G29 theorem and proof files were compared byte for byte.

1. Read the active-work list before claiming a follow-up. D95 is the sharp settled-mass question, distinct from D92. Estimate the fraction of the distant outgoing energy capable of returning, with constants uniform in duration. The current bounded-lag continuation cannot be iterated indefinitely with a fixed error.
2. D96 has the greatest physical upside. A uniform domain for an infalling geodesic and a regular frame are prerequisites. The growth of a scalar curvature peak alone does not answer the detector question. A separate solution of the full characteristic problem would be valuable.
3. D97 and D98 remain preliminary research proposals. Check the closest candidate papers again before any proof. For D97 test the rank before the variance, and the variance before any claim of single-sample recovery. See [connections](connections.md).
4. Before integrating concurrent branches, check the number ranges against all active work, preserve unrelated TOML entries, regenerate pages and rerun the repository checks. Recheck the repaired G26 and G27 versions if they change. Do not promote a search result to a claim of priority.

## Integration checkpoint

[PR 57](https://github.com/andrew-scorchsoft/physics/pull/57) landed on main at fd29fb6 during the preparation of [draft PR 58](https://github.com/andrew-scorchsoft/physics/pull/58). This incorporates the repairs discussed above. The branch was brought up to date by retaining the repaired sources and registry entries and regenerating the conflicting index pages. For review start with Gravity 29's exact-energy upper bound and Gravity 30's uniform continuation to the crossing. This follow-up remains separate from the independent review.
