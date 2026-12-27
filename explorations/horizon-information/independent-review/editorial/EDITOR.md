# Editor's report on Gravity 24–28

Revision 8bd36e0. I read the five sources, rendered every PDF page, looked up every cited arXiv ID and ran all 26 scripts on a copy. I did not check the proofs, so each recommendation assumes the mathematical referees find them sound.

Paths are relative to `manuscripts/`. MAJOR here means I would not send the paper out until it is fixed.

## Overall view

None of the five is ready to submit. The exterior half of Gravity 27 has a recognisable question and a clean answer, but it is buried behind another paper. Gravity 28 is a well-posed small inverse problem. The other three answer precise questions about tightly specified families and need to say why anyone else would ask. Scope statements are careful. The weak points are titles, order of material and the claimed hierarchy.

## 1. Paper by paper

### G24, clocks: cut to a note

**Good.** The opening worked example (`clocks/body.tex:7-36`) is the best introduction in the set. The access table (60-69) states what each observation assumes. The prior sources for Theorem 1 are credited at once (117).

- **E1. MINOR / CONFIRMED.** The abstract (`clocks/body.tex:2`) hides the simple meaning of the width result. By (7), the laboratory must stay within one Hubble radius of a chosen centre. For C=1 the trapped candidate is itself locally de Sitter (231).
- **E2. MINOR / CONFIRMED.** "Requires constant spacetime curvature" is presented in the abstract as a finding, but line 117 says it follows from published identities.
- **E3. MINOR / CONFIRMED.** Section 8 (333-367) has a different observer and domain, as line 367 says, and the abstract does not mention it. Remove it.

*Readers:* a few specialists in trapping. *Venue:* a short note in General Relativity and Gravitation (GRG) or Classical and Quantum Gravity (CQG). At 12 pages it might be declined without review.

### G25, magnetic: tighten and refocus

**Good.** Section 1.2 (45-50) is a model novelty statement: it says what is known, from which equation, and what is asked here.

- **E4. MINOR / CONFIRMED.** The title and abstract line 2 ask how long "a magnetic black hole" can imitate expansion. The theorem covers one exact quadratic lapse, one congruence and a constitutive law built backwards from that lapse (Lemma 2). The abstract never says so.
- **E5. MINOR / CONFIRMED.** At zero cosmological constant the answer is a factor below 3, about 1.1 e-folds. The factor appears only in the box (11). Put it in the abstract.
- **E6. MINOR / CONFIRMED.** Theorem 1 assumes "(1)–(6)" (81), scattered over two pages. List the hypotheses in the theorem.
- **E7. MINOR / UNRESOLVED.** Sections 5–6 (mass increment, clock-time loss) are a second result.

*Readers:* the nonlinear electrodynamics black-hole community. *Venue:* Physical Review D or CQG. Likely to be sent out.

### G26, records: a short paper after reframing

**Good.** It has one question, one threshold and one criterion, with a table readers can recompute. It is careful that an event horizon is fixed by its future (47).

- **E8. MAJOR / CONFIRMED (presentation).** There is no statement of what is new and no related-work section. Only `records/search.md` explains how it relates to Hayward–Shiromizu–Nakao and to earlier Vaidya work.
- **E9. MINOR / CONFIRMED.** The abstract (2) lists affine labels, metric *and* stress pullback as if they were three agreements. Line 13 concedes that in spherical symmetry the area function already fixes the generator stress. The match is of one concave function.
- **E10. MINOR / CONFIRMED.** No scale is given for "price". With G=c=1, `m_v` is in units of c³/G ≈ 4×10³⁵ kg/s. The y_b=2.8 row (239) therefore means about 7×10⁴ solar masses per second. The hole is also of cosmological size.
- **E11. MINOR / CONFIRMED.** "Record" and "Which measurement distinguishes them?" (7, 89) suggest an observer. No one can hold one for an event horizon. That caveat waits until line 274.

*Readers:* specialists in horizons with positive Λ. *Venue:* CQG or GRG.

### G27, pulses: split

**Good.** The two-constant result is memorable, the endpoint table (`numerics.tex:8-23`) shows the limits being approached, and line 23 defines absorption exactly. Lines 376-378 credit earlier methods fairly.

- **E12. MAJOR / CONFIRMED.** The title and the first abstract paragraph promise Schwarzschild absorption. Theorem 1 is instead an interior delay bound in a special scalar-map theory with W=e^{-χ}(3−cos2χ+sin2χ). The advertised results are Proposition 8 and Theorem 9 on pages 11–14, after five sections the reader does not need.
- **E13. MAJOR / CONFIRMED.** These are two papers. They have different spacetimes, matter and audiences. The exterior part uses the massless field equations and a Schwarzschild version of Lemma 3, both restated at `body.tex:314-321`. It uses nothing from Sections 4–5.
- **E14. MINOR / CONFIRMED.** Proposition 6 (the polynomial bound) is superseded by Proposition 8. Numerically, for 10⁻⁴≤d/r_h≤10⁵, Proposition 8 is stronger throughout, and its sign condition holds in both settings used (`positive.tex:4-6`). The table at `body.tex:339-344` still tests the weaker one: at T=60 it prints 6.94×10⁻⁵, where Proposition 8 gives 2.48×10⁻³. Keep the radial estimate that Theorem 9 needs, as a lemma.
- **E15. MINOR / CONFIRMED.** The constants are realised in the small-amplitude limit and come from an operator on *fixed* Schwarzschild. The abstract mentions this late and obliquely. State it first.
- **E16. MINOR / CONFIRMED.** Symbols are reused within the paper. `h` is a potential (`body.tex:42`) and a time integral (`positive.tex:34`). `C` is a constant, a collar function (`body.tex:16`) and a norm (`polynomial.tex:28`).

*Exterior paper:* mathematical relativists would read it. I would send it to review at Annales Henri Poincaré, Letters in Mathematical Physics or CQG. *Interior part:* not yet. It leaves its motivating question, the gradient at the encounter, open (384).

### G28, signals: recast as a standalone paper

**Good.** The protocol is stated before the theorem (58-62). The calibration paragraph (218-220) explains why the result is not vacuous.

- **E17. MAJOR / CONFIRMED.** The title, "Which measurements determine trapping in spherical spacetime?", promises a classification. The paper analyses one protocol: known radial metric, supplied normalised Hessian, and control of both past null edges. The abstract does not make the last plain.
- **E18. MINOR / CONFIRMED.** "The sphere is certified future trapped" (74) needs a value for C. None is given. Say "would be certified, given an explicit C".

*Readers:* people in inverse problems for waves. *Venue:* Inverse Problems or CQG. Likely to be sent out.

## 2. Separation

**E19. MAJOR / CONFIRMED: G28 is not a parent.** Its proof cites none of the others, and its bibliography says "Used for examples only" (`signals/body.tex:239`). Section 6 could be deleted without affecting any theorem. "Four independent papers and one synthesis" (`README.md:3`) is wrong.

**E20. MAJOR / CONFIRMED: undisclosed overlap between G24 and G25.** Both use f=α²−H²(b−R)² with α²+b²<1 (H=1), the same change to clock coordinates, and the same signal and angular-distance formulas (`clocks/body.tex:282-318`; `magnetic/body.tex:17-43`). G25's long family also fits any compact rectangle (`magnetic/body.tex:192`), close to G24's Theorem 4 but with a cosmological exterior. Neither paper cites the other. A journal could call this duplication.

**Recommended set**

| Now | Do |
| --- | --- |
| G24 | Note of about 6 pages: Theorems 1–2 and Proposition 3. Drop Section 8. Keep Theorem 4 here and have G25 cite it. |
| G25 | Keep the duration and threshold results. Move Sections 5–6 to a follow-up. |
| G26 | Short paper, reframed as in edits 6 and 7. |
| G27 exterior | Lead paper: Propositions 5, 7 and 8, Theorem 9 and the numerics. |
| G27 interior | Hold as a repository note until the encounter gradient is settled. |
| G28 | Independent paper. Delete or shorten Section 6. |

**E21. MINOR / CONFIRMED: self-citations.** The links in `[companions]` and `[notes]` open today and the named files exist. Both point to a working branch, `research/horizon-observables`, and will break when it is deleted. `[companions]` groups four papers under a title none of them has, so the text never says which is meant. Cite each paper separately, by release or DOI.

## 3. Wording that overstates

I found no overclaim about holography, cosmology or quantum gravity. `README.md:25`, `clocks/body.tex:401` and `signals/body.tex:230` disclaim them well. The excess is in what an *observer* can do. See also E11 and E18.

| Where | Text | Problem (all MINOR / CONFIRMED) |
| --- | --- | --- |
| `README.md:1` | "What can an observer infer about a horizon?" | G28 says its tests "do not locate a global event horizon". G26 assumes no real observation. |
| `README.md:13` | "precisely when the final radius is below 1/√Λ" | Ambiguous. It is the last *recorded* radius. |
| `README.md:23` | "Gravity 27 asks what sending a signal does to the geometry" | True of the interior half only. |
| `clocks/body.tex:122` | "stronger experiment" | The extra datum is a supplied operator, not a measurement (67). |

## 4. Reproducibility

**Good.** All 26 scripts exist, run with exit code 0 and take under 30 seconds in total. The README count is right. Their output matches the tables in G25–G27 and the quoted figures in G24 and G28, apart from the last digit of two grid-change entries in G27. The papers rightly say that numerics do not certify the inequalities.

- **E22. MINOR / CONFIRMED.** "Independent checks" (`clocks/body.tex:389`) and "An independent mass balance check" (`pulses/body.tex:331`) are the project's own scripts. Rename them "Numerical checks".
- **E23. MINOR / CONFIRMED.** No script tests a nonlinear approach to π² or 4k². `inverse_check.py` is linear, and the nonlinear run reports a fraction of 0.062 at T=60, against 2.5×10⁻³ from Proposition 8. A nonlinear run with the near-optimal profile is the obvious missing check.
- **E24. EDITORIAL / CONFIRMED.** Only G24 and G26 give commands. G27 names its main script only in the bibliography. I could not rebuild the PDFs (no TeX here).

**Layout and references.** All citations and cross-references resolve, and every cited arXiv title matches its record. Forced page breaks (11 in `clocks/body.tex`, 8 in `records/body.tex`) leave many pages a quarter to a third empty, and G24's last page holds only references. G25, G26 and G27 have no figure, though each needs a causal diagram. Journal references and years are missing. So are affiliation, keywords and a full statement of AI use. (EDITORIAL / CONFIRMED.)

## 5. The ten most valuable edits, in order

1. **Split G27** at `pulses/body.tex:270`. Put the Schwarzschild problem first and make the two constants Theorem 1.
2. **Rewrite the G27 abstract** (`pulses/body.tex:2`): "A Schwarzschild black hole of radius r_h is hit by a spherical massless scalar pulse. We find the infimum of the fraction of the incident energy added to its marginal mass by advanced time d. If the field may continue past d, the self-gravitating infimum equals that of a linear problem on fixed Schwarzschild and behaves as π²(r_h/d)² for long windows. If the field must vanish by d, the constant is 4k², with tan k=k."
3. **Retitle G28** (`signals/manuscript.tex:9,42`): "Recovering both null expansions of a marked sphere from two controlled wave readings". Add to the abstract: "We assume control of the field on both past null edges of a small diamond, which one exterior may not provide."
4. **Drop the parent claim** (`README.md:3`): "Five separate papers on trapping, horizons and what local data determine".
5. **Disclose the G24/G25 overlap** at `magnetic/body.tex:46`: "The same lapse and clock coordinates are used in Ward (Gravity 24), Section 7. Here we ask which magnetic laws can support it."
6. **Add a novelty paragraph to G26** after `records/body.tex:13`: "The area limit is due to Hayward, Shiromizu and Nakao, and the Vaidya–de Sitter causal structure is known. We add an affine reconstruction, a necessary and sufficient condition on the future accretion rate, and its behaviour near the limit. We found no earlier example in a search dated 27 December 2026."
7. **Say what G26 matches** (`records/body.tex:2`): "In spherical symmetry this amounts to matching one area function of affine parameter." Add at line 7: "No observer can collect this record. It is a statement about which geometry the data determine."
8. **Use Proposition 8 in the table** at `pulses/body.tex:339-348` and demote Proposition 6 to a lemma.
9. **Cut G24 to a note.** Remove lines 333-367 and say in the abstract: "The laboratory must fit within one Hubble radius of a chosen centre."
10. **Give physical scales**: 1.1 e-folds in the G25 abstract, and rates in units of c³/G at `records/body.tex:245`. Add causal diagrams to G25–G27.
