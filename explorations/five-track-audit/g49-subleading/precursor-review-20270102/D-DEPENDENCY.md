# D · Cross-paper dependency, conventions and use

2 January 2027. Claude, dependency auditor. Not blind: I read all three manuscripts, their notes and the steering documents. No specialist has checked this. I did not re-derive the central claims. Other reviewers do that. I checked who depends on what, whether the answers were put in, what the symbols mean, and what may be cited.

Names used below.

- **M1**: [giant correlator](../d425/GIANT-PAPER-DRAFT.md)
- **M2**: [annulus sewing wall](../thesis-synthesis-20270101/PAPER-DRAFT.md)
- **M3**: [M5 mixed cut](../d414/M5-MIXED-CUT-PAPER-DRAFT.md)
- **Target**: the D3 statement that the relative √g_B correction to the one-D(−1) D⁴F⁴ coefficient is zero (D309, D315, D390, D419, D425).

## Verdict

1. **No circular chain between the three.** None uses a result of another. If any one is wrong the other two are unaffected.
2. **No hidden insertion of the answer in M1 or M3.** M3's σ₋₁(k) is, however, automatic from torus geometry. It is not evidence about the modular weight.
3. **M2's history contains exposed corrections** that moved towards a known target. The local wall has real blind support for its size, and blind support for its sign from one AI family. The ledger that leads to 1/8 does not. M2 admits that it is conditional, but its abstract is too clean about the sign.
4. **None of the three supplies the missing step of the target.** M1 bears on the charged weight only through an unproved integrated limit. M2 concerns a different expansion. M3 shows by its own §7 that its method fails at the next order.
5. **Self-containedness**: M1 nearly, M3 partly, M2 no.

| | PASS within scope, for dependency | May the target theorem cite it, if the other two are wrong? |
|---|---|---|
| M1 | yes | yes, for one sentence about the sphere observable |
| M2 | repairable | yes, for the local wall only. It has no role in the D3 argument |
| M3 | repairable (citation form) | yes, as a fixed-area model result or a limitation |

## 1. Inputs

### M1

| Kind | Input | Used for |
|---|---|---|
| External | Brown, Galvagno, Wen 2403.17263v2 (6.5–6.10), (6.13–6.20) | observable, connected subtraction, one-box factor, prior prediction |
| External | Brown, Dorigoni, Wen 2603.20083v2 (7), (10–11), (25–28), App. A (A1–A3) | Fourier convention, prior prediction, the factors of i |
| External | Chester, Green, Pufu, Wang, Wen 1912.13365 (B.1–B.3) | mass convention and rectangle weight |
| External | Fucito, Morales, Poghossian 1507.05426 (2.29–2.33) | dressed power sums |
| External | Brown, Wen, Xie 2303.13195 (2.12–2.13) | sources for multi-trace operators |
| External | Nakajima, Yoshioka math/0306198; and alg-geom/9508001 Thm 2 | properness and localisation |
| Internal | D425 GIANT, RECTANGLES, PRIOR | longer derivation, search record |
| Internal | D427, D428 | limitations only |
| Physical assumption | round-sphere localisation; whole-determinant source with Gram–Schmidt at zero mass; one connected subtraction; fixed k and y as N→∞ | all of (1.1) |

**Where could −2σ₋₁(k) enter?** PROVED, by one line of algebra. Set J_N=1 and its derivatives to zero in (3.6). The rectangles alone give Σ over ordered pq=k of −(1/p+1/q), which is −2σ₋₁(k). I checked k<60 exactly. So the whole arithmetic function, and the number −2, come from the known mass-derivative weight of 1912.13365. The manuscript's own content is **J_N→1**: the heavy determinant does not change that weight at large N. M1 should say this in the introduction. It makes the claim clearer and smaller, and it is the right answer to "where does σ₋₁ come from?".

The modular prediction isn't used. GIANT.md does say the i's were fixed "by Brown et al. (A1)–(A3)". Those are finite-rank integrands, not the answer. But 2603.20083 had already compared that one-instanton integrand with its modular answer. Agreement at k=1 therefore tests the limit, not the normalisation. The weak finite-rank ratios (40/81)/(3/4)=0.658, 0.798 and 0.917 at N=2,3,4 are not 3/2, so the limit isn't built into the script.

### M2

| Kind | Input | Used for |
|---|---|---|
| External | Agmon thesis (1.41), (1.46–47), (2.34), (2.38–39), (2.49), (2.68), (2.86), (2.90–93), (2.155), (2.173), (A.18), (A.25–28) | geometry, normalisation, representatives |
| External | 2205.00609; 1907.10632 (1.9–10), §5; 1504.00609; 1703.06410 App. C | picture changing and vertical integration |
| External | Sen 2104.11109 (4.3–4); 2405.03784 | Ramond ground trace, signs |
| Internal | D404 sign-bridge, RESIDUES, second-vertex | sign, residues, second representative |
| Internal | D405 CUTOFF, SHAPE-PATH, CHAIN; D406 SECOND-CHAIN | 272/3, 148/3, −140 cancellation |
| Internal | NOTE, D392, D411 | **every non-wall row of the §6 table** |
| Physical assumption | symmetric disc germs for NS and R; α→∞ before the long-neck cutoff; averaged X₀ on the neck; Laurent subtraction; relative RR/NS phase, A=2i/π; complete diagram list; physical rigid-angle measure; no wave-linear scalar | wall: first four. Ledger: all |

**Where could 1/8 enter?** Not in the local primitive. It hangs over the ledger. My recount uses 128a₁ = c/2 + S/π, in units of L=λ̃.

| Transverse ledger | 128 a₁ |
|---|---|
| thesis rows | 17 − 6L/π, as (2.68) |
| thesis rows with (2.155) used for Y | 16 − 6L/π |
| thesis rows plus the wall alone | **9 + 10L/π** |
| M2's full table | 16 |
| M2's full table with the wall sign reversed | **32 − 32L/π** |

NUMERICAL and elementary. Two consequences:

- **The wall alone makes the published mismatch worse**, not better. Closing it needs three further row changes (Y by −2π, position by +5π−10L, fermions by +4π), together +7π−10L. M2 derives none of them. A reader of the abstract would not guess this. §6 should print the second and third lines above.
- Cancellation of L does test the wall's sign, but only once the new position row is accepted. It can't be quoted as an independent check of either.

### M3

| Kind | Input | Used for |
|---|---|---|
| External | Gibbons, West hep-th/0011149 (47), (50), (59–61); 1001.0906 (8–14) | co-metric and field convention |
| External | Bergshoeff, Sezgin, Van Proeyen hep-th/9904085 (2.6–2.7) | free stress tensor |
| External | Heydeman, Schwarz, Wen 1710.02170v3 (11), (30–34) | four-point superamplitude |
| External | Wen, Zhang 2004.02735 (42–45), (59–63), §4.2 | massive cuts |
| External | Bachas, Bain, Green hep-th/9903210; 2612.27028; 2612.31208 §5.2 | known curvature coefficient |
| External | Lin, Shao, Wang, Yin 1503.02077v3 (3.9–3.14); 2602.21281v1 (5.3) | negative benchmark only |
| Internal | D413 M5-CUT, D414 FULL-CUT, D416 UV-BENCHMARK | longer derivations |
| Physical assumption | fixed area V>0; leading local theory; zero external KK charge; crossing phase; local UV subtraction; zero mode removed; stripped couplings | all of it |

**Where does σ₋₁(k) enter?** PROVED. At order s² the cut is scale invariant, so the result is a field-independent number times ∫dt/t Σ exp(−t m²), the log-determinant on a flat torus. Its shape mode is 2σ₋₁(k)e^(−2π|k|y) for **any** field content. The torus puts the modularity in. The multiplet supplies only the factor 30. So:

- agreement of M3 with M1, or with the known curvature function, on the ratio 3/2 at charge two is agreement with Kronecker's limit formula. It is **not** two independent physical confirmations;
- the absence of a 1/√y series in M3's mode has the same origin. It can't be cited as evidence for a vanishing D3 half-order.

M3 should say this in the abstract or §5. At present it presents the σ₋₁ coefficient as an outcome.

## 2. Hindsight in M2's history

The repository is candid about this. M2 compresses it into two sentences in §7. In order:

| Note | Words | Bears on |
|---|---|---|
| D391 PURE-SINGLE-MARK | "I knew the answer had to be 15π, and the two late sign and chirality fixes both moved towards it." | ledger |
| D392 PREREG-VERTEX, README | "our advance prediction **failed**… the agent that explained it knew what was needed" | second representative, fermion row |
| D392 WHY-FAIL | "I knew that 8π was the theta value that would close the sum." | fermion row |
| D392 BLIND-XMAP, then BLIND-RWALL | a blind reader got 24L−12π for the second wall; a later one got 24L−8π | the 4du term |
| D392 README | "**Not agreed blind: the sign.** Its locked answer was −8J… They came after the comparison, so they aren't blind." and "With the other sign, 1/8 is lost." | wall sign |
| D404 README | "My frozen §10 gave −8… Comparing opposite signs in the same amplitude was a substantive error." | wall sign |
| D404 second-vertex | "giving a wrong **−4** instead of **+4**… I corrected this after comparison." | the 4du term |
| D404 LEDGER | "The prior calculations knew this number and the present review was unblinded. There is no statistical independence claim." | ledger |
| D392 REVIEW-CLOSURE | of 756 combinations of entries, 126 lose λ̃ and 3 of those give 15π. All 126 need the curved wall, which is real support for it. "I knew the target throughout." | freedom in the ledger |
| D392 BLIND-WALL-SIGN | a fresh agent, locked before comparison, found +8 by two routes | wall sign, **genuinely blind** |

My reading:

- **Size of the transverse wall**: blind match across two AI families.
- **Sign**: one blind match (Claude), one blind miss (OpenAI) corrected afterwards for a stated reason. The agent in the blind match was told that the sign was disputed.
- **4du**: one blind miss and one correction after comparison, against one later blind match. Weaker than the transverse wall.
- **Ledger rows**: conditional and exposed.

I found no constant that was changed with *no* derivation offered. I did find several whose derivation was found after the needed value was known. That's a reason for a fresh blind repeat, not evidence of error.

**Fix.** The abstract says a sign calculation and a calibration "fix the relative sign without reference to the anticipated full amplitude". Logically fair, historically misleading. Add: "The first locked derivation had the opposite relative sign. It was corrected after comparison. One later sealed check, by another AI model, gives the sign stated here." Add a blind/exposed column to the §6 table.

M1 and M3 have no comparable trail. M1 dropped an invalid contour shift and replaced the argument. M3 has one blind-type warning of its own in §9. A suspected factor of two in M3's K between §2 and §6 is **not** a defect: normalised and unnormalised torus helicities differ by two (ε:K=−32 recomputed).

## 3. Conventions that would bite

### Same function, different sign and normalisation

NUMERICAL, 12 digits at y=1.3 and k=1…4, with the Dedekind function and the lattice sums computed separately. Divide the charged mode, with e^(−2πky) removed, by the y-linear tree term.

| Object | Tree term | Charged coefficient | Ratio |
|---|---|---|---|
| M1: C_D | −πy/3 | −2σ₋₁ | 6σ₋₁/(πy) |
| M3: −Σ′log m² | +πy/3 | +2σ₋₁ | same |
| curvature E_R (D425) | +πy/6 | +σ₋₁ | same |
| LSWY f₁=Z₁/2 | ζ(2)y | +πσ₋₁ | same |
| D⁴F⁴ coefficient, if duality form holds | 2π⁵y/3 | +4π⁴σ₋₁ | same |
| 2602.21281 (4.24), D⁴F⁴ | 2π⁵y/3 | 4π⁴p(k)/k | agrees at k=1 only |

**M1 and M3 have opposite signs for the same function.** Adding or comparing them without the −½ map below gives nonsense.

| To go from | To | Multiply by | Status |
|---|---|---|---|
| M1 C_{k} | E_R mode | −1/2 | CONJECTURE: needs the integrated probe limit |
| M1 C_{k} | M3 (−Σ′log m²)_k | −1, then restore e^(−2πky) | PROVED as functions. No physical map is claimed |
| M3 (−Σ′log m²)_k | M3 printed cut mode | (ε:K)/(64π²) | M3, coupling stripped |
| M3 (−Σ′log m²)_k | LSWY f₁ mode | π/2 | PROVED as functions |
| M2 S | a₁ | 1/(128π), plus c/256 if the pair reference isn't in S | M2 §6, D404 LEDGER |

### Other clashes

| Item | M1 | M2 | M3 |
|---|---|---|---|
| coupling | y=Im τ=4π/g_YM² | g_c, with C_D=2π²T_D; thesis units | y is torus shape and equals 1/g_B after §7's dictionary |
| α′ | none (unit sphere) | 1 | explicit in §7 |
| frame | none | string | six-dimensional, then IIB Einstein |
| charge | k>0, removes all of e^(2πikτ) | one D(−1) | \|k\|, removes only e^(2πikx), keeps damping |
| held fixed | y, as N→∞ | string perturbation order; stub before neck cutoff | area V |
| divisor function | σ₋₁; σ₋₂ would come with N^(−1/2) | none | σ₋₁ at s²; σ₋₂ only in the string comparison of §7 |
| C_D | the correlator | the disc normalisation | not used |
| λ, λ̃ | auxiliary correlation −1/N | stub data, L=λ̃ | spinors |
| V | not used | vertex operator | torus area |
| T | remainder T_N | strip modulus times π; tensions | stress; T₅, T₃ |
| σ | Gaussian width, σ²=1/(4πy), beside σ₋₁ | not used | divisor function |
| N | rank | number of external legs | numerator |
| α | Coulomb shift | stub scale | exponent |

**C_D, V and N are the three to rename** in any joint paper.

### "Half order" means three different things

| | Small parameter | What the paper says about it |
|---|---|---|
| M1 | N^(−1/2), from E(3/2), with σ₋₂ | not computed. At N⁰ there is no 1/√y term |
| M2 | relative g_s, that is 1/y: an **integer** order | nothing about √g_B |
| M3 | relative 1/√y at fixed V, the target's sense | none in the model, for the trivial reason in §1 |

M1's "no 1/√y at order N⁰" and the target's "no √g_B" are the same only after the flat limit that M1 §8 says is unproved. M2's order has no bearing on the D3 half-order.

## 4. What the target theorem may cite

| | It may say | It may not say |
|---|---|---|
| M1 | "In the round-sphere prescription of 2403.17263 and 2603.20083, the charge-k part of the maximal-giant integrated correlator tends to −2σ₋₁(k)e^(2πikτ) as N→∞ at fixed k and y." | that this fixes the flat D3 curvature or D⁴F⁴ weight; that it holds for k growing with N; that it decides between σ₋₁ and p(k)/k on a flat brane |
| M2 | "For matched symmetric disc germs, in the stated order of limits, moving one picture-changing operator across the curved Ramond sewing face contributes +8J, against +J for the auxiliary field, J=2λ̃−π." | that the thesis omitted it; that a₁=1/8 has been derived; anything about a D3-brane |
| M3 | "At fixed torus area the minimal (2,0) multiplet's projected mixed cut is 30 times one real scalar's at order s², and the same model fails at the next order." | that f₁, ρ₁, E_R or c_half is determined; that the σ₋₁ shape supports the modular weight |

The one thing the target needs is the two-graviton coefficient's first √g_B correction, or an equivalent, plus the local-matching hypotheses of the transfer. **No manuscript here supplies either.** D390 states this correctly.

### Use already made in the repository

None of the later notes links the manuscript files. They use the underlying results.

| Where | Words | Assessment |
|---|---|---|
| d425/README | "With the established protected two-graviton coefficient it answers the physical single-instanton question… The relative √g_B coefficient of D⁴F⁴ vanishes." | **Too strong.** Registry entries R1289, R1291, R1293 and R1295 say conditional. Should read "would vanish, given…" |
| d425/HOLOGRAPHY, README | E_R at charge two is 3/2, "independent" of the M5 argument | independent of the M5 route, yes; conditional on the probe limit that D427 and D428 then question. Keep the two together whenever quoted |
| d416/UV-BENCHMARK | D414 "establishes the complete minimal tensor-multiplet cut" | "complete" means all physical states in one projected channel. Say so |
| d421, d420, d417 | D411's 1/8 "strengthened", now a formal prescription-level derivation | stronger than M2. d424 and R1287–R1288 keep the caveats. M2's wording should govern |
| d390/README | one D(−1): "every non-zero piece has been calculated twice and they balance" | about D390's own measure test, not M2's a₁. Easily misread as support for M2 |
| contacts W01, W09, W10 | all at "watching" | consistent with this audit. Nothing should be sent on the strength of these drafts |

## 5. Can each be read without the repository?

### Links and commands

All relative and GitHub `blob/main` links in the three files resolve in this checkout. External links were not fetched in this audit.

| Command | Result |
|---|---|
| M1: d425 check_giant.py, check_tail.py, check_allk.py | exit 0; 4 s, 3 s, 1 s |
| M3: d413 check_controls.py, d414 check_supersum.py, d416 check_controls.py | exit 0; about 1 s each |
| cited limits: d427 check_endpoint.py, d428 check_source.py, check_spectral.py | exit 0 |
| M2's scripts | run by another reviewer |

Two printed checks have no script:

- **M1 §7.2**: the four direct-quadrature values of J_N (0.26682…, 0.35576…, 0.55260…, 0.66933…). No script or note contains them. I did not reproduce them.
- **M3 §3 and §9**: "25 integer matrix fixtures", while the linked script has 3 Berezin fixtures; and the log-time quadrature at (0.2,1,1), (0.8,1.5,2), (3,0.75,6). I rewrote the second. It holds, with relative errors below 10^(−40).

Either commit a script or drop the sentence.

### What a specialist would miss

**M1.** Small gaps.
1. The observable is never written as a formula. Add ∂_D∂_D̄∂_m² log Z over the two-point normalisation, at m=0, from 2403.17263 (6.14).
2. Say that J_N→1 is the content and that the weight is known (§1 above).
3. It points to D427 and D428 for two limitations. A one-line example in the text would remove the dependency.

**M2.** Not self-contained.
1. Five of the seven rows in the §6 table (gauge volume, position, both fermion rows, pair reference) come from repository notes. Without them only the wall and the auxiliary row stand. Either derive them in an appendix or cut the table to the wall and auxiliary rows.
2. J is used in §3 before its definition. α and λ first appear in L=λ̃=αλ with no definition of either, or of the disc function f.
3. Script names are given without folders or commands.
4. It says the thesis PDF could not be retrieved. The audit has a full copy, so the printed equations can now be checked and that sentence replaced.
5. "The revised text has not been independently reread" will be out of date after this review.

**M3.** Partly self-contained.
1. §9 contains instructions to ourselves ("do not put it in the paper registry"). They belong in a note.
2. The absolute coupling is stripped, so the cited number is a ratio. Say "ratio" in the abstract wherever 30 appears.
3. References are in-line only. There is no reference list.

### Attribution

| | Printed | Commits | Fix |
|---|---|---|---|
| M1 | Ward (direction), "OpenAI AI agents" | OpenAI | consistent; name the model family |
| M2 | "OpenAI and Claude", names after the list of notes | draft by OpenAI; D391–392 by Claude, D404–411 by OpenAI | say which did which |
| M3 | "OpenAI Dot", no author line | OpenAI | add an author and AI line at the top |

None is in `registry/papers.toml`, which is right at this stage.

## Ranked defects

1. **M2 abstract and §6**: does not say the wall alone moves the published number from 17−6L/π to 9+10L/π, nor that the non-wall rows are imported. Fix in §1 above.
2. **M2 abstract**: sign history. Fix in §2.
3. **M3 abstract and §5**: σ₋₁ is automatic for any field content. Say so, and say it isn't evidence for the modular weight.
4. **d425/README decision line**: unconditional wording of a conditional result.
5. **M1 introduction**: say where σ₋₁ comes from and what J_N→1 adds.
6. **M1 §7.2, M3 §3 and §9**: unscripted numerical claims.
7. **M1 §2**: write the observable down.
8. **All**: C_D, V, N, λ and "half order" clash. Use the tables above in any joint paper.

Unresolved here: completeness of M2's diagram list; the relative RR/NS phase behind A=2i/π; the integrated probe limit for M1; the local-matching assumption of the transfer.
