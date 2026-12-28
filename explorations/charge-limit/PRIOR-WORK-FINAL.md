# Prior work on "heavy charged stars in AdS4 end in a throat" (final hostile search)

Searches done on 27 December 2026. Every quotation below was copied from the arXiv source text, which I opened, unless I say otherwise. No solver was run. Four figures of 2209.07978 were looked at; other figures were not, only their captions.

**Second pass, same day.** I read 2610.27246, 2209.07978 and 1711.01899 in full, the frozen-star section of 2609.31348 (its section 5, up to the shell tables), and the related sections of the papers citing 1209.2378.

**What the second pass changed in the verdicts**
- **A stays PARTLY KNOWN.** The list of what was not found is unchanged. Two things sharpen it. First, 2610.27246 has a throat radius set by the core, in another model. Second, one published curve, in 2209.07978, lies *inside* our charge window at Δ=6, but nobody says so, and its potential is not a plain mass term.
- **B is unchanged.** The thesis still could not be opened.
- **C is unchanged, and firmer.** No citing paper that I read has charged stars in the heavy range with only a mass term, as far as the text shows.

## Verdicts

| Part | Verdict |
|---|---|
| **A.** Window, throat, radius fixed by Δ and q | **PARTLY KNOWN.** The kind of ending is well known, including in AdS4 with a charged scalar. The heavy-scalar window, the radius rule and its divergence were not found. |
| **B.** Localised electric field | **We found no earlier example** for heavy scalars. One undergraduate thesis on a nearby setup could not be opened. The Lifshitz region is textbook. |
| **C.** Explains the largest masses and q1 in arXiv:1209.2378 | **We found no earlier example.** The same style of explanation of the second branch is in print for light scalars. |

### What exactly is known in A

1. **A regular star ending as an extremal hole outside, with a non-singular star left inside.** KNOWN, and it must not be claimed. In AdS alone: 1309.2911 (AdS3, 2013), 1301.2452 (AdS5, 2013), 2209.07978 (AdS4, 2022), 2610.27246 (AdS4, October 2026). For AdS4 dyons: 1007.1482 (2010). In flat space it goes back much further.
2. **The planar bound q² = 2Δ(Δ-3)+3, and that it passes the charge line q = Δ for heavy scalars.** KNOWN: 0901.1160 draws both lines in one figure.
3. **The round-hole stability bound.** KNOWN: 1610.03496, eq. 39 (read in our earlier search; not re-read here).
4. **The planar near-horizon value deciding where a second, unbounded soliton branch starts.** KNOWN for light scalars: 1606.00830 and 2307.11348.
5. **Frozen states occurring only at special parameter values, and a detached branch with an extremal hole at each end.** Both KNOWN in flat space, in other models: 2609.31348 and 1711.01899.

### What was not found in A

- The heavy window itself, from just below q_W up to q_inf, for a scalar with only a mass term.
- The throat radius as a function of Δ and q alone.
- The near-horizon stability bound being what sets that radius near the top of the window.
- The lower part, where the star sets the radius.
- The radius diverging at q_inf.

A search that finds nothing is not proof that nothing exists.

## The closest papers

### Missed by the earlier searches

**1. arXiv:2610.27246, Koga, Murata and Terashima, "Realization of de Sitter spacetime in AdS/CFT" (19 October 2026). Read in full. It touches A only.**
- *Has:* Einstein-Maxwell plus a charged scalar in global AdS4, horizonless and static, with a heavy scalar ("ℓ=100, which gives Δ_h≃100"). The abstract says "the exterior is driven to the extremal Reissner-Nordström-AdS locus in the thin-wall limit". Section 3.3 is a clear argument for why the outside must be extremal: "a regular static surface can approach a would-be horizon only if that horizon becomes extremal". It credits a related result to Lemos and Zaslavskii. That part of A is therefore a known general fact.
- *Charge window?* No. There is one scalar charge in the whole paper, e=5×10⁻³. In our units I get q≈29 against q_W≈101.5, far *below* our window (my conversion, below).
- *Do the solutions stop?* It leaves this open, for the flat-space example: "the horizonless branch terminates at a Buchdahl-type existence limit where the wall can no longer be supported outside the would-be horizon; we have not resolved whether the gap reaches zero there or the branch ends at finite gap." For AdS, "we do not attempt an exhaustive search of the solution space."
- *What sets the throat radius?* The core, not the scalar's stability. In the limit "r_w ≃ H⁻¹ ≃ r_e", so the radius is the de Sitter radius of the false vacuum. This is a published rule for a throat radius, but a different one. The near-horizon AdS2 radius is used only as a ruler for the wall position (section 4.2). The words "Breitenlohner" and "BF" do not occur, and the stability of the solutions "remains to be established".
- *Plain mass limit?* Never taken. Its potential becomes m²|φ|² at small amplitude, but the solutions have η̃h₀=11 to 16, far up the flat part. Its condition for a core is δ = ½ d(log V)/d(log f) ≪ 1, and a plain mass term has δ=1. It says such a core "is not expected to exist for polynomial potentials". So its mechanism is not ours.
- *Closest approach:* minimum of the metric function 5.5×10⁻³ in AdS (h₀=12), and 7.7×10⁻⁵ in the flat example.
- *A dispute to know about:* it says the core region in the flat paper we also cite, 2507.08946, "appears, in our analysis, to actually contain a black-hole horizon rather than to be horizonless". Cite 2507.08946 with that caveat.

**2. arXiv:2209.07978, Brihaye, Console and Hartmann, "Charged and radially excited boson stars (in Anti-de Sitter)" (2022). Read in full. It touches A, and has data in our window.**
- *Has:* AdS4 charged stars with V = μ²η²(1-exp(-|Ψ|²/η²)). The conclusions describe a "false vacuum" interior and "an extremal Reissner-Nordström (-AdS) solution" outside.
- *How strong is the throat evidence?* In flat space, the minimum of the metric function "in the limit ω→0 tends to zero", falling from about 0.004 to 0.0007. In AdS it shows one such profile, at ω=0.001 with a very small cosmological constant, and says the dependence "does not change significantly". No approach to zero is given for AdS. These runs have e²/α=1/3, which is well below the weak gravity charge.
- *Charge window, stopping point, radius rule, BF bound?* None is stated.
- **The curve to check.** Its runs with Λ=-1/6 have **Δ=6**, which is heavy in our sense. With α=0.1, my conversion gives q = 3.35, 5.37, **6.04**, 6.71 and 13.4 for e = 0.25, 0.4, **0.45**, 0.5 and 1. Our window at Δ=6 runs from about 6 to 6.245, so **e=0.45 is inside it**. In the figures, e=0.25 and 0.4 spiral. At e=0.45 the central field levels off at about 1.7 while the charge keeps growing past 16, and then the curve simply stops at Ω≈1.75. The text says only that when the electric force "dominates the system" the spiralling changes. It does not say why the curve stops, or whether a throat is forming.
- *Why it matters:* the near-horizon bound depends only on the scalar's mass and charge, so it is the same for this potential, though the star inside is not. A referee could point to this curve. Rerunning it with this potential would show whether A holds beyond a plain mass term.
- *Conversion used:* q = (e/√α)·√(3/|Λ|), so that the small extremal hole's ratio is q=Δ in flat space. I checked it against 2307.11348, whose √(3/2) for a massless scalar becomes q²=3, as it should. It is my arithmetic, and nobody else has checked it.
- *Lacks:* a scalar with only a mass term.

**3. arXiv:1309.2911, Stotyn, Chanona and Mann, "Numerical Boson Stars with a Single Killing Vector II: the D=3 Case" (2013).**
- *Has:* the clearest early statement in AdS. Abstract: "there exists a finite central energy density, above which an extremal BTZ black hole forms. In this limit, all of the scalar field becomes enclosed by the horizon; it does not contract to a singularity, but rather the origin remains smooth and regular". It calls the result "a boson star trapped behind a degenerate horizon". There is no self-interaction.
- *Lacks:* it is AdS3, rotating and uncharged, with a massless scalar. It gives no stability bound for the radius.

**4. arXiv:1711.01899, Verbin and Brihaye, "Charged Boson Stars and Black Holes with Non-Minimal Coupling to Gravity" (2017). Read in full. It touches A.**
- *Has:* the closest match to a separate branch with a throat at each end, and **the scalar has only a mass term** ("we will take the simplest choice of a mass term only"). My first version left that out. Abstract: "This second branch exists also in a finite interval of the central value of the scalar field, but its end points (either both or in some cases only one) are extremal Reissner-Nordström black hole solutions." The two ends have "identical mass and particle number, but correspond to very different internal structure" (e=0.7, β=1).
- *Charge window?* A rough one: branch 2 needs "sufficiently large values of both β and e". Solutions stop near e_cr=1/√2, so e=0.7 is 99% of the flat-space limit. The pattern "just below the weak gravity charge" is therefore in print, in flat space.
- *What sets the radius?* Not asked. Nothing is said about AdS2, or about why the two ends agree.
- *Lacks:* AdS and minimal coupling. With minimal coupling (β=0) there is no second branch.
- "Same hole outside, different star inside" is therefore not ours to claim as a phenomenon. The reason would be.

**5. arXiv:2609.31348, Chivers, Hartmann, Horton and Brihaye (September 2026). Frozen-star section read.**
- *Has:* "Frozen boson stars exist only for very specific choices of the parameters... frozen states of boson stars form a discrete tower of solutions distinguished by the number of nodes of the scalar field function." It uses k = 2, 4, 14 and 18, all at charge Q=213 and the same couplings. The outer shell edges are nearly equal (26.98, 27.03, 27.15, 27.14). So again, almost the same hole outside with different insides.
- *Lacks:* it is flat space with a self-interaction. The tower is stated and credited to 2507.08946, not explained. There is no stability bound, no charge window and no dependence on the scalar's mass and charge.
- The 2610.27246 caveat about horizons applies to the paper this builds on.

**6. arXiv:2307.11348, Milekhin and co-authors, "All holographic systems have scar states" (2023).**
- *Has:* it cites 1209.2378. For a massless scalar in AdS4 it finds three regimes of charge, and says "Analytical arguments suggest [Dias:2016pma] that e_crit,1=√(3/2). Our numerical results are consistent with this prediction". That is the planar near-horizon value.
- *Lacks:* heavy scalars and throats. It does not explain 1209.2378's largest masses.

**7. arXiv:1007.1482, Lugo, Moreno and Schaposnik, "Holography and AdS4 self-gravitating dyons" (2010).**
- *Has:* as the coupling grows, a minimum "moves downward, finally reaching zero and becoming an extremal horizon at some critical value", "a phenomenon already found for gravitational monopoles in the case Λ=0". This is earlier than the AdS monopole paper we already cite (1610.07350).
- *Lacks:* it is an SU(2) theory with a Higgs field, not a scalar star.

**Smaller additions.** 1504.07022 (Bronnikov and Zaslavskii: exact flat-space quasi-black holes made of fields only). 2512.10197 and 2409.14402 (frozen stars in AdS, but with nonlinear electrodynamics). 2009.08293 (flat, holes: the space-time outside a second horizon is extremal Reissner-Nordström). 2307.13071 (flat, holes: "a plateau in N(r) with value close to zero", with an extremal exterior expected as the limit).

### Already known to the project, still the main ones to cite

- **1301.2452** (AdS5, charged, plain mass term): "the limiting solution is an extremal Reissner-Nordström-AdS solution with horizon at r=r_min", with an uncharged "hairy soliton" inside. This is the same ending for the same kind of matter, one dimension up. It lacks the window, the radius rule and the BF link: it mentions the bound only for hair forming and for the AdS5 vacuum.
- **0902.4799** (flat): "When mass and charge become equal, the space-times develop a throat."
- **1112.3979 and 1112.4447** (AdS4 and AdS5, light scalars): the bounded branch ends on a singular attractor. 1112.3979 defines a charge q_∞ above which there is "a single branch of solutions" that "has unbounded conserved charges". This is **not** the q_inf of the claim. I suggest a different symbol, or readers of that paper will be misled.
- **1606.00830** (AdS4, light): e_t "marks the threshold for a near-horizon tachyonic instability". Below it there is only one branch, with bounded charge. Above it an unbounded branch appears.
- **0901.1160**: "The top boundary q²γ² = 3+2Δ(Δ-3) is a line of quantum critical points", drawn with the line Δ = γq.
- **1010.4178** applies the same planar criterion to extremal magnetic holes in AdS4 when comparing them with monopoles.

### Areas where the endings are different

- **AdS5×S5 supergravity** (1005.1287, 1602.03893, 1809.04084, 2411.18712): solitons end at a singular soliton, not a throat.
- **AdS3 with double-trace boundary conditions** (2605.04145): boson stars end at singular extremal hairy holes.
- **Electron stars and fermions** (2602.10460, 1201.0764, 1307.4558): transitions between stars and extremal holes are found by comparing free energies or by merging. I found no throat ending with a radius set by near-horizon stability. In 2602.10460, on global AdS4, the words "extremal" and "throat" do not occur.
- **Large charge, convexity and binding** (2007.15017, 2005.06169, 2101.00017, 2402.04552, 2612.08194 and others): none states the heavy window or the throat ending. The most recent, 2612.08194, uses Δ=2.

## Claim B in detail

- *Found:* 0908.3677 says "For m²>0, there is a Lifshitz solution at small r", always with m² < 2q² in its conventions. 0908.1972 says "For positive mass quadratic potentials, Lifshitz-like scaling is the only possible infrared behavior for constant nonzero values of the scalar." So the widening Lifshitz region above q_inf is the expected zero-temperature planar state. Call it expected, not discovered.
- *Found:* 1709.07880 asks "if hovering black holes could form as we slowly increase the amplitude on the boundary", for q<q_W. If so, it says, "the weak gravity conjecture would still preserve cosmic censorship". So the loophole of charge hiding behind a horizon has been raised, below q_W. The claim concerns heavy scalars at and above q_W, which I did not find discussed.
- *Not found:* any static horizonless study of a localised source with Δ > 3+√6, or any statement that q_W is not enough there. I checked the citing papers of 1412.1830 (49), 1604.06465 (97) and 1709.07880 (146) by title, up to December 2026, and opened the likely ones.
- *Gap, tried twice:* A. H. Fırat, "Local Holographic Superconductors and Hovering Black Holes" (undergraduate honours thesis, University of Colorado Boulder, 2019). **Still not read.** The university's server refused the record page, the PDF link and the older address (403). Semantic Scholar's page refused too, and its interface was rate limited. The Internet Archive lists a copy of the record page from 10 July 2025, but this environment's network rules block that site, and I found no archived PDF. A web search for an author page found nothing. Someone with an ordinary browser can probably download it from the university in a minute.
- The abstract, from OpenAlex: "In this thesis, I numerically construct the gravitational duals of local electrically charged defects, modeled by various spherically symmetric chemical potential profiles in the boundary, when the charged scalar instabilities are presents at finite temperatures, in order to model local holographic superconductivity behavior. My research investigates the behavior of the superconducting order parameter and the critical temperature Tc under the presence of such defects, and compare it with the global holographic superconductors. Also, my research investigates the physics of hovering black holes, which these types of systems are known to include."
- It mentions no heavy scalars, no zero-temperature horizonless solutions and no throats. But the text must be read before saying anything about hovering holes with scalar hair.

## Claim C in detail

- INSPIRE lists 15 papers citing 1209.2378. None that I read explains its largest masses or q1. The ones closest to charged AdS4 stars with only a mass term are:

| Paper | Scalar | What it says about where stars end |
|---|---|---|
| 2005.06169 | m²=-2, q²=1.4 | One unbounded branch. Endings are not discussed. |
| 2007.15017 | m²=-2, q²=1 and 1.4 | See below. |
| 2101.00017 | m²=-2, mostly mixed boundary conditions, some with self-interaction | Follows the unbounded branch only. |
| 1301.4316 | mass varied, q=0.1 to 0.3 (axis labels run from about -2 to 0) | "the existence of a maximum value for M", as in uncharged stars. |
| 1310.5434 | massless, spinning | Stars exist only up to a largest q. "the numerical accuracy does not allow to clarify the limiting behavior"; it expects "an inspiraling". |
| 2307.11348 | massless | Three regimes; second branch unbounded. |
| 1307.6241 | massless or conformally coupled, with self-interaction | Finite range, with a spiral. |
| 2612.08194 | Δ=2, quartic, small amplitude | Endings are not discussed. |

- **None of these is heavy (Δ > 5.45).** 1304.4166, 2310.13660 and 2401.04547 do not treat charged stars of this kind. 1202.5809 is a review and 1411.7710 is about quenches: neither was read. The 2020 thesis was not opened. 1301.2452 is the AdS5 paper above.
- **2007.15017 deserves a citation next to C.** It sorts AdS4 stars into type A (joined to empty AdS), type B (a gap, no upper limit) and type C, whose "mass and charges are bounded both above and below". A second branch with a *finite* maximum, like 1209.2378's, therefore has a named precedent. But type C appears only in its supergravity model: "We find no evidence of the type C boson stars in the toy model", which is the one with only a mass term. So a bounded second branch with only a mass term is still special to the heavy case.
- It also reports an endless series of "RN-like boson stars" at Δ=2 that become "increasingly indistinguishable from the extremal RN-AdS black holes". Approaching the extremal hole through ever more nodes is thus known in AdS4 with only a mass term. It does not say why, and gives no radius.
- What 1209.2378 itself says: "For q<q1 only the scalar dominated solution is possible. For q1<q<q2 … both the scalar dominated and gauge field dominated solutions exist as distinct branches." Its phase diagram plots "the largest mass for the scalar dominated branch, and the minimum and the maximum masses for the gauge field dominated branch". It says a maximum charge is suggested by "preliminary investigations" and leaves it for "elsewhere".
- That paper has a *finite* maximum mass on its second branch. For light scalars the second branch is unbounded. That contrast is the strongest reason to think the heavy window is a real addition.
- Fairness: the paper notes that q1 and q2 are inflexion points in its graph. It does not present the masses as a puzzle, so "not explained there" is fairer than "unexplained".

## What a specialist would call obvious

**Obvious, or nearly so**
- Very large stars must look planar. Below the planar bound there is no planar state with scalar hair, so no unbounded branch can exist below q_inf. For Δ > 3+√6 that bound is above q_W. This follows in a few lines from 0901.1160 and 1112.3979.
- If a regular star ends with infinite redshift and the scalar trapped inside, the outside must be extremal Reissner-Nordström-AdS, and it must be stable against the same scalar. Stability therefore *limits* the radius.
- The Lifshitz interior above q_inf.
- The throat hides what is outside it, so an end fixed at the bottom does not depend on the boundary condition.

**Not obvious from what is in print**
- That the branch ends in a throat, not in the usual Chandrasekhar-type spiral. Light scalars do the latter.
- That the radius *sits at* the stability bound over part of the window, instead of only obeying it.
- The lower part, where the star picks the radius, and a window that starts *below* q_W.
- That these numbers reproduce the masses in 1209.2378.
- The consequence for the localised-source test of cosmic censorship.

## Suggested wording

- Say that throat endings, a detached branch with a throat at both ends, and one hole outside with several stars inside are all in print in other models. Cite 1711.01899, 2609.31348 and 2610.27246.
- Do not write that heavy stars in AdS "end in a throat, unlike anything known". Write that throat endings are known for boson stars in AdS3, AdS4 (self-interacting) and AdS5, and that what is added is *when* it happens for a scalar with only a mass term, and *what sets the radius*.
- For the additions: "we found no earlier example", with the search below and its date.

## What could not be accessed

- The Colorado thesis above, after two tries. Only the abstract was read, through OpenAlex.
- R. Masachs's Southampton thesis (blocked). N. Sukhov's "Explorations of Boson Stars" (not found openly). A Porto thesis on AdS black holes from localised boundary sources, and a Waterloo thesis: landing pages only.
- The contents of the GitHub repository `sukhovn/AdS_BS_shooting` (found by name; code not read).
- Journal-only papers with no arXiv version, and talks.
- Most citing papers were screened by title, or by title and abstract, not in full.
- Of 2609.31348, only the frozen-star section was read closely; the orbit sections were word-searched.

## Searches (all 27 December 2026)

**Second pass:** 15 more INSPIRE queries (horizonless, de Sitter core, gauged Q-ball, gravastar, extremal limit with boson stars, wavy hair, and recent work by Murata, Hartmann, Brihaye, Santos and Dias), two web searches for the thesis, and OpenAlex, Semantic Scholar, CORE and the Internet Archive for its text.

**INSPIRE, papers citing** (number of citing papers): 1209.2378 (15), 1112.3979 (59), 1112.4447 (145), 1003.3232 (120), 1301.2452 (24), 1606.00830 (30), 1610.03496 (59), 1005.1287 (121), 2007.15017 (21), 2005.06169 (22), 2101.00017 (12), 1008.2828 (178), 1010.5784 (71), 1304.4166 (182), 1310.5434 (17), 1007.3714 (156), 0911.0679 (247), 0912.3520 (127), 1112.6315 (15), 1412.1830 (49), 1709.07880 (146), 1010.4178 (41), 1604.06465 (97), 1804.04151 (36), 1806.01849 (47), 1809.04084 (46), 2209.07978 (5), 1210.2268 (10), 0902.4799 (67), 1309.2911 (17), 2507.08946 (12), 2609.31348 (1), 2611.20634 (0), hep-th/9905223 (57), gr-qc/0311051 (57), 2307.11348 (21). That is about 1,700 distinct records. All 322 titles citing the core soliton papers were read; the rest were filtered by keyword. About 220 arXiv texts were downloaded and searched for sentences linking a star or soliton to an extremal hole, throat or degenerate horizon.

**INSPIRE, title and abstract** (about 65 queries). Combinations of: boson star(s), charged soliton, gauged Q-ball, Q-ball, gravastar, de Sitter core, frozen star, quasi-black hole, wavy scalar hair, gravitating dyon, monopole, electron star, horizonless; with AdS, anti-de Sitter, extremal, extremal limit, extremal Reissner-Nordström, degenerate horizon, throat, infinite throat, large charge, convexity, positive binding. 

**arXiv, newest first** (19 queries, June 2025 to 27 December 2026). **Zenodo** (11 queries: nothing relevant). **GitHub** (5 repository searches). **OpenAlex** (6 thesis queries). **Web** (7 searches).

**Theses searched by word:** S. Gentle (Durham, 2013) and S. Supakchai (Sheffield, 2016): no throat ending for charged stars in AdS4.
