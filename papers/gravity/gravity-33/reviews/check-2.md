# Check 2: what changed between version 1 and version 2

*28 December 2026. A fresh AI checker, not a specialist. I checked only the text that changed after [referee 1](referee-1.md) and the [cold read](cold-read.md), and the pages that sum the paper up. My own replacement wording hasn't been checked by anyone.*

## Verdict

**Minor fixes. No theorem is affected.** Theorem 3's new step, Proposition 8, the loop count and Appendix B's changes are all PROVED. The numbers are right. The renames and renumbering are clean.

**Two new sentences are FALSE as written** (fixes 1 and 2). **Two sources are said to show something they don't** (fixes 3 and 4). The other fixes are credits, scope and small gaps.

## Fixes, most serious first

**1. Section 3.2, Bardestani and Mallahi-Karai. FALSE as written.** "Space can't be split into finitely many measurable parts with no two points of a part at unit interval." Ordinary space *can* be. Their Theorem 1.1 says the number of Borel parts is finite exactly when the form has no null vectors. It's infinite for flat *spacetime*. They prove it for Borel parts, not all measurable ones. Replace with:

> It has a cousin on the continuum: Bardestani and Mallahi-Karai show that flat *spacetime* can't be split into finitely many Borel parts with no two points of a part at unit interval. (Ordinary space can be.)

**2. Section 2, "State". FALSE as written.** "Any further condition, such as an equation of motion or purity, makes the no-go results stronger." It's the other way round. A no-go is stronger when it assumes less. A further condition only leaves fewer states, so the no-go still holds. The cold reader's wording had this slip. The paper also dropped their useful second sentence. Replace with:

> We ask for nothing else, such as an equation of motion or purity. A further condition only leaves fewer states, so the no-go results would still hold. It would have to be checked separately for the finite states in \S\ref{sec:out}.

**3. Section 10, question 1: "the smooth SJ state doesn't exist for this field". Too strong.** Aslanbeigi and Buck say their prescription is "not well-defined" for it, by comparing modes. Surya, X and Yazdi disagree in print. Their section 6 says "contrary to the conclusions of [3]" that the state on webs is well defined, that it seems to settle down as the slab grows, and that it may be "an altogether new de Sitter vacuum". In section 10 write:

> Theorem~9 puts the vacuum in by hand, and whether a smooth SJ state exists for this field is disputed~\cite{ab,sxy}.

In section 9, replace "On webs in finite slabs, Surya, X and Yazdi found that it is." with:

> On webs in finite slabs, Surya, X and Yazdi found that it is, and that it seems to settle down as the slab grows. They suggest that a new smooth state lies behind it.

**4. Lemma 2, Dowker and Sorkin. The credit doesn't fit.** Their theorem is for events unchanged by a *translation*. The proof here needs one for a boost about a point. The argument carries over, but they don't state it for boosts. Replace the bracket with:

> (the same argument as Dowker and Sorkin's zero--one law for translations~\cite{ds})

**5. Section 8, the wave operator. True, but it shares the credit out wrongly.**

- *Kaneko did find the growth in simulations.* The paragraph "Fluctuations on sprinkled causal sets" and Table 7 give a spread growing as n^(1/4), in four dimensions, for n from 10³ to 10⁶, coming "from the light-cone tail". That's growth in proportion to the height.
- *But Sorkin had it in two dimensions in 2007.* He says that the fluctuations "grow with N", "indicated by theoretical estimates and confirmed by numerical simulations". His estimate for four dimensions is also there.
- *Khedayr didn't fully work it out.* He derives the leading term, "neglecting correlations", and says that he hasn't proved the rest. His section on expansion is "to leading order" too. Version 2, on 25 November, already had "fluctuations" in its title, so "this month" is wrong for him. Agnese has the proof.

Replace with:

> In 2007 Sorkin reported that growth in two dimensions, from simulations, and gave a rough estimate for four~\cite{sorkin07}. This year Kaneko found it in simulations in four dimensions~\cite{kaneko}, Khedayr worked out its leading term~\cite{khedayr}, and Agnese proved it~\cite{agnese}. Khedayr also finds, to leading order, that an expanding universe cuts it off.

**6. The 1988 reply is now described in two ways.** Section 1 says, rightly, that the past light cones have a finite *volume*. Sections 7 and 9 still say "a finite past". The cold read asked for this (its fix 4).

- Section 7: "That fits the escape reported from the 1988 reply: past light cones of finite volume."
- Section 9: "That a point has infinitely many links, their growth, and past light cones of finite volume as a way out go back to 1988".
- README: "are reported to have answered that in important cases, such as Friedmann universes, each past light cone has a finite volume."

**7. Summaries that go past the theorems.**

- *README, fourth bullet.* "In de Sitter space, finite states exist that are the same everywhere and at all times" clashes with Proposition 8 if it means the whole space. Use: "In the expanding part of de Sitter space, with the published rule, finite states exist that are statistically the same everywhere and at all times, even with an endless past."
- *`registry/papers.toml`, `verdict`.* Use: "In four dimensions, with the usual rule, even smooth averages get noisier, at least in proportion to how long the web lasts, once you average over position."
- *`registry/finds.toml`, N173.* The first sentence leaves out "endless flat", without which Theorem 7 contradicts it. Use: "On an endless flat random web that obeys relativity, …".
- *Section 8, first paragraph.* The growth with age is proved for the average, for links, in D = 4. Use: "A beginning also makes finite states possible, but in flat space, for links in four dimensions, their average noise must then grow with age."
- *Section 8, last paragraph.* "Fast enough expansion cuts it off" is shown here for one spacetime. Use: "Expansion like de~Sitter space's cuts it off, and a beginning keeps it finite."

The title, the abstract and Table 1 match the theorems. The cold read also asked for the field to be named in Table 1. In the Theorem 9 row, write "the Bunch--Davies vacuum of the conformally coupled field".

**8. Say that version 2's changes were checked separately.** The README and `checks` in the registry say that the referee read the finished paper. That was version 1. Add: "The changes made after that were checked by another AI agent, who found two more false sentences and no fault in a theorem." Use it only once the fixes are in.

**9. Theorem 3, "the first set of points that attains q_M".** First in what order? It needs one that moves with the grid. Also, the pairs (F,W) aren't quite partial states until the limit, because the commutator fails between cubes. Replace with:

> In each, order the points by time and take the first set of points, in that order, that attains $q_M$, …

and "This gives a translation-invariant law of pairs $(F,W)$ with …".

**10. Theorem 5, loops: "give at most 223.2 …".** The weights change sign, so a bound on the count isn't enough. The new sentence rightly says that the count has a *limit*. Say "loops give $223.2\,\kappa^4T^4\alpha'(0)^4$ to leading order".

**11. Table 3's caption: "The match improves with size at widths 1 and 1.5, and wider blobs need larger webs."** It reads as if width 2 doesn't improve. It does: measured over predicted is 3.3, 2.2 and 1.7. Use:

> The match improves with size at every width. At the largest size the measured values are 1.2, 1.4 and 1.7 times the prediction, so wider blobs need larger webs.

**12. Remarks after Theorem 3.**

- (i) The heading, "The rule must be a function of the web", now goes against its own last sentence. Use "*For ``almost every point'', the rule must be a function of the web.*" End with "by the proof of Theorem~2, with the coins counted as part of the web", as Theorem 1 alone doesn't do it.
- (iv) "In our runs" covers only the filtered blobs. Use "and for the blobs of Table~3 it makes 83 to 95\% as much noise as the links. So most of that noise comes from the scatter of the points."

**13. Small words.**

- *Proposition 8.* Say "at any density", as ρ turns up in the proof. End with "Then, almost surely, $W(x,x)=\infty$ at every point."
- *Section 6.1.* Proposition 6 leaves a margin δ. Write "brings the noise as close as you like to what the list's own commutators demand".
- *Dowker, Henson and Sorkin.* "The scatter in that one signal is tiny *next to the signal*".
- *Section 3.2.* Name the authors of "an earlier bound that they quote": Chen, Pach, Szegedy and Tardos. The cold read asked for this.

## What I checked

| Changed text | Verdict | How |
| --- | --- | --- |
| Theorem 3, choice in cubes | PROVED | The points with W(x,x) ≤ M in a best state carry a state, by restriction. States on a finite set with that bound are a compact convex set, and the sum of squares is strictly convex. So there's one least state. Nothing has to be extended to the other points. Fix 9 is about words |
| Rule on a region | PROVED | A region that holds everything between its points sees the same links |
| Remark (i) | PROVED | Lemma 1 works with the coins added to the web. The limit keeps r > 0 at every point, so no two related points could remain |
| Remarks (ii) and (iii) | PROVED | \eqref{eq:past} covers (ii). With null pairs counted, (0,0) links to (1,0), (1,1) and (1,−1) only |
| Remark (iv) | PROVED for Theorems 2 and 3 | κe^(−V) is a rule. The size is NUMERICAL: nine ratios, 0.83 to 0.95 |
| Loop count, Theorem 5 | PROVED | For a fixed blob the offsets are bounded, and the bound on G holds for all of them at once |
| "Why smoothing fails" | Right, as an estimate | A point has about σ³/t links to the other blob. Scatter from shared points, σ¹⁰/t², falls below σ⁷/t at t = σ³. The totals give T/σ⁶, as Theorem 5 does |
| Dowker, Henson and Sorkin | Right | Their (70) gives one part in 10¹² for a nanometre detector. I make it about 10⁴⁵ shared links |
| 10⁻²⁰ m | Right, as a guide | T = 8.08 × 10⁶⁰, so (0.00808 T)^(1/4) = 5.05 × 10¹⁴ Planck lengths, or 8.2 × 10⁻²¹ m |
| 0.015 and 0.005 | Right (NUMERICAL) | I solved the random-matrix equations for thin light cones: 0.01497 for a slab. For a diamond, 0.0049, 0.0050 and 0.00503 as the grid gets finer |
| Text around Proposition 6 | PROVED | A single blob has zero commutator with itself, so it can be made as quiet as you like |
| Proposition 8 | PROVED | The average is at least κ√ρ(2n+1)ln(2n+1)/4πn, which is above the stated bound. Boosts about a point carry any small ball away, so they act ergodically |
| Appendix B | PROVED | s ≤ 1 holds for every ρ. Continuous f is all that the compactness step uses |
| V ≥ 2 ln Z | PROVED for large Z | V = (4π/3)[ln((Z+1)/2) − (Z−1)/(Z+1)]. It holds from Z of about 20 |
| κ to Γ, and D to a script B | Clean | Every κ left is the link strength. Γ is used for nothing else. The boost B isn't used in section 6 |
| Theorems 8 and 9 | Clean | Every reference in the paper is right, and the PDF matches. The two older reports keep version 1's numbers, as they should |

## Sources opened

| Source | Does it say what the paper says? |
| --- | --- |
| Hossenfelder, 1504.06070 | Yes. Her definition of "locally finite" includes the links through a region |
| Dowker, Henson and Sorkin, 1009.3058 | Yes |
| X, Dowker and Surya, 1701.07212 | Yes, equation (83), for the conformally flat patch and the whole space |
| Dowker and Sorkin, 1909.06070 | Not quite: fix 4 |
| Sorkin, gr-qc/0703099 | Yes, but he has more: fix 5 |
| Aslanbeigi and Buck, 1306.3231 | Yes, section 3.2 and Table 1, in four dimensions |
| Surya, X and Yazdi, 1812.10228 | Yes, but they dispute the paper above: fix 3 |
| Bardestani and Mallahi-Karai, 1507.05300 | No: fix 1 |
| Kaneko, Zenodo 23091783 | Yes: fix 5 |
| Nedin, Zenodo 23646431 | Yes: a fixed flat two-dimensional diamond, as points are added |
| Khedayr, Zenodo 25056533, and Agnese, Zenodo 25634202 | Partly: fix 5 |

I also opened the passages behind the changed lines on Nikiforov, Li and Lian, Jin, Kwan and Lichev, Hawkins, Rejzner and Zalel, Wüthrich and Huggett, Sorkin 2011, Johnston's thesis, and Fedida and Głowacki. All are right.

## Not checked

Text that didn't change, the simulations themselves (I used the stored output), the two 1988 notes, and whether anyone has done this before. No specialist has checked any of this.
