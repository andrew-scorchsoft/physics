# Working log: T18-103

All entries are dated 2026-12-26.

## 1. Start

- Read the T18-103 entry and the whole of `explorations/wave-1/t18-25`, including both referee reports and the dead ends.
- INSPIRE lists 35 papers citing 1907.07153. That citation list is the starting sample. Downloading the LaTeX source of each one that deals with a left-right model with triplets.
- Read the source of every citing paper that treats a bidoublet with triplets. Only one takes its working conditions from the list: 2012.13686 (Li, Yan, Zhang, Zhao), Appendix B, with alpha2 = beta_i = l2 = l3 = l4 = 0. 1907.07153 itself prints two benchmarks, four plotted planes and one curve of running couplings.
- **Unplanned find, to be checked carefully.** 2501.14669, Appendix D, prints quartic couplings for the two doublets left over below v_R: 0.0078, 0.30 and -0.30. On paper that potential has no floor, since -0.30 < -2 sqrt(0.0078 x 0.30) = -0.097. It wasn't chosen with the 1907.07153 list, so it doesn't settle the entry's claim as worded.
- The mass formulas suggest why the second gap (r2 near -r1) may never matter: a vacuum without tachyons needs r2 > 0 and r3 > 2 r1 when v_R is large. To be turned into a statement and a proof.

## 2. Kill test, written before any audit was run

- **Claim under test (the entry's wording):** some printed benchmark or plotted allowed region for a left-right model with triplets, chosen using the 1907.07153 list, has a quartic potential with no floor.
- **Test.** For every printed set of quartic couplings, minimise V4 directly over all 20 real field components, with every coupling the paper prints, including alpha2, beta and rho4. Compare with the published list. For plotted planes, do it at the grid spacing the paper uses.
- **What kills it.** Every point that relied on the list is stable. Then the entry's claim is FALSE for the papers we could test.
- **The test must first find the planted failures.** Both wave-1 counterexamples have to be flagged as unstable, and both have to be accepted by the list.
- **What counts as a failure.** Only an exact field direction in fractions with V4 < 0, computed from explicit matrices, that doesn't depend on a coupling the paper leaves out.
- **What counts as a pass.** A minimiser finding nothing isn't a proof. Where we can, we prove stability term by term.
- Kept separate: unstable points that were NOT chosen with the list. They don't rescue the claim.

## 3. First results (the session was restarted here; the work above was kept)

- Checked the test on the two planted failures: both are accepted by the list, and both are flagged by both of our methods.
- **2012.13686.** Its five benchmarks and its scan all have l2 = l3 = l4 = 0, r2 > 0, r3 > 2 r1 and r4 = 0. On paper the list is exact there, so none of these points can fail.
- **1907.07153, four plotted planes.** On a 0.1 grid, the list and the direct test agree at every point of three planes. In the (alpha3, l1) plane the list accepts two points that are unstable, (-4, 3.1) and (-3.7, 2.6). The strip where the list is wrong is very thin: 0.018 in l1 at alpha3 = -5, falling to nothing by alpha3 = -0.5. The paper's pixels are 0.1 wide. To do: exact directions, and which colour the paper gives those pixels.
- **1907.07153, running couplings.** In the plotted range r2 is the only coupling that goes negative, so the second wave-1 gap could only matter if alpha1 were negative. It is positive throughout. To do: write this down as a proof.
- **2501.14669, Appendix D.** Read in full. The paper's own test is l1~ + 2 l2~ + l3~ > 0. The exact condition is l3~ > -2 sqrt(l1~ l2~), and the printed inputs break it. At |h|^2 = 2, |H|^2 = 1 with h and H orthogonal, V4 = 0.0312 + 0.30 - 0.60 = -0.2688. The arXiv listing says v2 matches the journal version (PRD 112, 015004). Next: does running the couplings mend it before the instability is reached?
- Pooled 396 papers (those citing any of eleven related papers, plus INSPIRE left-right titles since 2015). Reading every one that prints quartic numbers for a model with triplets.

## 4. What the paper's own picture shows

- Read the coloured squares out of the vector file of 1907.07153 Fig. 2 (four planes, 9,800 squares each). Taking the squares to be at alpha3 = -5 + 0.1 i and l1 = -4.8 + 0.1 j, the paper's colours agree with our test on all but 2 of 29,400 squares in three planes and all but 1 of 9,800 in the fourth, which needs a different vertical spacing (`figure.py`). That fixes the coordinates by agreement, not by anything the paper says.
- At (-4, 3.1) the paper's own picture says **unbounded**, though its list accepts the point. The text says picture and list are "in complete agreement".
- At (-3.7, 2.6) the paper colours the square as **bounded**. The list accepts it too, and the potential there has no floor. So the entry's claim is true in the most literal sense, by one square, with a gap of about 0.006 in l1. It has no physical weight: alpha3 < 0 makes the heavy bidoublet scalars tachyonic.

## 5. An unplanned and much bigger failure

- **2612.12540** (three fermion triplets, dark matter) prints a benchmark with l1 = 0.124, l2 = 0.75, l3 = 0.4, l4 = -1. For the bidoublet alone the lowest value is l1 - l4^2/(2 l2 + l3) = 0.124 - 1/1.9 = -0.402. Its whole scan has l1 <= 0.13, l4^2 >= 0.81 and 2 l2 + l3 <= 2.1, so every scanned point is at or below 0.13 - 0.81/2.1 = -0.256. None has a floor. The paper doesn't cite the list and doesn't mention a stability check. To do: check the paper's normalisation from its own mass matrix.
- **2612.12540, normalisation settled.** The paper's printed mass matrix follows exactly from its printed potential (symbolic check, all six entries). Putting in its benchmark gives 124.8 and 96.5 GeV at tree level, the two Higgs masses it wants. So the couplings mean what we think, and the floor is missing in the paper's own convention.
- **2501.14669, running.** One-loop running with the printed equations reproduces the shape of its Fig. 4 (l2~ to about 0.9 and l3~ to about -0.40 at 1e18 GeV). The paper's test l1~ + 2 l2~ + l3~ stays positive, as it says, but the exact test l3~ > -2 sqrt(l1~ l2~) fails at every scale from 1e10 to 1e18 GeV, for three values of the top Yukawa. The lowest quartic is about -0.03, which points to a long-lived rather than a stable vacuum.
- Remark, not used: in the left-right model |h|^4 and |H|^4 both come from l1 when kappa2 << kappa1, so l1~ and l2~ should meet at v_R at tree level. The printed curves end near 0.01 and 0.9. We haven't looked at threshold corrections, so this stays a remark.

## 5b. Journal versions and exact directions

- Opened the published PDFs of 1907.07153 (JHEP, eq. 4.23) and 2111.08582 (JHEP, eqs. 4.13 and 4.14) through INSPIRE, and of 2605.20794 (PRD, eq. 12), 2606.26752 (PRD, eq. 22) and 2501.14669 (PRD, Appendix D) through the SCOAP3 repository. The rules and the benchmark are the same as on arXiv. So are the words "necessary and sufficient" where wave 1 quoted them.
- Couldn't open the journal pages of 2203.11462 and 2002.08758 (World Scientific asks for a browser check). INSPIRE lists no journal version of 2206.05024.
- Exact field directions with V4 < 0 found for both list-accepted grid points of 1907.07153 and for 2612.12540. Written into `scripts/verify.py`.
- Working on a statement: when r2 >= 0, r3 >= 2 r1 and |r4| <= r2 + (r3 - 2 r1)/2, one triplet is always the worst case. That would give a complete rule in the region with a good vacuum, alpha2 included, and explain why 2012.13686 is safe.

## 6. Papers that used an even shorter rule

- **The short rule.** 1604.06987 (sec. 3) prints four lines, l1 >= 0, r1 >= 0, r1 + r2 >= 0 and r1 + 2 r2 >= 0, and calls them necessary. They never mention l2, l3 or l4. We looked for papers that treat them as enough.
- **2506.09319** (JCAP 11 (2025) 034) prints the four lines in eq. (5.8) with the words "The following constraints ensure this potential is bounded from below". Opened the journal version: same words. Exact point inside all its printed limits with V4 = -1763/750 at P = diag(1,-1). So the sentence is false. Its scanned points aren't published. Reading the spread of each coupling off its Fig. 1 and treating the couplings as unrelated gives 10 to 18% of points with no floor. That's an estimate, not a count.
- **2312.11045** (PTEP 2024, 033B04) scans l2, l3, l4 in [-10, 10] and asks for "all theoretical constraints discussed in" 1604.06987. If that means the printed four lines and the unitarity limits, about 99% of points drawn evenly from that box have no floor. We checked this with two methods. We can't tell what the authors actually applied, and the points aren't published. The erratum only changes an affiliation.
- 1811.08789 and 1712.05351 quote the same short rule, but their printed points have l2 = l3 = l4 = 0 and are stable.
- **1401.3345** (Comput. Phys. Commun. 203 (2016) 18, the FeynRules model file for this model) prints the settings it used to compare programs: l1 = 0.118, l2 = 0.2, l3 = -0.234, l4 = 0. At P = diag(1, i) V4 = -258/125. No floor. Its two CP-odd masses come out exactly as printed, so the couplings mean what we think. With its alpha1 = alpha2 = 0.5 the assumed vacuum also has a negative squared mass (-0.81 TeV^2), because the printed CP-even masses leave out the mixing. In fairness, the numbers were only for comparing codes and the paper claims nothing about stability.

## 7. Finish

- Final pool: 396 papers, all with text here, all searched by script for printed quartic couplings and stability wording. Those we read by eye number about 45. A script can miss couplings that sit only in figures or images.
- INSPIRE citation lists checked: 2501.14669 has 9, 2506.09319 has 5, 2312.11045 has 8, 2612.12540 has 0, 1401.3345 has 44. None has a title that suggests a correction. We read titles only, apart from the ones in the pool.
- Theorem A written up in `PROOF.md`. `verify.py` passes.
- Corrected two slips in sections 4 and 5: the coloured planes are Fig. 2 of 1907.07153, not Fig. 3, and the count of disagreeing squares is 2 of 29,400 plus 1 of 9,800.
- Final runs: `verify.py` 40 checks, `theorem.py 200 3`, `benchmarks.py` (0 of 20 unstable), `planes.py` and `figure.py` all as stated in the README. No fresh agent has refereed any of this.

## 8. After the referee (2026-12-26)

An AI referee rebuilt the main claims with its own code and read Theorem A line by line. The main results held. I checked each fault it listed before changing anything, and rejected none.

- **"Inside every printed limit (5.4) to (5.11)" is FALSE** (section 6 above, README claim 8, `PROOF.md`, `shortrule.py`, `verify.py`). We never tested eq. (5.4). At v_R = 10 TeV our point has mu3^2 = -3.0e7 GeV^2, and (5.4) allows 0 to 7.6e5. It now says "every printed limit on the quartic couplings, (5.5) to (5.9) and (5.11)". `shortrule.py` prints the (5.4) check too.
- **2506.09319, fairness.** I reopened section 5 and Appendix A. "This potential" is a polynomial in kappa1, kappa2 and v_R, with every quartic positive. It can't fall if both kappas are positive. Our point needs kappa2 < 0, a direction the paper's Appendix A skips. The README says so now.
- **DEAD-ENDS, first bullet, was FALSE as written.** It needs alpha2 = lambda4 = 0. Our own plotted squares (lambda3 = 3, lambda2 = 1/2, lambda4 = -1/2) break the version without it. Condition added there and in `PROOF.md`.
- **rho4 in 2012.13686: a correction to section 3 above,** which says "r4 = 0" as if printed. I searched the paper's text. rho4 appears only in the potential and in Appendix B, never with a value. The claim now depends on |rho4| <= rho2 + (rho3 - 2 rho1)/2, which that appendix asks for.
- **1401.3345** now quotes the paper's section 5.3: the values "were chosen somewhat arbitrarily".
- **Credit** to 1508.02323, section 3, whose rule for a simpler model has the same shape as our corollary. I opened it.
- **Small:** the quoted words from 2312.11045 are "discussed on Ref.", not "discussed in" (section 6 above has the same slip). 2403.07756 added to the papers we couldn't test, after looking at its Table IV.
- Theorem A and its proof didn't change. `verify.py` still passes its 40 checks. No second referee has read these changes.
