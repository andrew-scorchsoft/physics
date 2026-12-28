# Scout B: vacuum energy and strings

**28 December 2026.** One agent, one method for each test, and nobody else has checked any of it. The pass mark is the one frozen in [README.md](README.md). "Condition 2" and so on refer to it.

| Verdict | Fair chance | Problem | Why |
| --- | --- | --- | --- |
| **GO, but narrowed** | about 85% for the finished part, about 40% for a surprise in the next part | [Q0182 · Can small extra dimensions stay stable without supersymmetry until a bubble forms?](../areas/strings.md#q0182) | We ran the vibration check the authors left undone. Every solution in the flag-space family is unstable. That answers a question left open in 2008, 2017 and October 2026. It leaves a natural second step in type IIA string theory, where some solutions pass our first test. |
| **SMALLER** | about 80% | [Q0529 · Does a new cure for the vacuum energy problem hide an unstable particle?](../areas/dark-energy.md#q0529) | A half-page count says the extra motion does come back beyond weak ripples. It fails condition 2: one new paper asks, and nobody cites it yet. |
| **NO** | under 5% | [Q0531 · Is there a loophole in the proof that vacuum energy cannot tune itself away?](../areas/dark-energy.md#q0531) | Fails conditions 3 and 4. The loophole's own authors have since passed Solar System tests without hidden forces, and there's no finite calculation that would settle the rest. |
| **NO** | under 5% | [Q1014 · Can string theory's energy slopes be gentle without being unstable?](../areas/strings.md#q1014) | Fails conditions 2 and 3. With two terms the trade-off is one line of algebra. With three terms it goes away. |

## Q0182: GO, but narrowed

**The strongest argument against it.** Most string theorists already expect every solution without supersymmetry to be unstable (the Ooguri and Vafa conjecture, 1610.01533). One member of this family was already known to decay by another route: 1703.03105 built a "bubble of nothing" for it. So our answer is the one people would bet on, and most of the work took an afternoon, not days. The half that isn't a foregone conclusion is the IIA follow-up below.

**What the source asks.** 2612.31519, section "Co-dimensionality", asks whether any example with *very small* extra dimensions is stable enough. The flag-space model of 2610.08939 doesn't have very small ones: its extra dimensions and its curvature radius are about the same size. So our result removes the best published candidate. It doesn't answer the general question.

**Done already**

- 0810.2707 (Martin and Reall, 2008) worked out the whole spectrum for eleven-dimensional solutions AdS5 x M6 with M6 Kähler-Einstein. Stability comes down to one number: the solution is unstable if some transverse primitive (1,1)-form on M6 has Laplacian eigenvalue between 2c² and 6c². Their table 1 puts a "?" against the flag space SU(3)/T and against the quadric Gr2(R5).
- 1703.03105 (2017) says of the flag space: "It is not know whether this geometry is stable against linearized supergravity perturbation."
- 2610.08939 (October 2026) widens the flag space to a one-parameter family and finds dark bubbles near two points, p1 and p2. It checks three uniform modes only. It says the flag answer "is not currently known", and a footnote asks if the members that resist brane decay are "truly stable and serve as counterexamples" to the conjecture.
- We found no answer in the 24 papers citing 0810.2707, the one paper citing 2610.08939 (which is 2612.31519), the 7 citing 1205.1349, two web searches, an INSPIRE full-text search and Zenodo, all on 28 December 2026. GitHub was not searched.

**The killer test, and what it showed**

The flag space is so symmetric that its vibrations split into small matrices, one for each representation of SU(3). [B_kk.py](B_kk.py) builds the exact coupled equations for the metric and the three-form. [B_flag.py](B_flag.py) solves them along the family. Masses below are m²L², and anything under −4 grows (the Breitenlohner-Freedman bound).

NUMERICAL:

| Where on the family | Worst mode in the 8 | Worst mode in the 27 | Uniform mode |
| --- | --- | --- | --- |
| Kähler-Einstein point, s = (2,2) | **−4.467** | −2.374 | −4.000 |
| s = (4,4) | **−5.957** | **−5.831** | 8.000 |
| p1, a dark bubble point | **−5.955** | **−6.251** | 1.947 |
| p2, the other one | **−6.774** | **−7.200** | 2.112 |
| All 387 points sampled on the curve | between −6.93 and **−4.453** | between −7.23 and −2.37 | between −7.97 and 8.00 |

**Corrected on 28 December 2026.** The scan steps over the sharp tip of the curve. A [blind recalculation](../../unstable-worlds/checks/blind.md) finds the lowest values are −6.94 in the 8 and −8.08 for the uniform mode. The conclusion doesn't change.

- So the mode in the 8 of SU(3) is below the bound at every point sampled, by at least 0.45. No gap appears in the scan. The members that resist brane decay go too, so none of them is a counterexample.
- At the Kähler-Einstein point the eigenvalue is 3.255437 c², which matches 9 − √33. That sits inside Martin and Reall's window. The closed form is a match to six decimals, not a derivation.
- **[B_cosets.py](B_cosets.py) does the other symmetric spaces.** The quadric is unstable (−4.329, in the 5 of SO(5), which means an eigenvalue of 8/3 c² by their formula), which fills Martin and Reall's other symmetric "?". The squashed CP3 of 1205.1349 is unstable (−16/3, in the 14 of Sp(2)); 1707.00435 had called it stable after testing only breathing and squashing. CP2 x S2 and S2 x S2 x S2 are unstable at every flux ratio sampled (14 and about 30 points).
> **Corrected on 28 December 2026: "CP3 is the only one left" is FALSE.** [A referee](../../unstable-worlds/checks/referee-1.md) found that we missed spaces with a torus. CP2 x T² sits exactly on the bound at −4, and S2 x S2 x T² does too when the torus is small enough. Our list is complete only for simply connected spaces. We also left out that CP3 is already known to decay through a bubble (1703.03105), and that the quadric and CP2 x S2 have no spin structure, so they aren't ordinary M-theory backgrounds.

- **Ordinary CP3 is the only one left**, sitting exactly on the bound at −4, as known since 2008. We think this covers every simply connected symmetric M6 that can carry the flux, but we listed those spaces by hand. That list needs checking.

**Why we believe it**

- At the Kähler-Einstein point, Martin and Reall's formula turns our separately computed eigenvalue into −4.4674, the same as the full matrix gives. It also matches our value for the most symmetric S2 x S2 x S2 (−4.492).
- For CP3 the code reproduces the masses in their table that we compared, including the modes at exactly −4.
- One Einstein equation was never used to build the matrices. The modes obey it to about 1e-13 at four points, including p1 and p2.
- The gauge conditions are preserved to about 1e-13. When we fed in a flux that doesn't solve the equations, this check failed badly, as it should.
- CP2 x S2 tends to −4 as the S2 becomes flat. That limit is related by duality to the well-known AdS5 x S5, whose lowest mode is −4.

**What could still be wrong.** It's all one derivation by one agent, though the Kähler-Einstein point rests on a published formula. The dark bubble picture puts a cut-off wall in the space with unusual boundary conditions. By our rough estimate the mode still grows once the space covers more than about 2.1 e-folds of warping (p1) or 1.8 (p2), but we haven't worked that out with their wall.

**What's left**

1. A fresh derivation of the mass matrix, a proof for the 8 along the whole curve, and a check of the list of spaces. A day or two. This makes a short paper.
2. **The sharper version, which is still open.** 2507.02787 finds type IIA solutions AdS4 x M6 that resist the ordinary brane decays it tests, and says of tachyons: "It would be interesting to check how generally this property holds for other Kähler-Einstein manifolds." Its partial evidence is 1984 to 2010 work on CP3. 2512.09884 adds a decay by non-abelian branes that kills some CP3 and flag examples. The question: **does any type IIA solution without supersymmetry pass every known brane test and also have no growing vibration, away from the special "skew-whiffed" point where stability is inherited from supersymmetry?** The same machine would answer it for CP3, the flag space and the quadric. We found no full spectrum for these, but that was a light search. It needs a proper one first.

We ran the cheapest version of step 2 in [B_iia.py](B_iia.py): only the modes built from (1,1)-forms, on the Kähler-Einstein solutions, labelled by z = F2/F6 from −1/3 to 1/3. The bound here is −9/4.

- **Flag space:** its harmonic (1,1)-form gives a mode that breaks the bound for z between −0.3185 and 0.3309, reaching −4 at z = 0. The same goes for any Kähler-Einstein M6 with second Betti number above one, because that mode's equation doesn't depend on the space. The paper's window that resists D2 bubbles is −1/3 to −0.268, so only a sliver survives.
- **Quadric and CP3:** both pass this test for every z. The quadric's lowest value is −2.165. So here the answer isn't decided.
- Check: at z = ±1/3, CP3 gives the round numbers (−2, 4, 18) and (0, 4, 10).

**Who else is on it.** Menet and Tomasiello wrote the three on stability, 2507.02787, 2512.09884 and 2610.08939 (the last with Van Hemelryck) and call the full check "a notoriously complicated task". They could do it quickly if they noticed how small the matrices are. Nobody has announced it, as far as we found.

**If it comes out each way**

- *Flag family unstable (what we found; about 95% that it survives a referee):* people building dark bubbles stop using this family, the only published M-theory version with a tunable small vacuum energy, and look at IIA or less symmetric spaces. People collecting tests of the conjecture get three new data points and lose a proposed counterexample.
- *We made a mistake and part of it is stable (about 5%):* the dark bubble model lives.
- *IIA, an island survives everything (perhaps 40%):* a concrete candidate counterexample, and people would hunt for its decay. *Nothing survives beyond the inherited sliver (perhaps 60%):* a clean pattern across every symmetric example, which someone could try to prove.

**Against the five conditions.** 1 yes, 2 yes for a narrow field, 3 yes for the IIA half only, 4 yes, 5 yes. It would be a useful step for specialists, not a breakthrough.

**Opened:** 2610.08939 (introduction, section 3, conclusions), 2612.31519 (section 8), 0810.2707 (introduction, section 2 and tables), 1703.03105 (introduction, plus a search for "flag" and SU(3)), 2507.02787 (section on Kähler-Einstein solutions, plus a search for "perturbative"), 2512.09884 (introduction and a search for the flag examples), 1707.00435 (abstract only), 1610.01533 and 1205.1349 (not opened; described from the papers that cite them).

## Q0529: SMALLER

- **Done already:** 2608.12460, section "Linearised perturbations", shows weak ripples are healthy only if two couplings match (λ = μ). A footnote leaves the nonlinear question "for future work". It's a follow-up to 2604.08659. INSPIRE lists no citations.
- **What's left:** the count beyond weak ripples, then whether the extra motion is harmful.
- **Who else:** the authors (Khoury, Muntz, Padilla). We found nobody else.
- **Killer test:** is the matrix multiplying the squared velocities still singular when the background isn't empty? If it's singular, the extra motion stays frozen. We worked out the velocity terms by hand and checked the matrix with [B_dof.py](B_dof.py).
- **What it showed:** with λ = μ = 1 the velocity terms are (1−φ²)(k·k−k²) + 2φVk + ½|v−2ka|². Here φ is the time part of the shift field and V its velocity. When φ = 0 the matrix is singular, as the paper found. For any φ ≠ 0 it isn't. That leaves ten velocities minus four coordinate freedoms, so **six motions at each point instead of five**. The extra one returns with a strength of order φ², so it interacts strongly near empty space.
- **Is it a ghost?** This count alone doesn't say so. For |φ| < 1 there's just one negative direction, the usual one that gravity's own constraint removes. For |φ| > 1 there are six. The dropped constraint also acts like a fluid with energy ρ(x) that averages to zero, so it must be negative somewhere unless it vanishes. That's the known behaviour of the related "projectable" version of Hořava gravity, but we recalled that link and didn't open a paper on it.
- **If it comes out each way:** *Extra motion returns (about 85% after this test):* the authors need to say why it does no harm, or change the set-up. *It doesn't:* the idea stays alive. Either way the audience is one group.
- **Verdict:** SMALLER. Fails condition 2, and after the test condition 3 as well. It's a day's work and might make a useful note to the authors once someone has checked it.
- **Opened:** 2608.12460 (introduction, linear perturbations section, start of the covariant section), 2604.08659 (abstract).

## Q0531: NO

- **Done already:** the quote is in 2210.06810, section "Loopholes", item 1. The proof it wants to stretch is 1706.04778. Two results already cover much of the ground:
  - 2111.11448, by Copeland and the two authors of that proof, has self-tuning models that pass Solar System limits "without resorting to non-linearities and unreliable screening mechanisms". The catch is that the empty state is slightly anti-de Sitter. The entry's note that no such model was found looks out of date.
  - 1310.5058 looks at stars in the Fab Four theory. It finds hidden forces can work there only if the Gauss-Bonnet term is negligible, with tight limits.
- **What's left:** a wider proof for theories where the hiding happens through strong self-interaction. The old proof uses the exchange of single weak particles. That tool doesn't exist once the interactions are strong.
- **Who else:** Padilla, Niedermann and co-workers, who know the problem best and have moved to the 2026 "lapse" idea (Q0529).
- **Killer test:** we didn't run one, because we couldn't find a finite one. Checking a single model settles only that model.
- **If it comes out each way:** *No-go extended (under 5% in days):* people drop a class of models many already distrust. *A working model (under 5%):* it would matter a lot, but nothing suggests a starting point.
- **Verdict:** NO. Fails condition 4, and condition 3 for the likely outcome.
- **Opened:** 2210.06810 (Loopholes, summary table), 2111.11448 (abstract, introduction, discussion), and abstracts only of 1706.04778, 1310.5058, 2009.01720, 2502.07321 and 2404.19012. We listed the papers citing 2210.06810 (31) and 1706.04778 (23).

## Q1014: NO

- **Done already:** the question is in 2209.11821, section "Subleading terms of the potential". Its appendix "Tachyon-free potentials" already shows that sums of positive terms have no unstable direction when the field metric is diagonal. 2609.03001 classifies the slopes. 2610.04858 scans 200 flux choices and finds 96% of the extrema unstable. INSPIRE lists 77 papers citing 2209.11821.
- **What's left:** the trade-off itself, and that's short.
- **Killer test:** work it out for the simplest case. Take V = A e^(−aφ) − B e^(−bφ) with b > a, slope γ = −V′/V. Then **V″/V = (a+b)γ − ab exactly**. So there's no unstable direction along the slope only if γ is at least ab/(a+b), which lies between half of a and a. [B_slope.py](B_slope.py) agrees on 200,000 random cases.
- **What it showed:** with two terms the slope can drop by at most a factor of two. With a third, positive, steeper term the limit goes away: V = x − 1.42x² + 0.63x³, with x = e^(−φ), is positive for every x > 0 and reaches zero slope with V″ > 0. So there's no general trade-off. It depends on which signs string theory allows, and the paper says F-theory's only negative term is a constant that doesn't change the slope this way.
- **If it comes out each way:** *Trade-off exists or not:* neither changes what anyone does, because the outcome is set by the list of allowed signs, which others are already mapping.
- **Verdict:** NO. Fails conditions 2 and 3. We tested toy potentials, not the full F-theory table.
- **Opened:** 2209.11821 (subleading terms, the tachyon appendix), abstracts of 2610.04858 and 2609.03001.
