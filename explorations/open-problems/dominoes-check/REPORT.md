# Are our best dominoes real?

Checked 26 and 27 December 2026 by one AI agent. No specialist has checked any of it, and nobody has refereed the calculations here. A "domino" is one piece of work that would move several open problems.

## The short answer

**Nothing here meets the bar of a breakthrough, and nothing here is worth more than checking the published link between hidden singularities and the weak gravity conjecture.**

- Four are already done by other people: K01, K03, K08, K13.
- Four are real but small: K02, K06, K10, K12.
- None earned a plain OPEN. Four still have open work in them, but it is modest.

| Domino | Standing | Chance we finish what's left | Kill test |
| --- | --- | ---: | --- |
| K02 Prove the missing steps in a black hole count | SMALL | 80% | Survived |
| K03 How longest chains through random spacetime points vary and spread | TAKEN | 75% | Killed by a 2003 thesis |
| K06 One number for both runaway inflation and rare black holes | SMALL | 60% | Headline false, question underneath survives |
| K08 An exact computer judge for holographic entropy rules | TAKEN | 50% | Works, but already published |
| K10 Exact numbers for closed two-dimensional universes with an observer | SMALL | 10% | Survived, looks unrewarding |
| K12 Open code to follow round charged black holes to their inner edge | SMALL | 35% | Not run |
| K13 Hunt for a two-person Bell inequality that quantum theory cannot break | TAKEN | 3% | Killed by published lists |
| K01 One formula for how graviton noise blurs any quantum object | TAKEN | 90% | Killed by a 2024 paper |

The chances are judgement calls for AI agents on a four-core machine over a few days. For the four TAKEN ones, the chance is for the small leftover, not the original idea.

## If we could only do one

**K06, and only the part that's left.** Find a smooth energy curve that fits the Big Bang's afterglow, makes plenty of black holes, and doesn't inflate forever. A published paper asks for this. If it works, a small group of model builders can drop a worry. If it fails, they learn something they don't expect.

**K02 is the safest to finish**, but it only makes a trusted formula more rigorous.

**Is either worth more than the singularity link? No.** That link joins two big questions: whether nature hides its singularities, and whether gravity must be the weakest force. Finding a hole in it, or making it firm, would matter to both groups. K06 matters to one small group, and its likely answer is the one people expect. This is a judgement, not a calculation. We did not check the singularity link itself here.

## One by one

### K02: Prove the missing steps in a black hole count

**SMALL.** A formula that counts the hidden states of certain black holes has been checked by computer but has three unproved steps. The paper itself lists them. They look provable with textbook facts about symmetry groups.

- **Who would use it:** Mathematical physicists who count black hole states. They could cite a theorem instead of a numerical check. They would still have to assume that this solution is the dominant one.
- **Cheapest way to kill it:** Compute the matrix whose inverse must stay bounded, for all four classical families of groups (A, B, C, D) in the N=4 theory, and see whether its smallest eigenvalue drifts to zero or misses the predicted limit.
- **What happened:** Survived. NUMERICAL, sizes 10 to 80, our script only. The smallest eigenvalue settles on the predicted value (0.343 predicted at one test point; B, C, D give 0.348, 0.338, 0.348 at size 80) and the inverse settles too. Not a proof.
- **Likely boring outcome:** A short rigorous note. The entropy does not change. The authors use AI tools too, so they may get there first.
- **Closest work:** 2612.35637 (opened): the source, which lists the three steps as assumed or conjectured. 2612.11902, 2608.18209 and 2612.14135 (abstracts only) are nearby and we saw no proof in them.
- **Searched:** arXiv, INSPIRE citation list of the source (0 citations), 26 and 27 December 2026.

### K03: How longest chains through random spacetime points vary and spread

**TAKEN.** In a universe made of random points, the longest chain of cause and effect acts as a clock. How accurate is it? The answer already exists in a different field, the study of growing surfaces, and people working on discrete spacetime may not know that.

- **Who would use it:** The small causal set community. They could quote the known numbers instead of running new simulations.
- **Cheapest way to kill it:** Search the surface-growth literature for the same problem under another name.
- **What happened:** Killed. Praehofer's 2003 thesis, chapter 7, sets up exactly this problem, with its relativistic symmetry, and measures the spread exponent: 0.240(1) in two space dimensions and 0.1665(20) in three. He used square and cube shaped islands, not round ones. Standard growth theory then gives the bundle width power, about 0.62 and 0.58 (our inference).
- **Likely boring outcome:** A round-island run gives the same powers. The chance given is for that leftover.
- **Closest work:** M. Praehofer, PhD thesis, LMU Munich, 2003, ch. 7 (opened). 2611.09056 (opened) already states the surface-growth link. Zenodo 21605607 (title and description only) is a 2026 numerical study.
- **Searched:** arXiv, INSPIRE, Zenodo, GitHub, and the thesis itself, 26 December 2026.

### K06: One number for both runaway inflation and rare black holes

**SMALL.** A flat stretch in the energy curve that drove cosmic inflation can make black holes. It may also make inflation run forever somewhere, which spoils predictions. A 2025 paper asks whether you can have the black holes without the runaway. In simple models it looks easy. Nobody we found has shown it with a smooth curve that also fits the Big Bang's afterglow.

- **Who would use it:** People who build models where early black holes are the dark matter. They could stop worrying about runaway inflation, or learn which shapes to avoid.
- **Cheapest way to kill it:** Work out both quantities for the simplest curves and see whether plenty of black holes always comes with endless inflation.
- **What happened:** The domino's headline is FALSE for realistic models: 2507.15522 itself gives a model where the rate that sets black holes is 32.7 but the rate that sets runaway is 0.4, so one number does not do both. The question underneath leans to yes. For a gently sloping shelf with 2 e-folds of inflation, the runaway rate is about 25 to 100 (endless needs 3 or less) while the black hole fraction runs from 1.8e-5 to 1.3e-16. NUMERICAL, toy model, slow roll, no fit to data, unrefereed.
- **Likely boring outcome:** Yes, you can have both, as most experts would guess.
- **Closest work:** 2606.30087 (relevant sections opened) already maps the runaway region for flat and tilted wells and gives black hole fractions for the flat one. 2507.15522 (opened) asks the question.
- **Searched:** arXiv, INSPIRE citation lists, 26 December 2026.

### K08: An exact computer judge for holographic entropy rules

**TAKEN.** Some rules about quantum information hold only in universes that work like holograms. The proposed tool would say true or false for any rule. That method and several public programs now exist. What is left is rechecking old verdicts.

- **Who would use it:** The groups listing these rules. Some of the cases rejected in 2024 rested on a claim now known to be wrong, so they need a second look.
- **Cheapest way to kill it:** Build the judge from the published method and time it on known rules and on the smallest disputed family.
- **What happened:** It works, so the method is real, but it is not ours. It got every known test case right, including the example that defeats older methods. In the smallest disputed case (3,3;1), coefficients (0,0,3) came out TRUE and (1,1,2), (2,2,1), (3,3,0) came out FALSE. NUMERICAL, one method, no breaking geometry checked separately. Time roughly doubles or worse with each extra term: 48 seconds at 9 terms, and the next interesting case has 27.
- **Likely boring outcome:** A few verdicts are confirmed by a better method. The chance given is for that recheck, small cases only.
- **Closest work:** 2612.19239 (opened): the method and the way to build counterexamples. Zenodo 24752793 (record and README read, unrefereed) claims an answer to Q0100. Public code: ahippelainen/unscaled-contraction-public, c0mpli/hecate, SergioHC95/Holographic-Entropy-Cone (READMEs read). 2408.04741 (opened) holds the verdicts that need rechecking.
- **Searched:** arXiv, Zenodo, GitHub, 26 December 2026.

### K10: Exact numbers for closed two-dimensional universes with an observer

**SMALL.** Toy universes with two dimensions can be solved exactly. The hope is to see what quantum gravity does near a big crunch. The source paper already shows the simplest signal stays finite all the way there at first order. The full answer near the crunch is still open.

- **Who would use it:** Specialists in toy models of quantum gravity. They would learn whether the toy crunch is softened by quantum effects.
- **Cheapest way to kill it:** Estimate how close to the crunch you must go before the unsolved effects matter.
- **What happened:** Bad news for the idea. The relevant sum grows only like the logarithm of the distance to the crunch (measured slope 0.308, predicted 0.306, fixed weight rather than the full integral). So the new effects matter only double-exponentially close to the crunch (our inference). The answer to the second linked problem also depends on which energy window you choose.
- **Likely boring outcome:** Nothing visible happens until you are absurdly close to the crunch.
- **Closest work:** 2501.02632 (sections opened): the first-order result, with the near-crunch analysis left for later. 2612.37835 (opened, keyword search) has no near-crunch result we could find. 2611.03789, 2505.20390 and 2511.09624 were keyword-searched only.
- **Searched:** arXiv, INSPIRE citation list (102 papers, first 60 read by title), 26 December 2026.

### K12: Open code to follow round charged black holes to their inner edge

**SMALL.** Charged black holes have an inner edge where Einstein's equations might stop predicting the future. Whether they do depends on how fast ripples die away outside. Full simulations exist, but nobody has cleanly surveyed the hardest cases near the maximum charge.

- **Who would use it:** People working on whether general relativity always predicts the future. They mostly rely on simplified ripple calculations and would learn whether those can be trusted.
- **Cheapest way to kill it:** Reproduce one published simulation with a heavy field and compare its fading rate with the simplified calculation.
- **What happened:** NOT RUN. It takes longer than a few minutes. The 2018 paper already says the simplified rate describes its full simulations well, so the expected result is agreement.
- **Likely boring outcome:** The simplified rates are confirmed and the hard corner stays out of reach.
- **Closest work:** 1810.00886 (opened): the main full simulations, done with the authors' own code. Its addendum 2012.08413 (abstract only) says existing codes cannot settle the near-maximum cases. 2610.31691, 2603.28861 and 2412.14618 are abstract only.
- **Searched:** arXiv, INSPIRE citation list (71 papers by title), 26 December 2026.

### K13: Hunt for a two-person Bell inequality that quantum theory cannot break

**TAKEN.** Bell tests show nature is not ruled by hidden everyday causes. Is there a test for two people that even quantum physics cannot win? The proposed search has been done on millions of cases, and quantum physics won every one.

- **Who would use it:** Quantum foundations researchers, but they already have the result.
- **Cheapest way to kill it:** Look for published lists where every inequality has been tested.
- **What happened:** Killed. A Zenodo record from October 2026 gives exact violations for all 49,358 and 4,327,233 classes in two published lists (record page read, files not checked). 2004.07673 also shows that one common kind of upper bound can never prove a test is unbeatable. One list of about 129 million classes has no test we could find, but no reason to expect a surprise.
- **Likely boring outcome:** More lists, all beaten by quantum physics. The chance given is for finding an unbeatable one.
- **Closest work:** Zenodo 23538697 (Takimoto, 2026, record page read), 2212.03212 (opened), 2612.25647 (opened), 2604.22859 (keyword search), 2004.07673 (opened).
- **Searched:** arXiv, Zenodo, GitHub, 26 December 2026. One active AI-agent project was only partly readable.

### K01: One formula for how graviton noise blurs any quantum object

**TAKEN.** Gravitational waves should very slightly blur an object that is in two places at once. The proposal was one formula covering every case. That formula is already in print in general form.

- **Who would use it:** A few theorists could use it to settle small disagreements. No experiment could see the effect, which is about 3e-27 at most.
- **Cheapest way to kill it:** Search for a general formula that takes any source, timing and wave state.
- **What happened:** Killed. 2407.02567 gives the blur for any conserved source and any timing, straight from the wave noise. 2607.20867 has the exact result for empty space and squeezed waves. What is left is putting special cases in: a moving warm bath, two systems side by side, an electron's current.
- **Likely boring outcome:** A tidy note of special cases. The chance given is for that note.
- **Closest work:** Danielson, Satishchandran and Wald, 2407.02567 (opened). 2607.20867 (opened).
- **Searched:** arXiv, INSPIRE citation lists, 26 December 2026.

## Dominoes we missed

We read the top 100 problems and kept two. Neither is clearly better than the list above. We dropped a third set, on universes with tiny hidden dimensions (Q0149, Q0204, Q0206, Q0905, Q0997), because no single calculation we could name would settle even one of them.

### A. Look for missing light particles in unfolded hidden spaces

One form of the weak gravity rule says every possible charge has a light enough particle. All known failures use a hidden space folded onto itself. Look for a failure without folds, by counting membranes on hidden spaces layered from doughnut shapes with no consistent marked starting point (genus-one fibrations). If a charge has no massless particle before the last dimension is curled up, the rule fails after it is.

- **[Q0894](https://arxiv.org/abs/2108.08309), could settle:** one such space with a missing charge breaks the rule without folds, which is exactly what the problem asks for. Finding none only narrows it.
- **[Q0996](https://arxiv.org/abs/2102.01111), narrows:** each failure comes with a measured gap between allowed charges, so the scan shows how big the gap gets in this class. It can't prove a universal limit.
- **We cut Q1008.** 2108.08309 already found the directions it asks about, and a zero count doesn't show that no unprotected particle exists. The same warning applies to Q0894.

**Kill test, run:** the simplest cases have no missing charge. With a flat two-dimensional base and three-way loops, there are always 162 to 189 charged massless particles. With four-way loops, both charges appear (108 and 90, or 140 and 70). The totals match the known shape of each space in the three cases we cross-checked. This is unrefereed, and the three-way formula was recalled rather than copied from an opened source.

**Closest work:** 2212.10573 (opened in part) tested spaces with up to four size settings and found no failures. 2502.14951 (opened in part) links failures to missing charges and discusses a possible gap of 21, but says it has no direct geometric construction. So the easy ground is covered and a scan would need harder spaces. **SMALL to OPEN, about 10% for finding a failure.** The likely outcome is another list with no exceptions.

### B. Test the many-axion rule on real string shapes

Axions are light particles that string theory predicts in large numbers. The weak gravity rule is clear for one axion and disputed for many. Take the public database of hidden shapes, work out each one's axion data, and test each proposed rule.

- **[Q0357](https://arxiv.org/abs/2505.15884), narrows:** a rule that fails in a trusted example is out. Passing doesn't prove a rule.
- **[Q0318](https://arxiv.org/abs/2203.08026), narrows:** the same data gives the longest distance the axions can roll, which is what many-axion inflation needs. It says nothing about models outside the database.

**Kill test, not run:** repeat it for shapes with two axions. If every proposed rule agrees there, it can't choose between them.

**Closest work:** 1603.01259 (abstract read, text searched) already has the roll distance for shapes with up to four size settings, at most about 0.3 in natural units. 2606.21650 (text searched) scans a related many-axion bound and says there's more than one way to define it. 2611.25026 (abstract only) says bound states of branes matter, which a simple scan would miss. **SMALL, about 40% for a useful table.** The likely outcome is that the answer depends on which effects you count.

## Two things worth passing on

- **Causal set researchers:** the clock-accuracy numbers they want are in Praehofer's 2003 thesis, chapter 7, with the island-shape caveat above.
- **Entropy-rule researchers:** some 2024 rejections in 2408.04741 rest on a completeness claim that 2612.19239 shows is wrong. Those cases should be rechecked. Our quick run still rejects three in the smallest family.

## What we didn't do

- INSPIRE exact-phrase searches returned nothing even for papers we knew existed, so we ignored them and used arXiv searches and citation lists.
- "We found no earlier example" means in the places listed on those dates.
- Entries marked "abstract only" or "keyword search" may contain more than we saw.
- One relevant AI-agent project on GitHub could not be read in full. It may overlap with K13 or others.
