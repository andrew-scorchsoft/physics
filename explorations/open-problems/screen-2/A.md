# Scout A: gravity and entanglement

**28 December 2026.** One agent, unrefereed. Each test was run once, with a second method only where the text says so. Nobody else has checked any of this. The pass mark is in [README.md](README.md).

| Problem | Verdict | Condition it fails | In one line |
| --- | --- | --- | --- |
| Q0855 · Is empty space the most entangled it can be, with gravitons? | **SMALLER** as worded. **GO, narrowly,** for the sharper version below | 3 as worded: our test already points to "no" | Half of the graviton sector matches the rule exactly and the other half misses it by a definite amount |
| Q0986 · Observer entanglement in de Sitter space and strong subadditivity | **NO** | 2 and 3 | A short scan finds violations. Few people would change course |
| Q0008 · Sorkin-Johnston state and the microwave sky | **NO** | 3 | Wrong slope, and too weak by about 97 powers of ten |
| Q0935 · Direct-action general relativity | **NO** | 4 | No finite calculation decides it, and gravity has solutions with no objects in them at all |

## Q0855: SMALLER as worded, GO for a sharper version

**The question.** Jacobson (1505.04753) showed that Einstein's equations follow if the entropy of a small ball, at fixed volume, doesn't change to first order. Visser's thesis (1908.05469, "Higher order perturbations") asks whether empty space is a true maximum, and what gravitons do to the argument. Jacobson's paper lists the graviton question too.

**Done already**

- **1710.07379** (Jacobson, Senovilla, Speranza) worked out the area lost by a small ball in a gravitational field with no matter. They expected the Bel-Robinson energy, E² + B², and didn't get it. They leave open how to choose the ball's shape.
- **2306.01837** (Jensen, Sorce, Speranza; 197 citations) says a state of greatest entropy exists for a ball, but it's the thermal state of a "boost-like" flow, not empty space. That rests on their assumption A4, that such a state exists. For gravitons they say: "We relegate it to future work".
- **1908.01800** (Benedetti, Casini) maps gravitons in a ball to simple radial waves, one for each angular mode and parity. That fixes the vacuum's own entanglement Hamiltonian exactly.
- **2607.20678** (Satishchandran, Sorce, July 2026) tests the same assumption, but on light cones. For a massless scalar field, only the vacuum works there. They say the case of an ordinary slice of space is open, and that it isn't known whether their graviton states fit in the vacuum's Hilbert space.
- **2601.07915** (Chandrasekaran, Flanagan, sec 8.3) says in words that empty space won't be thermal for gravitons, because linear gravity isn't conformal.

**What's left.** The second-order calculation. We found nobody who has done it. Searched on 28 December 2026: arXiv, INSPIRE (including papers citing 1908.05469, 1710.07379, 1601.00528, 1908.01800 and 2607.20678, and part of the lists for 1505.04753 and 2306.01837) and one Zenodo query, which returned nothing relevant near the top.

**Who else is on it.** Satishchandran and Sorce are closest and active. Jensen, Speranza, Chandrasekaran and Flanagan also have the tools. We found nobody saying they're about to publish this.

**Test that could kill it.** Take a gravitational wave in a flat ball. To second order, work out the area lost at fixed volume. Use the shape rule that 2306.01837 suggests: choose the edge that makes area minus (2/R) × volume stationary, allowing it to move in space and in time. Call the result Q. Compare it with the vacuum's entanglement Hamiltonian K. If empty space is a maximum, Q has to equal K. If they differ, a small change to the graviton state can raise the entropy at first order.

**What it showed** (NUMERICAL: exact algebra, but only for l = 2 and 3 with three radial shapes each. [Script](A-graviton-area.py))

1. **Waves in the shape of space (no motion at that instant): Q = K exactly,** for both parities. The stationary edge is what makes it work.
2. **Waves in the rate of change of space: Q is bigger than K.** For odd parity the excess is X = (1/R) × ∫ P² dr, up to a fixed positive factor, where P is the radial wave. Even parity has a similar positive term.
3. **It agrees with the published small-ball numbers.** With the stationary shape, 1710.07379's formulas give an area loss of 4πR⁶/420 × (E² + 4/3 B²). Ours gives the same. The B half was checked by computer, the E half by hand. The vacuum's K gives 4πR⁶/420 × (E² + B²), which is Bel-Robinson. So the choice of shape cures the E half of their puzzle and leaves an extra third in the B half.
4. **The excess looks hard to define away.** For odd waves no change of edge or slice helps at this order, because nothing of that parity can couple to them. Local terms quadratic in the extrinsic curvature don't have the right dependence on l either. That's a pen-and-paper argument.
5. **Classical waves still lower the entropy.** Q came out non-negative in every case tried.
> **Corrected on 28 December 2026: the numbers in point 6 are FALSE.** They leave out Q's zero-point energy. The [blind check](../../most-entangled/checks/blind.md) gets larger gaps: 0.0327 per mode at l = 2, not 0.0120. The total grows like ⅛ (log l_max)², not ¼ log l_max, and reaches about 4.5 by l = 200, not about 1. The conclusion that it has no limit still stands. We've kept the original text below.

6. **The boost-like state seems to be out of reach.** For odd gravitons, the relative entropy between empty space and the state built from Q falls as 1/(8l²) per mode. There are 2l+1 modes for each l, so the total grows like ¼ log(l_max) without limit. The numbers come from exact phase shifts ([script](A-graviton-gap.py)). A finite-difference box, extrapolated to infinite size, agrees to 0.1% for l = 2, 8 and 16; at the fixed size the script prints, it sits about 14% low. The overlap per mode falls as 1/l² too ([script](A-graviton-overlap.py)), so the total overlap is zero. Then no state in the vacuum's Hilbert space has this flow, and assumption A4 fails here. An ordinary massless scalar field with minimal coupling has the same term with the opposite sign, and fails the same way.

**The strongest arguments against it**

- **Experts may shrug.** Gravitons aren't conformal, and fields that aren't conformal were already known to be awkward for Jacobson's argument (1601.00528). Two papers already say that empty space isn't the thermal state here.
- **The growing gap is tiny in practice.** Up to l = 200 the odd modes add about 1 unit of entropy, and only logs after that, against about 10⁶⁴ for the area of a millimetre ball. Someone could call it a correction to be absorbed at the edge.
- **Satishchandran and Sorce could do the slice-of-space version quickly.**

**The sharper version (GO, narrowly).** *Is there any geometric quantity that, held fixed in place of volume, makes empty space a maximum for gravitons as well as matter? And does the "boost-like" thermal state exist on an ordinary slice of space?* We found neither published. First steps: prove Q = K + X for every l, finish the even-parity gap, then either find the replacement for volume or prove that there isn't one. Against the five conditions:

1. **Open:** yes, but the light-cone version was settled in July.
2. **Matters:** to a named group, those who derive gravity from entanglement (Jacobson, Visser, Speranza, Alonso-Serrano, Liška) and those who build algebras for regions in gravity. It's one field, not all of physics.
3. **Not foregone:** a replacement for volume, about 25%. A clean proof that no local one exists, about 45%. Unclear, about 30%.
4. **First calculation:** done above.
5. **Second method:** yes. Do it on the light cone, or with a lattice of radial waves.

**If it comes out one way.** If a replacement exists, it becomes the right thing to hold fixed when deriving gravity from entanglement, and people would switch to it.

**If it comes out the other.** If none exists, "empty space is the most entangled state" fails for gravity's own waves. Papers that assume a greatest-entropy state for a general ball would need a cutoff or a different argument.

**Odds for the question as worded:** 95% that empty space isn't a strict maximum at fixed volume once gravitons are allowed any quantum state. The other 5% is for a slip of ours, or a better definition of the ball.

**Not checked:** a general-l proof, the even-parity gap, whether adding the observer's own energy changes point 6, and a cosmological constant.

**Opened:** 1908.05469 (outlook), 1505.04753 (abstract, search for gravitons), 1710.07379 (secs 1, 3, 4, parts of 5 and 7), 2306.01837 (secs 2.1, 3.3, 4, 5.4, 6.1), 1908.01800 (abstract, contents, sec 6), 2607.20678 (secs 1, 5, 6), 2601.07915 (abstract, sec 8.3), 1812.01596 (keyword search). Abstracts only: 2602.22153, 2501.08308, 2403.18937, 2502.02633, 2610.22398, 2611.11006, 2601.07910. Also 1601.00528 (abstract, introduction).

## Q0986: NO

**Done already.** 2508.14478 (sec 3.3) finds the conditions for tiny boosts: its free constant N must be at least cosh(πμ), and below a second limit from unboosted regions. For finite boosts it reports that strong subadditivity holds "in all cases we have tested" if regions are limited by light travelling through the bulk. It asks for the complete condition. 2511.16098 (sec 5) reports that a different, geodesic entropy always violates the boosted rule.

**What's left.** Only the finite, lopsided cases.

**Who else is on it.** The two groups above. None of the six papers citing 2508.14478 answers it, going by their titles.

**Test that could kill it.** Pick four points in order round the horizon, each pair joined by a real bulk geodesic, and look for a violation.

**What it showed** (NUMERICAL, [script](A-observer-ssa.py))

- For the four horizon positions where both limits on N can be met (α = 0.15 to 0.7), between 0.3% and 1.4% of random boosted sets break the rule. Unboosted sets never do.
- One example, rechecked separately to 40 digits: α = 0.5, μ = 0.3, angles (0, 1.25, 2.35, 3.08), times (0, 0.57, 0.94, 0.67). The sum that should be positive is −0.50, −0.44 and −0.35 for N = 1.48, 3.18 and 6.82.
- For α above π/4 the paper's own two limits on N can't both be met.
- The violations need regions close to the bulk light cone. In a smaller scan of three cases, none appeared when every geodesic was longer than about 0.6α.

**Why it's a NO.** The answer is "not for every region", and it took minutes. Similar failures are known when holography is cut off at a finite wall, so experts would blame the wall or restrict the regions. It fails condition 2, and now condition 3. It's worth a short note to the problem's entry, not a round.

**If it comes out each way.** Violated (95%): the authors would narrow the allowed regions. Obeyed under some natural restriction: a useful consistency check for one proposal.

**Opened:** 2508.14478 (sec 3.3 and the section on bulk and boundary causality), 2511.16098 (sec 5, the strong subadditivity part).

## Q0008: NO

**Done already.** The source (2311.14881, "Primordial Quantum Fluctuations") only says that correlations beyond the horizon were found and that it would be interesting to follow them up. None of its five citing papers does, going by their titles. Our own work on these states ([no shared vacuum](../../no-shared-vacuum/README.md)) covers noise on random webs, not this spectrum.

**What's left.** Nothing hard. In a smooth, evenly expanding universe the state can be worked out one wavelength at a time.

**Who else is on it.** Nobody we found.

**Test that could kill it.** Compute the spectrum for a universe with radiation, matter and dark energy, and compare its slope, size and timing with the microwave sky.

**What it showed** (NUMERICAL, one method, for a massless field, [script](A-sj-cmb.py))

- **Slope.** On the scales that matter the power rises as about k³ to k⁴. The sky is almost flat: the slope is −0.035.
- **Size.** At most about 10⁻¹⁰⁶ on those scales, against 2 × 10⁻⁹. Nothing in this set-up stretches the ripples, so they're only as big as they'd be in empty space today.
- **Timing.** The microwave peaks need waves that all start in step. Here the shorter ones are mostly out of step.
- **It depends on when you stop the clock.** Change the final time from today to far in the future and the long-wave spectrum changes by powers of ten. So the state isn't a unique prediction anyway.

**Why it's a NO.** The correlations beyond the horizon are real but useless for this. It fails condition 3. What this doesn't cover: the state on a random web, or density ripples treated in full. Neither looks likely to supply 97 powers of ten.

**If it comes out each way.** No match (over 99%): nobody changes course, though people who cite the idea could stop. A match would have been sensational.

**Opened:** 2311.14881 (the primordial fluctuations section).

## Q0935: NO

**Done already**

- 2206.00558 (sec IV) says weak-field versions exist, including one that gives the first corrections to Newton for any number of bodies, and that "no absorber formulation of full general relativity has been found so far".
- 1205.4417 has such a model, matching general relativity at that first order.
- From background knowledge, not opened here: removing the field to get a direct action between bodies (a "Fokker action") is a standard step in calculating binary orbits, and is done to high order. So order by order, the conservative part exists.

**What's left.** An exact version with waves, or a proof that there's none.

**Who else is on it.** Two essays from July 2026 (2607.08134 and 2607.21649) discuss the idea. 59 papers cite 2206.00558. We looked at the newest 25 titles and saw no attempt.

**Test that could kill it.** Ask whether gravity has solutions that no set of objects could produce.

**What it showed.** An argument, not a calculation. Einstein's equations have solutions with no matter at all: black holes, and waves that meet and scatter. A theory whose only variables are objects can't contain them. So exact equivalence fails, and what's left is an extra rule that the universe absorbs every wave. That's a choice about boundary conditions, not something to prove.

**Why it's a NO.** It fails condition 4: there's no first calculation whose result would decide it. It's also weak on condition 2. The source itself says the choice of description gives identical outcomes for electromagnetism, so experiments on gravity and entanglement would go ahead unchanged.

**If it comes out each way.** A full theory (under 3%): a new loophole in how those experiments are read. A no-go beyond the argument above (about 10%): the loophole closes, which most people already assume.

**Opened:** 2206.00558 (sec IV.C and the weak-gravity section), 1205.4417 (abstract, introduction), 2607.08134 and 2607.21649 (abstracts).
