# Judge's report on the three tracks

*28 December 2026. One AI judge who did none of the work. I read every report, the referee's report on the blind proofs, and the builder's proofs. I didn't referee any proof. No specialist has checked any of this.*

## Verdicts

| Track | Surprise | Evidence | Not already published | Use | Decision |
| --- | --- | --- | --- | --- | --- |
| **1. Mass that changes** | 3 for the rule, 2 for the no-go | 4 in two dimensions, 1 in four | 3 | 3 | **Go on, with one test: the blind agent's rule in four dimensions** |
| **2. Why four dimensions** | 1 | 4 for the kill | 1 | 1 | **Park** |
| **3. The charge** | 2 | 4 for the kill, 2 for the heavy limit | 2, final claim not searched | 2 | **Park. Finish the one blind test and log it** |

Scores run from 1 to 5. A high third score means we found nobody ahead of us.

**Nothing meets the bar.** Track 1 is a real but narrow step. It counts only if specialists would use it, and today it works only in two dimensions.

## Track 1

### Rule found, or no-go found?

Both, in different senses. All of this is for random webs in flat, two-dimensional spacetime unless it says otherwise.

| Question | Answer | State |
| --- | --- | --- |
| Exact average for every bounded, non-negative mass, using order and labels only | **Yes.** The blind agent's "frozen" rule, and the builder's rule U | PROVED. The first is refereed |
| And quiet for a sudden change in time, or a steady one-way drift | **Yes**, the frozen rule | PROVED and refereed. The referee's own code agrees |
| And quiet for a wall standing still in space | **Open.** The frozen rule fails. Two exact rules looked quiet, but both are told left from right, and one of them (X) blows up at a strong step | NUMERICAL |
| Only roughly right, order only, standing wall included | **Yes**, by rebuilding coordinates (rules R and M) | M's bound is PROVED, less one step not written out. Being refereed |
| Exact for every mass, including flicker finer than the spacing, and quiet | **No.** Even a rule told every position can't | PROVED twice, independently. One version refereed |
| Four dimensions, exact | **No**, even for one constant mass | PROVED. Mostly KNOWN from Gravity 13 |
| Four dimensions, roughly right | **Untested** | The noise bound is PROVED (blind Theorem 15). Nothing shows that the average is good |

**The best result is the frozen rule, not the rebuilt one.** At every stop it uses the kernel for the mass *at that point*, and it pays only for changes. It rebuilds nothing, cuts nothing off, and is one formula. It fully answers half of the first test case, and part of the second.

### Is the rebuilt rule an answer or an evasion?

**It passes the test as written, and it's an evasion. K1 fired.** "The order gives you the geometry, so use the geometry" is the founding idea of causal sets, and rebuilding coordinates is well published. A specialist would accept it as proof that a rule exists, and wouldn't use it:

- It assumes a flat, two-dimensional web before it starts. It says nothing on other webs, so it can't go into a sum over them.
- It solves a new problem for each pair of points. It isn't a law that steps along.

**It would be more than that if** one formula, defined on any web and with no coordinates, gave the right average and stayed usefully accurate. The frozen rule already does the first part. The second part, and four dimensions, are missing.

### Is the no-go interesting?

**Mostly it's "samples can't show detail finer than the samples", made exact.** Three things lift it a little:

- Two agents got the same closed-form rate, one of them blind. I checked the algebra: the two formulas are identical.
- It's sharp. A rule told every position reaches it exactly, so causal order isn't to blame.
- Adding mass step by step, as the published interacting theories do, *is* exact for every background in two dimensions. So they can't be cured while keeping that property.

**Who would change what they do:** the few people who simulate massive or interacting fields on causal sets. They'd stop asking for an exact average on every background, and put the local mass in the kernel. For smooth masses the forced noise is far too small to matter, so nobody should read this as a barrier to real matter.

One loose thread, my speculation: a *quantum* background field flickers at every scale, so "rough" may not be academic there. But if the field lives only on the points, there's nothing unseen, and the no-go doesn't apply.

### Kill tests

| Test | Fired? |
| --- | --- |
| K1. Cheap yes | **Yes**, for "approximate" |
| K2. No-go | **Yes**, but only if the class includes detail finer than the grain |
| K3. Known | **No** for the whole. The ideas behind it are known: light in fog, freezing a coefficient, Duhamel's formula. The exact final claims need another search under "parametrix" and "unbiased estimator" |
| K4. Only on paper | **Not for mass added step by step. In effect yes for the no-go**, whose forced noise is negligible for smooth masses |
| K5. Second program disagrees | **No.** But the second program for R and X came from the builder. Only the frozen rule has been checked by somebody else |

### Where the reports disagree or say too much

1. **"Yes for a step" (blind) means a step in time.** For a standing wall the same rule's noise grows, as the blind agent and the referee both found. The builder's step is a wall. Always say which.
2. **"Error falls with time" (builder) hides that the signal falls as fast.** I solved for the true wave at the builder's wall ([envelope.py](envelope.py)). At density 1, the rebuilt rule's error is **0.6 to 1.3 times the signal** from τ = 10 to 80, and exact rule X's is **1.6 to 3 times**. NUMERICAL. It doesn't get worse, and it shrinks with closer points (about 0.1 at density 16, τ = 10). So it's quiet, not accurate. For mass × spacing near 1, that's no surprise.
3. **Quiet isn't useful.** The frozen rule's noise levels off after a step in time, while the signal keeps falling. It drowns the signal at about the time when adding mass step by step goes wrong (referee, order of magnitude only, for a big step). The exponential is cured. The usable time may not be.
4. **"Put the mass at the receiver" (realism) isn't the frozen rule.** Realism's version fixes one reference mass for the whole path, and its own table shows that growing: 0.30, 0.97, 5.2. The frozen rule resets it at every stop. Realism's cosmology numbers are for the worse rule.
5. **"Order only" needs care.** U, M and the frozen rule use order and labels. X and the averaged wall rule also need left and right. The builder's order-only X is a sketch.
6. **Noise forced on smooth masses.** The builder guesses a power law, the referee an exponentially small rate. They mean different classes: a limit on steepness still allows tiny fine wiggles. Both are CONJECTURE.
7. **"No uniformly accurate rule in four dimensions" (blind)** needs features far thinner than the spacing. It says nothing against rough rules for smooth masses.
8. **"Ruled out by an electron in a trap" (realism)** is too strong. The five hours are for an electron-mass scalar, at Planck spacing, with exact relativity up to boosts of 10⁴⁵.

### The next step

**Do one thing: run the frozen rule in four dimensions, with Gravity 13's kernel K_m, by a fresh agent with new code.** It fits the reason D17 exists, which is matter in a universe whose Higgs field switched on. It also gives an independent program.

- **Cases:** a switch in time, a one-way drift, and a standing wall, which should fail. Blur the source and detector. Run the step-by-step rule beside it, far enough to see it grow.
- **First,** solve the averaged equation on its own. That separates a wrong average from noise.
- **Report noise divided by signal,** not only the noise.
- **Kill it if** the average's error doesn't shrink as points get closer, or the noise after a time switch grows exponentially, or noise beats signal no later than for the step-by-step rule.

| Other option | Worth it? |
| --- | --- |
| Another simulation in two dimensions | No. The frozen rule has one, and nobody will use R |
| Expanding universe | Only if four dimensions works |
| Forced noise for smooth masses | No. The answer is "tiny" either way |
| Accuracy bound at all times for the rebuilt rule | No. It polishes a rule nobody would use |
| An order-only exact quiet rule for a standing wall | A good question, second in line. Log it |

### Worth a paper?

**Not alone yet.** It's worth a section of one or two pages in a new version of Gravity 13, whose "leaves open" asks this very question. Put in the frozen rule, the referee's short bound for steps, the sharp no-go in one theorem, and the standing wall as open. Give the rebuilt rule a sentence. First finish the builder's referee and the search on the final claims. The referee's repairs also need a fresh reader. **If four dimensions works, write a short separate paper**, because Gravity 13 is already 60 pages.

### For a general reader

On a two-dimensional spacetime made of random points, there's a simple rule that lets a wave cope with a mass that switches or drifts steadily over time, with exactly the right average and no runaway noise. No rule can be exactly right for a mass that flickers faster than the points can show, and we don't yet have a rule we like for a boundary that stands still. We haven't shown that any of this works in our own four dimensions.

## Track 2

**Park.** The wobble is only units: area is the square root of a four-dimensional volume, and random counts scatter as a square root. Two agents agree, and definitions of "wobble" that are just as fair pick other dimensions. Sorkin and Barrow both published that scaling in 2007, turned upside down.

| Test | Fired? |
| --- | --- |
| W1. Both facts are units | Half. True of the wobble. The entangled-state fact comes from gravitons being conformal only in four dimensions |
| W2. No calculation connects them | **Yes**, as far as anyone looked. Change the field and one moves while the other stays |
| W3. Depends on the definition | **Yes** |
| W4. Already linked | No, but the wobble's scaling is KNOWN |

**Ruled out:** a shared reason for the two fours. **Worth keeping:** a proof, not refereed, that traceless matter obeys the entanglement rule at first order in every dimension. So Gravity 37 gives the edge's fixed total curvature too much credit. That's a wording fix for its next version, not a paper. The step saying that gravitons in six dimensions aren't conformal is the agent's own reading of a source.

**For a general reader.** Two of our calculations both singled out four dimensions, so we asked whether they had one cause. They don't: one is a matter of units that others had already noticed, and the other is a special symmetry of gravity's waves. The match is a coincidence of small numbers.

## Track 3

**Park.** All three tests fired.

- **C1.** At the lightest mass tested, the gap runs from 1.3% to 4.3% with the shape of the field.
- **C2.** The first heavy-particle correction drifts smoothly with dimension and vanishes near 3.23, which means nothing. Our case looks close partly by luck.
- **C3.** The one derived formula misses by 0.5 to 4.3 points, worse than simply guessing "equal".

**Ruled out:** a hidden identity, and a one-line formula for the gap. **Survives:** for very heavy particles the two charges should meet. That's ARGUED only, and unsurprising, since a heavy star behaves like charged dust.

**The blind test can't reopen this track.** I'm saying so before seeing its result. The prediction leans on a fit to old data for all but its first term. A pass mildly supports the heavy limit. A miss means that the limit or the fit is wrong. Log it either way. Nobody has searched for the heavy-star numbers in other dimensions, so don't call them new.

**Who would use it:** people who test whether weak gravity prevents naked singularities. They'd stop quoting the match as an exact clue, which Gravity 32 already tells them.

**For a general reader.** The charge at which hidden singularities stop forming sits within about 2% of a value suggested by quantum gravity, and we looked for one exact reason. There isn't one for the particles tested: the gap changes with the shape of the field and the number of dimensions. The two should agree only for very heavy particles, and that's still an argument, not a proof.

## Joining the dots

Only Track 1's frozen rule and no-go go forward. From Track 2, pass on "traceless matter works in every dimension" as a side note. Pass on nothing from Track 3.
