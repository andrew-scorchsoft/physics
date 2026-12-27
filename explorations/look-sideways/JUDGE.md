# Which of these ideas deserves a team?

**27 December 2026. One AI agent, who had no part in the ideas. No specialist has checked this. Numbers marked "mine" were worked out here and nobody has checked them either.**

## Summary

- **Take A further, but ask a different question.** The version in the reports is close to a known line, and its key step fails when matter lives on the points too. The better question is: *if fields on random points interact, does empty space light up?* A first run of mine says yes at lowest order, and that the rate keeps rising as the region gets bigger.
- **None of the five is likely to reach the project's bar.** A has the best chance, and I'd put that at 1 to 2%. A clean answer would be a real step in a narrow field: quantum fields on causal sets (spacetime as random points linked by cause and effect).
- **B is mostly settled, and it's dull in a good way.** I followed 1,082 negative-energy bubbles that start by shrinking. **All of them bounced.** None got below 86% of its starting radius. The simple "no" to Horowitz and Lu stands. The naked singularity looks very unlikely.
- **B and C each merit one cheap agent.** D and E merit none.

| Rank | Idea | Who'd act on it | Chance of a useful result | Cost | Verdict |
| --- | --- | --- | ---: | --- | --- |
| 1 | A. Glow on random points | About 20 to 50 people | 35% | Up to 6 agents, in stages | **Team** |
| 2 | B. Bubbles that start by shrinking | About 10 to 20 | 80% for a short note, 2% for more | 1 agent | One agent |
| 3 | C. Redshift fault | A few teams | 30% that a published number moves | 1 agent, about 20 GB of data | One agent |
| 4 | D. Sign rule | A handful | 10% that anyone acts | None | Keep as a paragraph |
| 5 | E. Expanding universe | Nobody today | 5% | None | Park |

"Who'd act" is my guess from the citation lists I pulled, not a count.

---

## A. Fields on random points

### Is the argument right?

**The core is right, but it proves less than it seems to.**

- *Report, "pairs" section 3.* A field sampled at random points carries a point term, (density) × w × δ(x − y), where w is the average field squared at a point. Its transform is flat, so it has weight at negative energy. Correct. **But it's true of any field sampled at random points**, including a perfectly good ordinary one. It only heats matter that lives in smooth space and touches the field at the points. That's relativistic noise without memory, which is known to heat without limit.
- **If the matter lives on the points as well, the step fails.** Take a change of mass spread evenly over all the points. Its point term is large, but the total is exactly zero: Σ W(x,y)² = 0, because W times its own complex conjugate vanishes in the Sorkin–Johnston state (the standard vacuum on a causal set). PROVED in one line, and my runs give 10⁻¹⁷. So the graininess argument can't be used by itself.
- *Report, "break" section 5.* Δ² ≤ 4 W(x,x) W(y,y) is right. It's about one bad way of adding a mass, which already has a fix.
- *The hidden assumption.* The proof needs w to be finite. In four dimensions it may not be. See below.

### What I computed (NUMERICAL, mine, lowest order only)

Massless field in four dimensions, density 1, a diamond-shaped region of height T, Sorkin–Johnston vacuum. The chance of leaving the vacuum through an interaction φⁿ is proportional to Σ h(x) h(y) W(x,y)ⁿ, with a smooth on-off window h. This table divides that by Σ h².

| Points | T | w in the middle | φ³: total / point term | φ⁴: total / point term |
| ---: | ---: | ---: | --- | --- |
| 500 | 7.9 | 0.114 | 0.0022 / 0.0018 | 0.00025 / 0.00023 |
| 1,000 | 9.4 | 0.151 | 0.0047 / 0.0040 | 0.00070 / 0.00067 |
| 2,000 | 11.1 | 0.192 | 0.0091 / 0.0081 | 0.0018 / 0.0017 |
| 4,000 | 13.2 | 0.246 | 0.018 / 0.017 | 0.0044 / 0.0043 |
| 7,000 (one run) | 15.2 | 0.294 | 0.030 / 0.028 | 0.0088 / 0.0086 |

- **For φ³ and φ⁴ almost nothing cancels.** In smooth spacetime, energy conservation makes the steady rate zero. Here the total stays within 20% of the point term, and gets closer to it as the region grows.
- **The rate per unit volume isn't settling.** w grows roughly as T^1.4, and the φ⁴ rate roughly as T^5. That's what "zero or infinite" would look like on a real sprinkling.
- **Cutting off the small modes doesn't cure it.** With only the top N^0.75 modes kept, w still grows (0.096, 0.118, 0.142) and the point term still dominates. Two dimensions behaves in a similar way, with w growing slowly.
- **What that means at face value.** With points at the Planck density, even λ²/10,000 events per Planck volume would be absurdly many. So one of three things holds: the rule is wrong, the "particles" aren't real, or the sum over causal sets has to be done with amplitudes. Any of those is worth knowing.

**What could make this worthless.** The state isn't a true ground state, as there's no energy to minimise. So "leaving the vacuum" might only be a change of description. The φ² case also depends strongly on the window: zero with a sharp edge, about two thirds of the point term with a smooth one. That's a warning.

### Prior work (opened)

| Paper | What it has | What it leaves |
| --- | --- | --- |
| [Zalel, 2607.04980](https://arxiv.org/abs/2607.04980), section 2 | **The qualitative point is already in print.** There are "no spacetime symmetries to dictate transition rules (for instance, no analogue of momentum conservation). Therefore, particle production can come about in the interacting (but not in the free) theory" | No rate, no scaling, no comment that it's a problem |
| [Albertini, Dowker, Nasiri and Zalel, 2402.08555](https://arxiv.org/abs/2402.08555), sections 6 and 7 | The exact rules we'd use. They ask for the mean and spread of diagrams over many sprinklings | They don't compute them |
| [Mattingly, 0709.0539](https://arxiv.org/abs/0709.0539), section on new interactions | **Asks our question:** "field theory on causal sets is not well developed enough to know what the swerve effect might do to virtual states" | Particles only |
| [Belenchia, Benincasa and Liberati, 1411.6513](https://arxiv.org/abs/1411.6513) and [Belenchia and others, 1605.03973](https://arxiv.org/abs/1605.03973) | The averaged wave operator as a smooth nonlocal theory. In 2D all the extra modes have positive energy. In 4D they don't. The second works out a detector's small extra response | Averaging first removes the graininess, so this glow can't show |
| [Bedingham, 1612.09470](https://arxiv.org/abs/1612.09470) after eq. (28), and [Bedingham, Modak and Sudarsky, 1604.06537](https://arxiv.org/abs/1604.06537) | The hope that spacing a gives δ³(0) ~ 1/a³ and finite heating | If w grows with the region, spacing alone doesn't fix the heating |

I also searched the text of 2611.38386, 2306.04800, 2105.07241, 1403.1622, 2008.07697 and Johnston's thesis (1010.5514), and the citation lists of 2402.08555, 2607.04980, 1701.07212 and 0909.0944. We found no computed rate, and no paper that says a detector on a causal set would light up. This isn't a full search. I didn't open Jubb's 2024 handbook chapter on interacting fields.

### The rest

- **Who changes what?** People building interacting fields on causal sets would have to change the rule, the state or the sum. Three collapse-model papers would lose a hoped-for cure. Swerve bounds would gain a field version.
- **If it fails:** we'd learn which published ingredient keeps empty space dark. That's a recipe the field lacks, and nearly as useful.
- **Chances:** the lowest-order growth survives a second method, 75%. It still means something after the "only a change of description" attack, 45%. Nobody has said it, 65%. Something specialists would use, whichever way it falls, 35%.
- **Most likely killer:** the quanta don't exist as far as low-energy matter is concerned.

---

## B. Bubbles that start by shrinking (Q0871)

### Is the argument right?

**Yes.** I rederived the constraint and the first push, and re-ran the script. The hand argument is sound, for a plain reason: the push depends on r″ at one point, and the energy barely notices a thin dent.

I then did the step the report left open. I wrote a separate code for the full vacuum equations. Checks: it follows the exact Witten bubble (radius cosh τ), holds the static bubble still, and turns the known positive-energy collapsing bubbles into black strings with trapped surfaces.

| Data (mine, NUMERICAL) | Result |
| --- | --- |
| Report's bubble A, dents of 0.1 and 0.2 | Shrinks by at most 0.24%, then grows |
| Report's bubble B, dent of 0.03 | Shrinks by 0.002%, then grows |
| 1,082 random negative-energy bubbles, all shrinking at first | **All bounce.** Smallest radius 0.863 of the start, the same at three resolutions. No trapped surfaces |
| 344 random positive-energy bubbles | 168 form trapped surfaces, all with E above 0.29 |

*Limits:* round, at rest at the start, r′ = 1 exactly far away, no gauge field, and most runs at one fairly coarse resolution.

### What could the later evolution mean?

- **It can't be a black string.** If a trapped surface wrapped the bubble, the outside would have a horizon as its edge, and the positive energy theorem would then require positive energy (CONJECTURE: a standard type of argument. [Dai, math/0308249](https://arxiv.org/abs/math/0308249), proves the theorem for close relatives of this space, with no inner edge that I could see).
- So only two endings are left: **bounce, or naked singularity.** That makes this a clean test of cosmic censorship, which is why it looked exciting.
- **But the same argument explains the bounce.** A patch wide enough to collapse by itself makes its own trapped surface, so it can't have negative energy. Negative-energy dents have to be narrow, and narrow dents bounce. The runs fit this.
- A finely tuned naked singularity isn't ruled out. It would be a special case. Finely tuned ones are, as far as I recall (not looked up), already accepted for ordinary scalar waves, so few would be moved.

### Prior work (opened)

- [Horowitz and Lu, 2507.22120](https://arxiv.org/abs/2507.22120), section V.B, asks the question. They say that if such bubbles collapsed they "could not form black holes", and "might form naked singularities". INSPIRE lists one paper citing it, on another topic.
- [Corley and Jacobson, gr-qc/9403017](https://arxiv.org/abs/gr-qc/9403017): growth, for the Brill–Horowitz family.
- [Shinkai and Shiromizu, hep-th/0003066](https://arxiv.org/abs/hep-th/0003066) suspected a naked singularity in negative-energy bubbles that start by growing. [Sarbach and Lehner, hep-th/0308116](https://arxiv.org/abs/hep-th/0308116), found none and blamed the earlier code. They also ran negative-energy bubbles that start by shrinking, with a gauge field. These bounce even from "very tiny values". They credit the loss of field energy, which can't be the reason here.
- [Hertog, Horowitz and Maeda, gr-qc/0405050](https://arxiv.org/abs/gr-qc/0405050), is the warning. They had the same "too little mass to hide the singularity" idea in another setting, and found a gap: the middle may not collapse at all. I didn't open a paper called Lehner–Pretorius for this. It's about unstable black strings, a different problem.

### The rest

- **Who changes what?** The authors, and perhaps 10 to 20 people who study these bubbles. They lose the claim "negative energy always starts by growing" and keep the comfort.
- **If it fails:** a proof that they must grow would be a surprise, but we have counterexamples.
- **Chances:** "no" survives a referee, 93%. Naked singularity from ordinary data, 1 to 2%.
- **Most likely killer** of the exciting version: already run. They bounce.

---

## C. The redshift fault against published claims

**The key argument holds, but the effect is modest.** Two checks:

- *Clusters.* I read [Wojtak and others, 1109.6571](https://arxiv.org/abs/1109.6571). They use Sloan release 7 redshifts and brightest cluster galaxies as centres, as the report says, and my text search found no check by galaxy type. The expected 3.3 km/s is about one of their error bars (3.0). It moves a 2.6-sigma result to about 3.7, and *towards* Einstein. The fault was measured in different software from the one they used, so the first step could end it.
- *BOSS.* I read the tests in [Alam and others, 1709.07855](https://arxiv.org/abs/1709.07855). Their two null tests and their weight tests can't see a fault that follows brightness. True. But the report itself expects about 1 km/s with the wrong sign to fake the signal. The likeliest outcome is "the paper is fine". [DESI's 2411.12020](https://arxiv.org/abs/2411.12020) does have 190,277 galaxies in common with BOSS, so the check is decisive.
- *Already done?* [DESI's December paper, 2612.09545](https://arxiv.org/abs/2612.09545), does this check for its own signal. One extended web search found no correction by star age for clusters.

**Who:** a few teams measuring this. **If it fails:** two published results get a clean bill, which is worth a line. **Chances:** cluster number moves by 3 km/s or more, 30%. BOSS signal is a fault, 5%. **Most likely killer:** release 7 doesn't have the fault. That needs only a public database query.

---

## D. The sign rule

**Correct, and close to trivial.** [Bachas, quant-ph/0611082](https://arxiv.org/abs/quant-ph/0611082), equation 7, says the energy curve bends one way. S ≥ 0 is that sentence again. [2611.38148](https://arxiv.org/abs/2611.38148) already has the reversed sign, at least 86% weaker, and says it's "a necessary condition [...] not a sufficient one".

- *Weak spots:* it assumes gravity obeys Bachas's positivity. Force tests already close the loophole at the distances people plan. Any new charge breaks it.
- *Who:* maybe one group. *If it fails:* little. *Chance anyone acts:* 10%. *Most likely killer:* "so what?"
- **Keep it** as a paragraph. The fix to P01 (16 seconds, not 28) is worth doing for our own page.

---

## E. An expanding universe and safe noise

**The formula is right, and I got it again by hand.** The expanding patch allows boosts only up to cosh η < coth(Hτ). The volume left is about Ω₂/(2H²τ²) in three dimensions, which gives a flat-space growth rate of √2 H at the threshold.

**But it says something plain:** noise that takes longer than about a Hubble time to grow does no harm.

*Does it matter for real sprinkling rules?* I tried the rule where mass is inserted point by point in four dimensions (mine, rough: it counts only the short-range part). The growth rate comes out near 0.25 m² × (Planck length).

- For an electron that's one e-fold every two minutes or so. That's about 10¹⁵ times too fast for the expansion to help.
- The threshold today sits near m = 0.01 eV. That's the familiar meeting point of the Planck and Hubble scales, not a discovery.
- During fast inflation almost everything would be safe.
- The rule with the mass built in is quiet anyway, so nobody needs rescuing.

I didn't search for prior work beyond the causal-set papers above, because the use fails first. **Who:** nobody now. **If it fails:** nothing. **Most likely killer:** the known fix makes it unnecessary. **One sentence in Gravity 13 at most**, after a check of the 0.25.

---

## The team's brief for A

**What it feeds:** whether matter can live on a random, relativistic spacetime at all. If not, a leading way to make spacetime discrete without breaking relativity has to change.

### The exact question

> Put a scalar field on points sprinkled at fixed density into flat spacetime. Use the published rules: a retarded function made from links or chains, the Sorkin–Johnston state, and S = the ordered product of exp(−iV) over the points (2402.08555 and 2607.04980). For φ³, φ⁴ and gφψ², does the chance of leaving the vacuum, per unit volume, tend to zero, to a finite number, or to infinity as the region grows? If not zero, does ordinary low-energy matter notice? Which single change to the rules gives zero while keeping relativity and some scattering?

### Kill tests, in order. Freeze and push them before any new run

1. **Already done.** A full search first, including Jubb's 2024 handbook chapter, Johnston's thesis chapter 5, everything citing the papers above, and random-lattice field theory from the 1980s. *If someone has the rate or its scaling: KNOWN, stop.*
2. **It's the switch, not the bulk.** Use three different windows and at least five sizes, in 4D, for φ³ and φ⁴. *Kill if the rate per volume falls faster than T^(−0.5) in every window. Also kill if the windows disagree by more than a factor of two at the largest size.* Already seen: the table above, one window, up to 7,000 points. So use new seeds and a second method (build the emitted states directly).
3. **It's only a change of description.** (a) Two separate windows: the chances must add. If the total follows the boundary and not the volume, *kill*. (b) Couple a second field ψ, in its own vacuum, only to later points. (c) Sort the emitted quanta into smooth modes (large eigenvalues) and grainy ones. *If less than 1% as much reaches smooth modes as the volume rule predicts, and that share falls as the region grows, downgrade to "hidden, harmless", and say so.*
4. **It isn't about randomness.** Repeat on a regular lattice of the same density. *If the lattice does the same, it's an old lattice effect. Kill the relativity claim.*
5. **A cheap escape.** Try each: add amplitudes over many sprinklings before squaring; cut off the small modes; smear each vertex over a fixed proper volume; build the mass in. *If one gives a dark vacuum and keeps scattering, that's the result: report the recipe, not a no-go.*

Only after 1 to 4 may anyone write "empty space lights up".

### Jobs

| Agent | Job | Told our answer? | Starts |
| --- | --- | --- | --- |
| 1 | Full search (test 1) | Yes | First |
| 2 | Work out the rate from the two papers, by any method | **No.** Only the question and the papers | First |
| 3 | Breaker: tests 3 and 4, and find a reason the quanta don't exist | Yes | First |
| 4 | Main numerics: test 2, bigger regions, massive fields | Yes | If 1 finds nothing |
| 5 | Proof: does w, the mean field squared at a point, stay finite on an endless 4D sprinkling? Is the rate at least a fixed share of the point term? | Only the statement | If 2 and 3 don't kill it |
| 6 | Escapes (test 5), then what it means for the three collapse papers and for Planck-density bounds | Yes | If 2 and 3 don't kill it |

A fresh referee reads whatever is left. **Stop after the first three if any kill test is met.**

**Success, in plain terms:** either a rate with its scaling and a named escape, checked by two methods, or a clear reason why the vacuum stays dark. **Don't call it a breakthrough either way.** The bar would need a proof that covers *every* relativistic way of scattering points, plus a link to something measured. I'd give that 1 to 2%.

## The two single agents

- **B.** Referee the dent argument without seeing it first. Then try to prove "negative energy, so no trapped surface around the bubble", and run a few hundred more bubbles with mass at infinity and with a starting speed. End with a one-page note answering Horowitz and Lu. Stop there, even if it's tidy.
- **C.** Query Sloan release 7 against release 18 by star age first. If release 7 is clean, drop the 2011 claim. Freeze the two predictions, push them, then hand the match with DESI to someone who hasn't seen the values.

## How to repeat my runs

My scripts were scratch files and aren't in the repo, so here is what they do.

**Glow.** Sprinkle N points in |t| + |x| < T/2, with T = (24N/π)^(1/4). L = links (related pairs with nothing between them). Retarded function G = L/(2π√6). Δ = G − Gᵀ, with G arranged so that it acts from past to future. W = the positive part of iΔ, from its eigenvectors. With u, v = (t ± |x|)/(T/2), h = cos²(πu/2) cos²(πv/2). Then compare hᵀ(Wⁿ)h, with the power taken entry by entry, against Σ h² W(x,x)ⁿ. "Middle" means |u| and |v| below 0.5. Runs per row: 16, 10, 6, 3, 1.

**Bubbles.** Metric e^(2a)(−dt² + dx²) + x² e^(2b) dχ² + e^(2s) dΩ². With Q = s_x(1/x + b_x) − s_t b_t and S = s_x² − s_t²:

- a_tt = a_xx − 2Q − S + e^(2a−2s)
- b_tt = b_xx + 2b_x/x + b_x² − b_t² + 2Q
- s_tt = s_xx + Q + 2S − e^(2a−2s)

Everything is even in x, and a = b at x = 0. Start with a = 0 (so x is the proper distance), at rest, with b = ln(f/x) and s = ln r from the report's constraint. I used fourth-order differences, a fourth-order Runge–Kutta step and light damping. The two unused constraint equations stayed below 10⁻⁵ in the finest dent runs, and below about 10⁻² in the coarse random search. The random bubbles had r″(0) between −0.3 and 0.45, plus two or three bumps that bring r′ back to 1.

## What I'm unsure of

- One agent did all of this in one sitting. The glow table comes from one method and has only one run at the largest size.
- I read the passages quoted and searched the rest by keyword. I didn't read any paper in full except Sarbach and Lehner.
- Chances are judgement, not calculation.
