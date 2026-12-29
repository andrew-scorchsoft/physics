# Does exact agreement on a network always stop signals?

**[D242](../../DIRECTIONS.md#d242) · 29 December 2026 · Done. Yes for strictly local, smoothly varying rules. No once the rules have tiny tails. AI work by Claude Code. Three AI referees, no specialist.**

**What it feeds:** whether gravity can be built from a lattice or network that keeps Einstein's freedom to move any point forward in time first. The [question and its kill tests](QUESTION.md) came first.

## The answer

In general relativity every point of space can be advanced in time separately, and the order makes no difference. Suppose a lattice does this exactly.

| Statement | Label |
| --- | --- |
| **No-go.** Suppose each rule reaches a fixed number of cells, is analytic (no switches or sudden pulses), and the rules close exactly with smooth coefficients. Then no equation between the records in one place depends on data beyond one rule's reach. It needs no clocks, so it covers models of pure gravity too | PROVED after repair, by two agents |
| **Way out 1, tails.** Any quantum spin network with short-range forces of limited strength has exactly agreeing, analytic rules that keep its ordinary signals. Their reach falls off exponentially, provided neighbouring clocks don't differ by too much | PROVED after repair, by two agents |
| **Way out 2, switches.** With sudden enough pulses, strictly local rules agree exactly and signals travel. Then signal speed times the allowed difference between neighbouring clocks is at most 1 | PROVED by two agents. Close to known |

So a lattice theory of this kind must give up one of four things: strict locality, analytic rules, exact agreement, or signals. The loss can be tiny. In our examples a disagreement of about 10⁻¹⁸ was enough.

**What it says about gravity.** Don't look for a lattice version of Einstein's equations with strictly local, analytic, exactly closing constraints *and* gravitational waves that cross many cells. It says nothing against continuum gravity, lattices that change as they evolve (as in loop quantum gravity), finite moves, or rules that nearly agree.

## The follow-up: the best way of slicing

[D244](../../DIRECTIONS.md#d244) asked whether the *best* way of slicing time shows the true signal speed, since a chosen one needn't. **On a chain, yes.** Neighbouring clocks can differ by anything up to 1/v per site, and by no more ([proof](best-tilt/REPORT.md), PROVED by two agents, with small repairs from [referee 3](referee-3/REPORT.md)). So asking observers to agree by local rules gives back the light cone. Sites, distances and locality were put in by hand, so this doesn't create causal order from nothing, and it says nothing about gravity. Recovering which sites are neighbours the same way looks mostly trivial or already done.

## What failed

- **"A light cone appears as the condition for observers to agree." FALSE as we hoped it.** The limit on clock differences belongs to the chosen way of slicing time. Pulses that undo themselves can force a limit as tight as you like while no signal travels ([referee 2](referee-2/REPORT.md)).
- **"No signal at all." FALSE as first worded.** Far data can still decide how *long* a local clock runs when the flows are incomplete, though it can't change any equation between local records.
- **"Rules that agree whenever the constraints hold are enough." FALSE.** The coefficients must be smooth too. The referee has a four-record counterexample, and the lead agent checked it by hand.
- The [first version](../unerasable-energy/agreement/REPORT.md) needed a clock at every site. The [clock-free proof](clock-free/REPORT.md) removed that.

## What's already known

The moral is close to folklore. Wall ([1201.2489](https://arxiv.org/abs/1201.2489)) notes that every known closing form of loop quantum gravity's constraint is "ultralocal", with no information passing between vertices. Smolin argued it for one case in 1996 ([gr-qc/9609034](https://arxiv.org/abs/gr-qc/9609034)). Bahr, Dittrich and He ([1011.3667](https://arxiv.org/abs/1011.3667)) suggested that exact closure may need non-local theories. For strictly commuting quantum terms it's a theorem ([2411.19241](https://arxiv.org/abs/2411.19241)). Haah and others ([1801.03922](https://arxiv.org/abs/1801.03922)) already tie signal speed to the size of commutators.

We found no earlier proof of the clock-free no-go, and nobody who pairs it with the tails result. The [search](search/SEARCH.md) for these sharper versions was one short round. A restricted Zenodo record, [24561963](https://zenodo.org/records/24561963), may be the best live test, and we could read only its abstract.

## Does it meet the bar?

No. Together it's a useful step in a narrow field, for people building canonical gravity on lattices.

## What it leaves open

- In two or more dimensions, can the largest clock difference reach 1/v when clocks vary in every direction? The upper limit holds there, but we have no construction. A flattened Chern insulator is the test case.
- Can the tails construction be done for gravity's own constraints, where the rules' coefficients depend on the geometry?

[Referee 1](referee/REPORT.md) · [Referee 2](referee-2/REPORT.md) · [Referee 3](referee-3/REPORT.md) · [Search](search/SEARCH.md)
