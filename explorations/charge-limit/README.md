# Does hiding singularities really need gravity to be the weakest force?

**Started 27 December 2026. Nothing here meets the bar yet.** The main results are now in a paper, [Gravity 32](../../papers/gravity/gravity-32/README.md). We also asked [why the two charges are so close](why-close/README.md), and have a partial reason. Problems [Q0976](../open-problems/areas/black-holes.md#q0976), [Q0885](../open-problems/areas/black-holes.md#q0885) and [Q0891](../open-problems/areas/black-holes.md#q0891) on our list.

**Where it stands, 27 December 2026.** The match between the two ideas was reported as exact. In our calculations it isn't, on either side:
- **Light particles** (Δ = 2, the 2017 paper's own example) need slightly *less* than the weak gravity charge: 0.982 at most, for that edge field. [Details](light/README.md). Three codes agree, and three published curves disagree. A search over many other edge fields [stalled at 0.987](light/README.md#how-that-went-27-december-2026), on one code.
- **In between,** the same search peaks at 0.990 for Δ = 4 and 0.998 for Δ = 5, then passes 1 for Δ = 6 (1.0018) and Δ = 7 (1.0022). We predicted the first, and both that go past 1. A second code gives the same peaks for Δ = 6 and 7. Those for 4 and 5 rest on one. [Details](light/README.md#how-the-heavier-particle-test-went-27-december-2026).
- **Heavy particles** (Δ above about 5.45) need *more*: at that charge the solutions run out, and the charge that's enough lies between 1.12 and 1.15 for Δ = 8 in our runs. We think it's between 1.126 and 1.139. [Details](#why-heavy-particles-run-out-two-calculations-agree).

NUMERICAL, with no specialist's check. It's about static solutions, not about what happens in time. It doesn't show that either idea is wrong.

## The question

Two of the big conjectures about gravity seem to be linked, and nobody knows why.

- **Singularities are always hidden.** Where gravity becomes endlessly strong, a black hole's horizon hides it. This is cosmic censorship.
- **Gravity is always the weakest force.** Some particle must feel its electric push more than its own gravity. This is the weak gravity conjecture, and it's used to decide which theories could ever come from quantum gravity.

In 2017, [1702.05490](https://arxiv.org/abs/1702.05490) found a way to make an unhidden singularity in a box-like universe, by turning up an electric field at its edge. Then [1709.07880](https://arxiv.org/abs/1709.07880) found that adding a charged particle removes it, and that the charge needed seems to be exactly the one the weak gravity conjecture asks for. People quote that match as evidence for the conjecture. [1901.11096](https://arxiv.org/abs/1901.11096) says nobody has explained it.

## What sparked this

Agents checking [our front-runners](../open-problems/SCREEN.md) ran a quick test. The match was only tested for edge fields that fade faster than 1/r. For fields that fade as 1/r, which is where the first counterexample came from, the hard equations become much easier. **In the quick test, the match failed:**

- A light charged particle (Δ = 2) kept everything smooth at only 0.65 to 0.8 of the weak gravity charge.
- A heavy one (Δ above about 5) at exactly the weak gravity charge didn't upset the bare solution before that solution stopped existing, though smooth solutions with the particle present do exist beyond that point.

**This was NUMERICAL: one agent, one method, no referee.** The scripts are in [first-test](first-test). Later tests, below, back the mismatch but not the first number: 0.65 to 0.8 was too low, because the easy equations miss a blow-up. The figure is about 0.89.

## What would kill it

We wrote these down before running any of them.

1. **It's published already.** A separate agent does a full search.
2. **The equations or the units are wrong.** A second agent, who isn't told our answer, solves the same question by another method. It has to reproduce the published numbers first: 0.678 for the largest field with no particle, and the published match for a faster-fading field.
3. **The easy case isn't a fair test.** The easy equations describe a field that is infinitely strong at the centre. A real edge field is smooth there. A full two-dimensional solution with a smooth centre has to agree.
4. **The smooth solutions aren't stable,** or something else, such as a different kind of black hole, takes over first.
5. **It isn't surprising.** The 2017 paper may already say its match only holds for faster-fading fields, or give a reason why 1/r is special. We need its exact wording.

## Where the tests stand

| Test | Result |
| --- | --- |
| 1. Already published? | **Mostly no.** We found nobody who had put a charged particle in a 1/r field with gravity included. A 2019 thesis says this gap exists. [Full search](PRIOR-WORK.md) |
| 2. A blind second solution | **Agrees, with a different method.** For 1/r fields the weak gravity charge isn't special: too much for light particles, too little for heavy ones. [Report](blind/REPORT.md) |
| 3. The full calculation with a smooth centre | **The mismatch survives, but it's smaller.** With a light particle (Δ = 2), the charge that matters peaks at about 0.89 of the weak gravity charge, not 0.65 to 0.8. At lower charge the curvature blows up far from the centre, which the easy equations can't see. For heavy particles it agrees with the first test: at Δ = 6 the bare solution is only just stable, by 1.4%. [Report](full/REPORT.md) |
| 4. Is it stable, and is the horizon really smooth? | **Not smooth in the strict sense.** With the particle present, tidal forces grow without limit at the horizon at zero temperature, whatever the charge. The usual curvature measures stay finite, and a small temperature should cap the forces. That needs saying plainly, but it treats every charge alike. Stability hasn't been tested |
| 5. Is it surprising? | **Partly.** The 2017 paper calls the limit "both necessary and sufficient", but only "for this class of examples", which means fields that fade faster than 1/r. Two later reviews quote the match as exact. A mismatch for light particles would bear on those, but most papers only use the other half: that enough charge fixes the problem. Our result leaves that half alone |

**Dropped:** the idea that a small correction to electromagnetism makes things worse (Q0891). That's KNOWN in a closely related form, for fields that fade faster ([1906.00235](https://arxiv.org/abs/1906.00235), Table 1).

**Two loose ends in test 3.** Its solver ran past a published maximum for one faster-fading field (2.76 against 2.64), and its peak curvature for another was 1.6 to 1.8 times the published figure's. The agent didn't find out why. Until someone does, the 0.89 is provisional. **Update, 27 December 2026:** a newer code, passing the turning point directly on three grids, gives [0.8972](light/README.md#how-that-went-27-december-2026). So the 0.89 holds up.

## A prediction, written down before testing it

**27 December 2026, committed before anyone ran the test.** The blind solver gave a reason for the mismatch. When the field is strong, each patch of the edge acts like a large, flat black hole. A large one with charge has its own condition for shedding it, which is known ([0901.1160](https://arxiv.org/abs/0901.1160), eq. 15). In our units it is

> q² ≥ 2Δ(Δ − 3) + 3

The weak gravity charge, q = Δ, comes from *small* black holes instead. The two cross at Δ = 3 + √6, about 5.45. Below that, small black holes ask for more. Above it, large ones do, by up to √2 times more.

Nothing in that argument needs the field to fade as 1/r. Any smooth edge field has a nearly flat patch in the middle, and turning the field up makes that patch act more like a large black hole. So:

**Prediction.** For fields that fade *faster* than 1/r, the 2017 paper's own case, a particle with Δ above 5.45 and exactly the weak gravity charge will *not* remove the problem at every strength. The smooth solutions will end at some finite strength, with an endlessly long throat opening in the middle. With charge above √(2Δ(Δ − 3) + 3), they won't end. For Δ = 8 that's 1.14 times the weak gravity charge.

**Why it would matter.** Most papers rely on "enough charge fixes the problem", with the weak gravity charge as enough. This says it isn't enough for heavy particles. The condition that really protects against exposed singularities would be the larger of the two.

**What the paper tested.** It checked particles up to about Δ = 7 at one strength only, the point where solutions without the particle run out. It showed solutions beyond that point for Δ = 2, and says other cases gave similar conclusions. So the prediction doesn't contradict anything it shows, as far as we can tell.

**Corrections after a second search, 27 December 2026.** The prediction above stays as we wrote it. [The search](PRIOR-WORK-HEAVY.md) found that we'd overstated what's ours, and got one detail wrong.

- **Most of the pieces are KNOWN.** The large black hole condition is in 0901.1160. That it's stricter for heavy particles is in [1509.01647](https://arxiv.org/abs/1509.01647), section IV.C. The crossing at 3 + √6 and the factor of √2 are in [2503.05862](https://arxiv.org/abs/2503.05862).
- **What we found nobody saying:** that this larger condition is the one that decides whether singularities stay hidden.
- **It isn't a strike against weak gravity as such.** In a universe with an edge, physicists haven't agreed on one version of the conjecture, and the large black hole condition is one of the published versions. So the prediction is about *which version* protects against exposed singularities.
- **The paper's test of heavier particles stops at Δ = 6,** not 7.

**What would kill it**
- Smooth solutions at Δ = 8 and the weak gravity charge that keep going to very high strength.
- The throat isn't the end: a black hole forms there, hidden as usual, and solutions carry on with it inside. Then nothing is exposed, and the rule survives in a weaker form.
- Someone has already pointed this out.

## How the prediction did

**Tested 27 December 2026 by an agent that wasn't told the prediction.** NUMERICAL, one agent, one code. [Report](heavy/REPORT.md). All of this is for the field that fades fastest (n = 8), at exactly the weak gravity charge unless it says otherwise.

| What we said | What happened |
| --- | --- |
| Above Δ = 5.45, smooth solutions end at some finite strength | **Right for Δ = 8 and 10.** They end at strengths of 7.245 and 7.169. **Not seen at Δ = 6,** which was followed to 7.73 without ending. Light particles (Δ = 2) carry on past 14 |
| They end with an endless throat | **FALSE for these,** which turn back on themselves with finite curvature. True for others found later, see the repeat below |
| With enough extra charge, they don't end | **Not tested far enough.** At Δ = 8, 15% and 20% extra got past strengths of 10 and 11.8, but 10% extra only ends at about 15.2 |
| At Δ = 8 the dividing line is 1.14 times the weak gravity charge | **Not settled.** The early ending is already gone by 1.02. The agent argues that solutions between about 1.02 and 1.12 end later, at higher strength than it could reach |

**It differs from what the 2017 paper says in passing.** That paper shows full solutions for Δ = 2 and says "other values of n and Delta have similar conclusions". At Δ = 8 and 10 our runs don't agree.

**The strongest objection.** Ending isn't the same as exposing a singularity. Without the particle, small black holes that hover above the edge are known to exist at strengths above 6.99 ([1412.1830](https://arxiv.org/abs/1412.1830)). So at 7.245 an ordinary black hole could form and hide everything, and the rule would survive after all. The agent thinks that's the likely outcome, but it couldn't build such a solution. **Until that's settled, we can't say the weak gravity charge isn't enough.** We can only say that it doesn't guarantee a smooth ending.

**One loose end is half tied.** This second code also runs past the published maximum strengths for two fields, as the first did. So the published table may be a little low, though we haven't shown that.

## Can a hidden black hole take over?

**27 December 2026. NUMERICAL, one agent, one code, not checked independently.** [Report](hover/REPORT.md). This tests the strongest objection above.

- **One can exist there.** The agent built static black holes hovering above the edge just past the point where the smooth solutions end, with and without the particle around them. The ones with the particle were followed from strength 7.256 to 7.87. The coldest ones are rough.
- **Whether one forms isn't known.** By the agent's energy estimate, the smooth solution at its end already has slightly less energy than every black hole without the particle, so it shouldn't be able to turn into one of those (ARGUED). Only a small black hole with the particle around it might be reachable, and the energy gap there is no bigger than the error.
- **Its check against a published curve** is close but not exact: the same shape, shifted by about 0.3% in strength. The cause wasn't found. *Added later:* [a second code](hover/curve/REPORT.md) matches the published points if the plot was scaled by 6.970 and not the 6.99 in the paper's table, which is a 0.3% shift. That's a likely cause, not a confirmed one.

**So this isn't evidence against censorship.** The ending at Δ = 8 has survived the repeat, below. What we can say is that the weak gravity charge doesn't guarantee a *smooth* solution with no black hole. We can't say that it fails to hide singularities, or that it's enough to. Only following the real thing through time would settle that.

## The independent repeat

**27 December 2026. NUMERICAL. A second agent wrote its own code and wasn't told the answers.** It had read the code from test 3 first, but not the first heavy-particle agent's. [Report](heavy/repeat/REPORT.md).

**The two agree.** At exactly the weak gravity charge:

| Particle | First agent: solutions turn back at | Repeat |
| --- | --- | --- |
| Δ = 6 | not seen, followed to 7.73 | not seen, followed to 12.11 |
| Δ = 7 | not run | 7.315 |
| Δ = 8 | 7.245 | 7.247 |
| Δ = 10 | 7.169 | 7.171 |

**It also found things the first agent couldn't reach:**
- **A separate family of solutions** at Δ = 8 and the weak gravity charge. It runs from strength 7.366 to 9.137, and doesn't join the first one. Nothing was found in between, but the gap wasn't searched fully.
- **A tiny bit more charge joins the two families up.** That happens between 1.003 and 1.005 times the weak gravity charge.
- **Those longer families do end in an endless throat.** The ending strength is 9.264 at 1.005 times the charge, 9.677 at 1.02 and about 10.73 at 1.05. At 1.10 it was still going at 14.45. Only the one at 1.02 was checked on three grids.
- **Curvature scalars stay finite at those endings.** Seen from outside, the star has sunk so far down that it looks like a small charged black hole.

**So our first prediction was partly right after all.** We'd marked "they end with an endless throat" as FALSE. That's still true of the first family at exactly the weak gravity charge, which turns back. But the throat endings are real, and at 1.05 times the charge the solutions do end, as the explanation below said they should.

## Why heavy particles run out: two calculations agree

**27 December 2026. NUMERICAL. Refereed by a separate agent, who found it [sound with changes](throats/referee/REPORT.md).** The changes are made below. No specialist has checked it. [The prediction, its numbers and how it did](PREDICTION-THROATS.md), committed before testing. [The round problem](throats/REPORT.md). [Earlier work](PRIOR-WORK-THROATS.md).

- **The idea.** At the end, a little star sits at the bottom of an endless throat, which looks from outside like a small charged black hole at zero temperature. Far down there, the star can't tell what's outside. So a much simpler, perfectly round problem should fix the throat's size.
- **It does.** The round problem gave exact sizes, which we committed first. The full calculation then found the same sizes: within about 0.1% for the six that settled, and 0.6% for the one at 1.10 times the charge. For Δ = 6 the longest throat was 2% short, and a fit lands on the predicted value. The referee got the same sizes with its own code. This compares two calculations that use the same equations, so it tests our explanation, not nature.
- **Where the large black hole rule comes in.** The size needed grows with charge and becomes infinite exactly at that rule, 1.139 times the weak gravity charge at Δ = 8. (That's for the throat alone. With the space around it included, [it could happen slightly sooner](PREDICTION-THROATS.md#where-exactly-the-line-is-less-sure-than-we-said-27-december-2026), from 1.126.) Above it, there's no throat of that kind to end in.
- **Light particles are different.** For Δ = 2 the round problem has no throat endings at all. So the case that the 2017 paper showed in full couldn't have revealed any of this.

**What we can say now.** For heavy particles, the weak gravity charge isn't enough to keep solutions with no black hole going at every strength, on the family that starts from the bare solution. At exactly that charge the family turns back. With a little more charge it ends in a throat.

**What we can't say yet:**
- **That the larger charge is always enough.** "No throat" doesn't mean "carries on", because solutions can end in other ways. We conjecture that it's enough. The tests below support that for one particle, with two edge fields.
- **That the larger charge is needed.** There could be separate families we haven't found.
- **That anything is exposed.** Curvature scalars stay finite at the throat endings, though tidal forces probably grow without limit (ARGUED). Solutions probably carry on with a black hole hovering above the edge. So this isn't evidence against censorship or against weak gravity. The 2017 authors raise the same possibility themselves, for charges below the weak gravity one.

**New support from the referee.** When the field is very strong, the middle looks flat, and that flat problem is easy. Solutions with no black hole appear there from 1.145 times the weak gravity charge at Δ = 8, and not at 1.14 or below. The line is 1.139. Δ = 10 fits too. NUMERICAL, one code.

**The deciding test, done on 27 December 2026.** NUMERICAL. [Refereed](heavy/referee/REPORT.md), and it holds with changes. We committed [what we expected](PREDICTION-THROATS.md#the-deciding-test-27-december-2026) first, for Δ = 8, and the agent wasn't told it:
- **Above the line, at 1.16 and 1.20 times the weak gravity charge, the solutions carry on.** They reach strengths of 48.4 and 49.8 without ending, more than three times the ending at 1.10. A small star at the bottom stops changing, while the space above it keeps growing at the rate the flat solution predicts, to about 2%.
- **Below the line, at 1.12, a throat grows again,** and seems to end near strength 22.5.
- **One number missed, and a referee found out why.** We predicted a throat radius of 2.137 at 1.12. The solutions head for about 2.3. For the biggest throats, the space just outside decides the size, not the throat alone. That rule gives 2.309. [The full story](PREDICTION-THROATS.md#point-4-fails-for-the-biggest-throats-and-why-27-december-2026).

**The shape of the edge field doesn't matter, up to 1.05 times the charge.** Above about 1.09 it does, slightly. We predicted that a field fading as 1/r³ would give throats of the same size as one fading as 1/r⁸. It does: 0.7067 and 0.8621 for both. Only the ending strength changes. At 1.20 times the charge, the solutions carry on for both. [Scores](PREDICTION-THROATS.md#how-the-second-edge-field-did-27-december-2026). NUMERICAL. [Refereed](heavy/referee/REPORT.md), and it holds.

**From outside, each ending is a bare black hole.** A separate agent built the curve of strength against size for black holes hovering above the edge with no particle around them. Seven endings of ours lie on it, six to about 0.01%, and one by extrapolation. So the size from the round problem and that one curve give the ending strength without the full calculation. [The numbers](PREDICTION-THROATS.md#the-shared-curve-is-the-bare-black-holes-27-december-2026). NUMERICAL. [Refereed](heavy/referee/REPORT.md), and it holds.

**It explains somebody else's numbers.** A 2012 paper on heavy charged stars ([1209.2378](https://arxiv.org/abs/1209.2378)) has largest masses and a starting charge that aren't explained there. We predicted that the masses were throat endings. An agent who wasn't told found just that, and our round problem gives the same sizes to about four figures. It also gives the paper's starting charge: 0.5576 against 0.558. [Details](PREDICTION-THROATS.md#the-extra-test-on-the-2012-paper-passed-27-december-2026). NUMERICAL, not refereed.

**What's known already.** A second full search, on 27 December 2026, looked for the claim as it now stands. [What it found](PRIOR-WORK-FINAL.md):
- **Known, so not ours:** the stability formula, the large black hole line, and stars that end inside a throat. That ending is in print for other set-ups, in universes like this one too ([1301.2452](https://arxiv.org/abs/1301.2452), [1309.2911](https://arxiv.org/abs/1309.2911), [2209.07978](https://arxiv.org/abs/2209.07978), [2610.27246](https://arxiv.org/abs/2610.27246)).
- **Easy for a specialist to guess:** that no family of these solutions can go on for ever below the line.
- **We found no earlier example of:** the range of charges where heavy particles end this way, what sets the throat's size, the match with the 2012 paper's masses, or any of this for a localised edge field.
- **The closest recent papers, now read in full:** 2610.27246 (October 2026) has the same kind of ending, but for a much smaller charge and a different cause. One curve in 2209.07978 stops, unexplained, at a charge inside our range. [We reran it](PREDICTION-THROATS.md#how-that-went-27-december-2026): it turns back and ends in an endless throat, and the throats stop at the large black hole line there too. [A referee confirmed that](PREDICTION-THROATS.md#what-the-referee-found-27-december-2026), but found it isn't general: if the particle pulls on itself strongly enough, they stop below the line.
- **Still unread:** a 2019 undergraduate thesis on a nearby set-up. We could only get its abstract.

**Still unexplained.** Both codes give a peak curvature about 1.9 times a published curve, and both run past a published maximum strength for one field. In the repeat, the solutions themselves match the paper to within about 1%, so the difference seems to be in how curvature is measured or drawn.

**Also running, 27 December 2026:**
- **Time:** finished, see below.
- **Light particles at strong fields:** finished. [Three codes agree that it disagrees with the 2017 paper](light/README.md), and a referee has found a likely cause.
- **Why:** finished, see below.
- **Fermions:** the first test is finished, see below. A second agent worked it out from scratch and agrees.

## Why that charge? A partial answer

**27 December 2026. One agent, not refereed.** [Report](why/REPORT.md), and [its prediction](why/PREDICTION.frozen.md), written before it opened our numbers. It wasn't fully blind, because its instructions listed the possible conditions.

Two different things have to hold for smooth solutions to carry on at any strength (CONJECTURE):

1. **A small charged lump has to hold together.** For matter treated as charged dust, that needs more electric push than gravity: a short proof, PROVED for dust only and possibly known already. The edge of the universe adds a little trapping energy, which turns the condition into roughly the weak gravity charge (ARGUED). It's only sharp for heavy particles.
2. **A wide, even middle has to hold together** once the field is very strong. That needs the stricter large black hole condition from our first prediction. In quick one-dimensional runs, nothing weaker was enough (NUMERICAL, one method).

**What it would mean.** For light particles the second condition asks for less, so only the first matters, and it happens to sit close to the weak gravity charge. The 2017 paper showed full solutions only for a light particle. So the match would be partly explained and partly an accident of which case was tested.

**How its prediction did against our earlier runs**

| It said | Our runs |
| --- | --- |
| Δ = 8 and Δ = 10 stop at the weak gravity charge | Right |
| Δ = 8 stops near strength 9 | **Wrong.** It stops at 7.245 |
| Δ = 6 stops at the weak gravity charge | **Not seen** up to 7.73 |
| Δ = 8 at 1.05 and 1.10 times that charge also stops | **Right at 1.05,** near 10.73 in the repeat (one grid). At 1.10 it was still going at 14.45, so undecided |

**What would test it next,** written down on 27 December 2026 before we'd seen any runs of these:
- Δ = 2 at 0.97 of the weak gravity charge: smooth solutions should come *back* at strengths well above 10. The usual reading of the 2017 paper says they shouldn't. This is the sharpest test. **Result:** they come back at 11.30. Three codes agree on the curve behind this, and three published curves don't. [Details](light/README.md).
- Δ = 8 at 1.05 and 1.10 times the charge should end at higher strength.

We found no earlier version of this explanation, after searching 201 papers that cite the originals, arXiv, Zenodo and the web on 27 December 2026. It was mostly a keyword search, so it isn't a full one.

## Could we follow it through time?

**27 December 2026. One agent, not checked by another.** [Report](time/REPORT.md).

- **We found nobody who has done it.** The one similar simulation, in 1702.05490, had no charged particle. The authors of the 2017 match say in print that they hadn't done this one. Most of the papers searched were judged by title.
- **Their method won't work here.** It uses light rays as its grid lines, and the charged lump bends light so much that the rays cross inside it (NUMERICAL, two checks on the same saved solutions).
- **Another method might, but it's a long shot.** The agent puts our chance of a convincing answer at 10% to 15%. The hard part is writing code that stays stable, not computer time.
- **Do this first:** check whether the smooth solutions are stable, by looking for small wobbles that grow. It needs only a few hours of computing. If they're unstable *before* the point where they end, our claim changes.

**A limit on our wording.** We guessed that a separate smooth family might exist at stronger fields. The repeat found one. There could be others.

## Do particles like electrons protect too?

**27 December 2026. NUMERICAL, worked out twice by separate agents, not refereed.** [First report](fermions/REPORT.md), [what we said would kill it](fermions/KILL.md), written first, and the [independent repeat](fermions/repeat/REPORT.md), which wasn't told the first answer. This is [Q0885](../open-problems/areas/black-holes.md#q0885).

Every particle above is the kind that can pile into one state without limit. Electrons can't: each needs its own. The 2017 paper says in a footnote that such particles need "a more complicated analysis". We found nobody who had done it. The agent did the simplest case, a 1/r field, treating the particles as a charged fluid.

- **Enough charge gives you a smooth solution at every field strength, but you may not be able to reach it smoothly.** For that, the particles also need enough combined weight. That depends on how many types there are, how strong the electric force is, and how big the box-like universe is compared with the smallest possible length.
- **The charge needed is higher too:** √2 times the point where electric push matches gravity. That number was already known for uniform clouds, and heavy particles of the other kind need the same.
- **With enough charge but too little weight,** the path of smooth solutions turns back at about the old limit, then later carries on to any strength. So as the field is slowly turned up, the system has to jump. We don't know where it lands.
- **With too little charge,** the smooth solutions end for good. The repeat found that they run into a black hole with an infinitely long throat, and that static black hole solutions carry on from there to any strength. Nothing in them blows up.
- **Charge equal to the weak gravity value isn't special here,** except in the limit of very many types of particle.

**Correction, 27 December 2026.** We first wrote here that with too little weight "the smooth solutions stop". That was wrong. The first report had already found more solutions past the break for some weights, and the repeat found that they join up.

**How well the two agree.** The first agent measured weight as B and the second as b, with B = ⅔(q/m)⁴b. In the same units, the weight needed for a smooth path is:

| Charge ÷ mass | First agent | Repeat |
| --- | --- | --- |
| 1.45 (first), √2 (repeat) | 35.1 | 37.9 |
| 2 | 17.4 | 17.4 |
| 2.5 (first), 3 (repeat) | 13.2 | 11.6 |
| 4 (first) | 10.2 | |

Only the row at 2 is a like-for-like match. The others follow the same curve. Each agent derived its own equations.

**Why it might matter.** The conjecture talks about charge and mass. It says nothing about weight. So the published link could depend on the kind of particle it was tested with.

**Why it might not.** An expert may say it's expected, because too few particles don't weigh enough to matter. For real electrons in anything large, the weight condition is easily met. And the published match was for fields that fade faster, which we haven't tried with these particles.

**Next:** the thresholds agree, so the next test is the faster-fading field, where the published match was found. That's [D14](../../DIRECTIONS.md#d14).

## What each outcome would mean

- **The match fails for 1/r fields.** The agreement isn't a general law, and it's weaker evidence for the weak gravity conjecture than people say. That wouldn't show the conjecture is false.
- **A smooth centre or an instability restores the match.** Then we've learnt what enforces it, which is the question physicists asked.
- **Nothing here could be observed.** It's about a universe with an edge, which isn't ours. It bears on which theories of quantum gravity to take seriously.
