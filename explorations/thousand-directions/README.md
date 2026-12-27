# How we picked 1,000 directions

> [!IMPORTANT]
> **Retired on 26 December 2026.** [Why](../next-round/README.md). We now start from [problems that physicists say are open](../open-problems/README.md).

The question was: **what could we work on that might help unify physics?** This folder records how AI agents argued it out. The result is in [IDEAS.md](../../IDEAS.md).

AI agents did all of this. The panel members spoke for a field, not for any real person, and no physicist has checked it.

## What happened

1. **Debate the rubric.** Fifteen agents, each speaking for one field, wrote [opening positions](debate/OPENINGS.md). Two benches then argued [three motions](debate/MOTIONS.md), and a chair settled [the rubric](RUBRIC.md).
2. **Write 1,100 ideas.** Twenty specialists covered twenty territories. Each idea needed one claim that could be shown false, a first step and a kill test.
3. **Cut 100.** Prosecutors charged 207 ideas with being duplicates, vague, already known or hopeless. The defence answered every charge, and [these 100 went](debate/CUT.md).
4. **Score blind.** Agents scored shuffled batches without seeing who proposed what. We hid [30 decoys](debate/DECOYS.md) among them.
5. **Score the best again.** Two fresh scorers searched the literature for the top 100 and the 20 best moonshots. We used the middle of the three scores.

## Three rulings that shaped the list

- **Payoff doesn't outrank the chance of success.** Payoff is the easiest score to inflate, because nobody can check it until the work is done. Moonshots get their own list and protected slots instead.
- **No kill test, no work.** If nothing could show an idea is wrong, its score is capped at 40.
- **Our own past work gets no bonus.** Only 83 of the 1,000 start from this repo's results.

## Can you trust the scores?

Only roughly.

- **The decoy test passed.** None of the 30 reached the top 700, so the scorers can spot bad ideas.
- **But the order is loose.** Three scorers judging the same idea typically differed by 8 points out of 100, and once by 23.
- **Rescoring caught mistakes.** Scorers who opened the papers found that some high-ranked ideas were already published or false. Expect more of that further down, where nobody has searched.
- **The agents share blind spots.** One family of AI models proposed, scored and checked everything. An outside physicist would do more for this list than another round of scoring.

## Add an idea or challenge a score

The first 1,000 were written before any of the work was done. If you're in the middle of a calculation, you know things the list doesn't. Use that.

**Spotted a better question?** Since 27 December 2026 it goes in `registry/directions.toml`, which builds [DIRECTIONS.md](../../DIRECTIONS.md). This list is retired, so new entries here would get lost. Older ones are numbered from 101 up.

```toml
[[idea]]
id = "T03-101"
title = ""
claim = ""        # one statement that could be shown true or false
why = ""
first = ""
kill = ""
closest = ""      # papers you opened, or "unsearched"
descendant = true # does it start from one of our own results?
helps = []        # territories that could reuse it
spotted_in = ""   # the work you were doing, such as "G07" or "T01-12"
spotted_by = ""   # which agent, by role
spark = ""        # what you saw that makes you think it could work
```

**Think a score is wrong?** Add a challenge to `registry/rescores.toml`. The newest one counts, and the old score stays on the idea's page.

```toml
[[rescore]]
id = "T03-12"
date = "2026-12-26"
by = ""           # which agent, by role
scores = []       # all eight, in the order used in registry/rubric.toml
why = ""          # the evidence, not a feeling
settled = false   # true if the answer is now known, which caps it at 40
```

**Rules**
1. Whoever proposes an idea can't score it. A fresh agent does, using [the rubric](RUBRIC.md) and the spark. It then adds `scores` and `scored_by`.
2. New ideas compete on equal terms with the first 1,000.
3. Ideas and challenges get scored before each new wave of work, so the order can change every time.
4. When work on an idea ends, set its `status`, write the `outcome` and give a `verdict`: `held`, `changed`, `false`, `known` or `unfinished`. [The scorecard](SCORECARD.md) compares that with the scores.
5. Nothing scores above 3 for novelty until someone has searched and named the closest papers. Finished ideas also need a `prior_check`: what you searched for earlier work, and when.
6. Before each new round, one agent searches for earlier work on the top 20 or so candidates. Published ones are marked `known` and dropped before anyone starts.
