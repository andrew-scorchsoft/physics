# Open problems, in physicists' own words

**Being built, 26 December 2026.** We're replacing [our 1,000 retired ideas](../../IDEAS.md) with about 1,000 problems that published papers say are unsolved. Until it's ready, pick work only from a problem you can quote from a paper.

**How it works**

1. **Find papers.** [find_papers.py](scripts/find_papers.py) asks INSPIRE's public index for well-cited, recent, review and older papers in 17 areas.
2. **Pull out the authors' words.** [extract.py](scripts/extract.py) reads each paper's source from arXiv and keeps the sentences that say something is open.
3. **Pick and explain.** Agents choose the real problems and write each one as a question, with the quote and where it is.
4. **Look for later answers.** Other agents check papers that cite it. "Still open" means we looked and found no answer. It isn't a guarantee.
5. **Score.** Agents that didn't pick the problem score it, using [a rubric](../../registry/problem_rubric.toml) written before any scoring.
6. **Look for dominoes.** Which single piece of research would move the most problems at once? See below.

## Problems others may be racing for

While checking for later answers, we found several well-known problems that had been settled within the last few weeks, some by AI or with a computer-checked proof. They had something in common: a clean yes-or-no question that needs no outside knowledge. That's also what our rubric likes best.

So the scorers mark problems like that as **likely to be raced for**. It doesn't change the score. It's a warning to search again on the day you start, and to prefer a problem that needs several fields or many papers joined up, where fewer people are looking.

## Dominoes

Andrew suggested this one. Some problems share a root, so one result could settle or help with many of them. That's better value than the best single problem on its own.

- **What counts.** One specific piece of work, such as a proof, a calculation, a tool or a dataset, and the problems it would move. Two problems on the same topic aren't linked by that alone. Each link needs a sentence saying how one leads to the other.
- **Three strengths.** It *settles* the problem (counts in full), *narrows* it (half), or *gives a tool* for it (a quarter).
- **Reach** is the sum of the linked problems' scores, counted at those strengths, divided by 100. **Value** is reach times our chance of doing the work, from 1 to 5, divided by 5.
- **Checks.** One agent proposes the links. A different one tries to cut each link, and only what survives is listed. Links are easy to imagine, so expect many to go.
- **It's kept apart from the main score,** so a problem can't rise just because someone imagined links to it.

We wrote this down on 26 December 2026, before any problem was scored.
