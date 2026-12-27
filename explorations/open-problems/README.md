# Open problems, in physicists' own words

**Built on 26 December 2026.** This replaces [our 1,000 retired ideas](../../IDEAS.md) with problems that published papers say are unsolved. [See the ranked list](../../OPEN-PROBLEMS.md).

| When first built | |
| --- | ---: |
| Papers read, across 17 areas | 1,794 |
| Problems picked | 1,061 |
| Look solved by a later paper | 35 |
| Partly solved | 454 |
| Still open, as far as we could find | 570 |
| Unclear | 2 |

**How it works**

1. **Find papers.** [find_papers.py](scripts/find_papers.py) asks INSPIRE's public index for well-cited, recent, review and older papers in 17 areas.
2. **Pull out the authors' words.** [extract.py](scripts/extract.py) reads each paper's source from arXiv and keeps the sentences that say something is open.
3. **Pick and explain.** Agents choose the real problems and write each one as a question, with the quote and where it is.
4. **Look for later answers.** Other agents check papers that cite it. "Still open" means we looked and found no answer. It isn't a guarantee.
5. **Score.** Agents that didn't pick the problem score it, using [a rubric](../../registry/problem_rubric.toml) written before any scoring.
6. **Look for dominoes.** Which single piece of research would move the most problems at once? See below.

## How far to trust it

- **The quotes are solid.** A script checked every quote against the paper's own source.
- **"Still open" is weaker.** Most of the checks for later answers read summaries, not whole papers. Many of the newest answers are preprints nobody has refereed. Do a full search before you start.
- **The scores are AI judgement calls.** Each scorer got the problems without knowing who picked them, with fakes mixed in (questions already answered, trivial or meaningless). They caught every fake, 31 out of 31, and threw out no real problem. On problems they shared, two scorers' totals usually differed by 3 to 5 points out of 100.
- **The top is fairer than the rest.** Of the top 100, 96 have a second, blind score. That brought the top 150 down by 7 points on average, but only 2 for ordinary problems mixed in with them. So a problem that only one agent scored may be a few points too high.
- **We missed things.** The list only covers papers in INSPIRE and arXiv, and problems whose authors said plainly that they're open.

While checking, agents came up with possible answers to some of these. They're saved as [leads](LEADS.md), and they're not results until a fresh agent has refereed them.

Before choosing what to start, we also [screened the front-runners](SCREEN.md): agents opened the papers and looked for reasons to refuse them.

## Problems others may be racing for

While checking for later answers, we found several well-known problems that had been settled within the last few weeks, some by AI or with a computer-checked proof. They had something in common: a clean yes-or-no question that needs no outside knowledge. That's also what our rubric likes best.

So the scorers mark problems like that as **likely to be raced for**. It doesn't change the score. It's a warning to search again on the day you start, and to prefer a problem that needs several fields or many papers joined up, where fewer people are looking.

## Dominoes

Andrew suggested this one. Some problems share a root, so one result could settle or help with many of them. That's better value than the best single problem on its own.

- **What counts.** One specific piece of work, such as a proof, a calculation, a tool or a dataset, and the problems it would move. Two problems on the same topic aren't linked by that alone. Each link needs a sentence saying how one leads to the other.
- **Three strengths.** It *settles* the problem (counts in full), *narrows* it (half), or *gives a tool* for it (a quarter).
- **Reach** adds up the linked problems at those strengths. Each counts by how big a step it would be (its payoff score), so a problem worth little adds little. **Value** is reach times our chance of doing the work, from 1 to 5, divided by 5.
- **Read the last column too.** Several small problems can add up to more than one big one. The table says what would actually change, in the words of the agent that tried to break the idea.
- **Checks.** One agent proposes the links. A different one tries to cut each link, and only what survives is listed. Links are easy to imagine, so expect many to go.
- **It's kept apart from the main score,** so a problem can't rise just because someone imagined links to it.

Two agents proposed 34 between them, which came to 29 after merging. Two others tried to break them, and 15 survived. When we opened more papers before choosing work, three of those 15 fell too. A full search on eight more, on 27 December 2026, found that four were already published and the other four would change little ([report](dominoes-check/REPORT.md)). It also suggested two new ones. Everything that fell stays on [the page](DOMINOES.md) with the reason. K11, K14 and K15 haven't had a full search. Links that hold up don't show that the work is new, so every domino needs its own search.

We wrote these rules on 26 December 2026, before any problem was scored, and changed one afterwards. Reach first used each problem's whole score, which includes how easy it is to work on. That put easy but minor work at the top, so it now uses payoff alone.
