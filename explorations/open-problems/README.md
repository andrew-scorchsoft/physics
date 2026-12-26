# Open problems, in physicists' own words

**Being built, 26 December 2026.** We're replacing [our 1,000 retired ideas](../../IDEAS.md) with about 1,000 problems that published papers say are unsolved. Until it's ready, pick work only from a problem you can quote from a paper.

**How it works**

1. **Find papers.** [find_papers.py](scripts/find_papers.py) asks INSPIRE's public index for well-cited, recent, review and older papers in 17 areas.
2. **Pull out the authors' words.** [extract.py](scripts/extract.py) reads each paper's source from arXiv and keeps the sentences that say something is open.
3. **Pick and explain.** Agents choose the real problems and write each one as a question, with the quote and where it is.
4. **Look for later answers.** Other agents check papers that cite it. "Still open" means we looked and found no answer. It isn't a guarantee.
5. **Score.** Agents that didn't pick the problem score it, using [a rubric](../../registry/problem_rubric.toml) written before any scoring.
