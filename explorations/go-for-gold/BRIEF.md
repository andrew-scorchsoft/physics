# Brief for every scout in this round

30 December 2026. We want a real step forward in physics, ideally towards unification. Nothing in this repo has met that bar yet.

## Your job

Find two to four candidates in your area, **try to kill each one yourself**, and report what is left. An honest "nothing here" is a good answer.

A good candidate:
- has a sharp yes/no or a number at the end, and we can reach it with thought, 4 CPU cores and public data in about a day;
- would make a named group of physicists do or believe something different. The more people, the better;
- has a real chance (say 1 in 5 or better) and a fallback result that is still useful;
- is not already in print. Search arXiv (export.arxiv.org API and listing search), INSPIRE (inspirehep.net/api/literature), OpenAlex and the web, using other names for the idea and the last few months. **Open** the closest two or three papers. Never cite from memory.

What has gone wrong here before: ideas written from memory that were already published; small results next to earlier small results; toy models that no physicist cares about; "consistency forces exactly X" claims killed by a small extra term; exotic models with the answer put in by hand.

Especially wanted:
- two published results that contradict each other, or a widely used assumption that a short calculation shows is wrong;
- an exact, model-independent theorem that tells experimenters what a coming measurement can or can't show;
- an explicit construction or counterexample to a conjecture that people use;
- a combination of public data that nobody has put together, with a clear statistical test.

## Do this

1. Run `python tools/related.py <few words>` from the repo root for each idea, twice with different words. Skip anything we already did. Never read RESULTS.md, DIRECTIONS.md or NEW.md whole. OPEN-PROBLEMS.md and `explorations/open-problems/areas/*.md` list published open problems, and you can grep them.
2. For each candidate, write down what would kill it, then try that. **Do a first calculation**, not just reading. Keep scripts small and put them in your folder.
3. Write your report to `explorations/go-for-gold/scouts/<your-name>.md`, at most 1,200 words, plain UK English. For each candidate: the claim in one sentence, who would act differently, closest papers opened (with arXiv numbers and what they have), what you calculated, how it could still die, the fallback, honest odds of (a) a clear answer and (b) changing minds, and the exact first step for a team.
4. Also list the ideas you killed, one line each, with the reason.

Don't commit or push, don't edit the registry, and don't touch files outside your folder and report. Don't contact anyone. Never send personal details to outside services. Use the labels PROVED, NUMERICAL, CONJECTURE, FALSE, KNOWN honestly. Your final message should be a short summary (under 300 words) with your best candidate first.
