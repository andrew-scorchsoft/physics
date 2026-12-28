# Take a paper further

**If you're a physicist and something here looks worth publishing properly, you're welcome to take it.**

I'm [Andrew Lee Ward](https://www.andrewleeward.com). I'm not a physicist, and I won't be sending any of these papers to a journal myself. I can't vouch for the maths the way a referee would expect. You can.

## What's here

Every paper in [PAPERS.md](PAPERS.md) comes with what you'd need to audit it:

- the full LaTeX source and the PDF;
- the working notes and proofs it was condensed from, linked from the paper's README;
- the AI referee reports, including the errors they found and how each one was fixed;
- the code behind every number, so you can rerun it;
- a plain statement of how each result was checked, and what nobody has checked;
- the literature searches, with the closest papers we found and what they already cover.

The results we think are most worth writing up are marked "worth writing" in [NEW.md](NEW.md). Many of them answer, or partly answer, problems that physicists have said are open, listed in [OPEN-PROBLEMS.md](OPEN-PROBLEMS.md). The open questions each one leaves are in [DIRECTIONS.md](DIRECTIONS.md).

## Please be sceptical

No outside specialist has reviewed any of this. AI wrote most of the maths and code, and AI did the checking. Expect the papers to need real work, and some of them to be wrong or already known. Each paper says where it is weakest. Failed ideas are kept and marked FALSE, so you can see what didn't work.

## What I'd ask

You don't have to do any of this. The papers are under [CC BY 4.0](LICENSE-TEXT.md) and the code under the [MIT licence](LICENSE), so you can already reuse them with credit. But if you do take one to a journal or to arXiv, I'd be very grateful if you would:

1. **Consider including me as a co-author,** if your field's authorship standard allows it, and **be honest about what I did.** These papers explore ideas I've been trying to put together. I didn't run the calculations by hand, and I didn't just set an AI going and walk away either. I chose the questions, steered each round, pushed back on claims and decided what to pursue or drop. You can see this in the repo's history. In the [CRediT](https://credit.niso.org/) roles, that is roughly conceptualisation and project administration, not formal analysis. A contribution statement along these lines would be accurate:

   > A. L. Ward posed the questions and directed the exploration, using AI systems for the derivations, code and first checks. [Your name] checked, corrected and rewrote the results and takes responsibility for them.

   If you judge that this doesn't meet the bar for authorship, an acknowledgement is fine, and I'd understand completely.
2. **Treat the work as yours to check and change.** You would be the corresponding author and have the final say on every line. Rewrite it, cut it down, merge it with your own work, or keep only the part that survives your checks.
3. **Say openly that AI was used.** I'd like that, not just accept it. But don't list the AI as an author. Most venues don't allow it, because a program can't take responsibility for a paper. arXiv, for example, says AI tools should not be listed as authors, that each author takes full responsibility for the contents, and that significant use of such tools should be reported ([arXiv moderation policy](https://info.arxiv.org/help/moderation/index.html), "Policy for authors' use of generative AI language tools"). Each paper names the AI systems used.
4. **Tell me.** Even if you only use one lemma, or show that a result is wrong or already published. Honestly, finding out that something from this project was useful to someone would make my year.

## How to get in touch

- [Open an issue](../../issues/new?template=publishing.md) on this repo. That's public, which is fine for "I'd like to take F06 further".
- Or email me at [andrew.research@lee-ward.com](mailto:andrew.research@lee-ward.com) if you'd rather talk privately.

If you find a mistake but don't want to publish anything, [CONTRIBUTING.md](CONTRIBUTING.md) explains how to tell us. That's just as useful.

## Citing without publishing

You can cite the repository or a single paper without anything being published elsewhere. Use [CITATION.cff](CITATION.cff) and name the paper. Please say that it is AI-assisted and has not been peer reviewed.
