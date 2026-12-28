---
name: zenodo
description: Decide whether a paper or the repo can go on Zenodo, run the missing checks, prepare a private draft, publish it as a working paper if Andrew says yes to that paper, and save its DOI. MUST be read before ANY use of the Zenodo API key or token (including ZENDO_PERSONAL_TOKEN and the saved zenodo.org credential), any signed-in request to zenodo.org, and any GitHub release of this repo, since a release can publish to Zenodo automatically. Never use the key without reading this first in the same session. Use when Andrew mentions Zenodo, a DOI, making a paper citable, uploading or releasing papers, or asks which papers are ready.
---

# Putting work on Zenodo

You check and prepare. Nothing goes public until Andrew has seen that paper's draft and said yes to it.

## Hard rules

- **Never publish without a yes to that paper.** Ask after they've seen the draft, naming the paper. "Do the ready ones" isn't a yes, and a yes to one paper isn't a yes to the next. Another agent can't give it.
- **Never touch a paper someone is still writing.** The gate looks for recent branches that change its folder. Run `python tools/active.py` too, and skip it if a branch or a claim is about that paper. Only papers on `main` count. If the gate blames a branch that looks abandoned, ask Andrew. Don't work around it.
- **No GitHub releases** unless Andrew asks for one after hearing section 1. If the Zenodo switch is on for this repo, a release publishes everything within minutes.
- **Never delete, edit or replace** a record or draft without Andrew's clear yes to that exact action.
- **One paper at a time, and one a day at most.** Zenodo lists bulk AI submissions as misuse. The daily limit is our own.
- **Never print the key**, write it to a file or ask for it in chat. In some sessions it's added to every zenodo.org request for you.
- **The gate comes first.** `python tools/readiness.py F06` must exit 0 before you create a draft. Don't change the registry just to make it pass.

**What Andrew wants:** papers that are public for anyone to read, clearly marked as working papers, and never made to look finished or as if a journal is reviewing them. The private draft is only the step where they look before saying yes.

## 1. Is it allowed?

Open both pages every time, as they change. What follows is from versions dated 17 December 2026.

- [AI policy](https://support.zenodo.org/help/en-gb/13-policies/227-what-is-your-usage-policy-for-generative-ai-for-depositors): "AI may be used as a tool, but not as the source of the research itself." One warning sign it lists is "Core ideas, arguments, or findings that originate from AI output rather than from the uploader's own research".
- [Unsuitable content](https://support.zenodo.org/help/en-gb/2-content/141-what-content-is-not-suitable-for-zenodo): it rules out work "produced largely by generative AI tools" with no verifiable link to research done by people.

In this repo AI wrote most of the maths and code, and did the checking. Andrew chose the questions and steered. **We think Zenodo could decide that this doesn't qualify, and remove a record or block the account.** Andrew knows that. On 28 December 2026 they chose to go ahead with well-checked papers as working papers, because the calculations and checks were really done and each record says so openly. So:

- **Working paper:** the gate passes, the record is honest about the AI, and Andrew says yes to that paper. By publishing, Andrew takes responsibility for what's in it, so remind them of that when you ask.
- **Anything more than a working paper:** a physicist has checked it. See [PUBLISHING.md](../../../PUBLISHING.md).
- **If Zenodo objects, or its policy gets stricter:** stop, upload nothing more and tell Andrew.

Never word a record to make Andrew's part sound bigger than it was.

Zenodo also [discourages](https://support.zenodo.org/help/en-gb/2-content/257-can-i-upload-my-paper-to-zenodo) using it to publish papers, and says it's mainly for people with verified research affiliations. Uploads from other accounts may rank lower.

## 2. Is the paper ready?

[READINESS.md](../../../READINESS.md) shows every paper. `python tools/readiness.py` lists the ready ones, and `python tools/readiness.py F06` says what one is missing. Do the missing work properly, then record it:

| Missing | What to do | Where to record it |
| --- | --- | --- |
| Full search | A separate agent searches as `CLAUDE.md` says, and opens the closest papers | `search`, `searched` and `closest` in `finds.toml` |
| Separate check | A fresh agent tries to break the result | `checked` in `results.toml` |
| Fresh read | A fresh agent reads the final PDF cold. Any later change needs reading too | `read` in `papers.toml` |
| A person's check (not needed for a working paper) | Only a real person can do this. Never write it for them | `human` in `papers.toml`, in words they've agreed |

If the last check is over a month old, search again first. If a check fails, stop and tell Andrew. If the paper needs a fix, that has to be merged into `main` before the gate will pass again, so tell them that when you suggest it.

## 3. Prepare the draft

1. Rebuild the PDF and compare it with the one on `main`. Check that every source is real and says what we claim. Made-up references are a reason for removal.
2. Look for an existing record: `GET https://zenodo.org/api/deposit/depositions`. If there is one, it needs a new version, not a second record.
3. Show Andrew the title, authors, description and file. Create the draft once they agree.
4. Create it with `POST https://zenodo.org/api/deposit/depositions`, then `PUT` the PDF to the `links.bucket` address. Check the [API guide](https://developers.zenodo.org/) for the current format.

| Field | Value |
| --- | --- |
| `upload_type`, `publication_type` | `publication`, `workingpaper`. Use `preprint` only if it's going to a journal |
| `creators` | The people who take responsibility, as `Ward, Andrew Lee`. Never an AI |
| `description` | See "Writing the description" below |
| `version` | `0.1` to start. `1.0` once a specialist has checked it |
| `license` | `cc-by-4.0`. If files include outside data, check `DATA.md` first |
| `related_identifiers` | The paper's folder on GitHub |

**Writing the description.** Lead with the physics, not with warnings. Say each thing once, in this order:

1. The question, what the paper shows, and who got there first.
2. How anyone can check it: the code, proofs and review reports, with a link.
3. What it doesn't cover, and its weakest point.
4. How it was made, in three or four plain sentences: what Andrew did, which AI it was and what it did (from `ai` and `ai_work` in `papers.toml`; if we can't tell which AI did something, credit them equally and say so), whether a person has checked it, and "not peer reviewed". Point to the paper for the detail.

Part 4 always stays in the description, even when the paper says it too. Zenodo's AI policy asks for it there: which tools, what for, and which parts of the work. If AI developed the argument, say so. Don't soften that to "AI-assisted" or "helped with", and never word it so that a moderator might miss it. If we're worried a paper would be turned down, the answer is to ask Zenodo, not to say less.

5. Read the draft back and check every field and the file size against what you sent.
6. Give Andrew the link and a short summary: what it claims, its weakest point, what AI did, and that publishing makes them responsible for it. Then ask whether to publish that paper. They can also press **Publish** themselves.
7. Once they say yes, run the gate again, then `POST` to `links.publish`. Only once. If it fails, look at the record before trying again.

## 4. After it's published

- Record the level and the reason in `zenodo` in `papers.toml`: what it went up as, which version, when, and why no higher. This builds the Zenodo section of `READINESS.md`.
- The DOI is the citable code. Zenodo gives two. Save `conceptdoi`, the one that always leads to the latest version, as `doi` in `papers.toml`, exactly as Zenodo returned it. Never save a DOI that isn't published yet, because the link won't work.
- Open `https://doi.org/` plus the DOI to check it. New ones can take a while. Then run the build and check scripts, commit, and open a pull request.
- Add it to the list at the bottom of this file.
- **Mistakes:** within 30 days Andrew can swap the files or delete the record. After that, files are fixed and need a new version. Titles and descriptions can always be edited.
- **New version:** use it when results, proofs or credits change, not for typos. It gets its own DOI, and the overall DOI follows the latest one.
- **If the paper turns out to be wrong:** tell Andrew straight away, and suggest a new version or a public note that says so.

## What's on Zenodo now

- **The whole repo**, [10.5281/zenodo.25709345](https://doi.org/10.5281/zenodo.25709345), published 28 December 2026 through a GitHub release. We suggested it before reading the AI policy, and it may not meet it. Andrew knows that and decided on 28 December 2026 to keep it up, as a collection of working papers. Its description says that AI did most of the maths and checking: keep it that plain. Andrew can delete it until about 27 January 2027.
- **Single papers:** G10, [10.5281/zenodo.25712953](https://doi.org/10.5281/zenodo.25712953), working paper, version 0.1, published 28 December 2026.
- **What Zenodo has told us:** we haven't asked yet.
