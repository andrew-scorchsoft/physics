---
name: zenodo
description: Decide whether a paper or the repo can go on Zenodo, run the missing checks, and prepare a private draft for Andrew to publish. MUST be read before ANY use of the Zenodo API key or token (including ZENDO_PERSONAL_TOKEN and the saved zenodo.org credential), any signed-in request to zenodo.org, and any GitHub release of this repo, since a release can publish to Zenodo automatically. Never use the key without reading this first in the same session. Use when Andrew mentions Zenodo, a DOI, making a paper citable, uploading or releasing papers, or asks which papers are ready. Never publishes anything.
---

# Putting work on Zenodo

Andrew decides, and Andrew publishes. You check, and you prepare private drafts.

## Hard rules

- **Never publish.** Don't call `actions/publish`, and don't make or suggest a GitHub release unless Andrew has asked for one after hearing section 1. If the Zenodo switch is on for this repo, a release publishes everything within minutes.
- **Never delete, edit or replace** a record or draft without Andrew's clear yes to that exact action.
- **One paper at a time.** Zenodo lists bulk AI submissions as misuse.
- **Never print the key**, write it to a file or ask for it in chat. In some sessions it's added to every zenodo.org request for you.
- **The gate comes first.** `python tools/readiness.py F06` must exit 0 before you create a draft. Don't change the registry just to make it pass.

## 1. Is it allowed?

Open both pages every time, as they change. What follows is from versions dated 17 December 2026.

- [AI policy](https://support.zenodo.org/help/en-gb/13-policies/227-what-is-your-usage-policy-for-generative-ai-for-depositors): "AI may be used as a tool, but not as the source of the research itself." One warning sign it lists is "Core ideas, arguments, or findings that originate from AI output rather than from the uploader's own research".
- [Unsuitable content](https://support.zenodo.org/help/en-gb/2-content/141-what-content-is-not-suitable-for-zenodo): it rules out work "produced largely by generative AI tools" with no verifiable link to research done by people.

In this repo AI wrote most of the maths and code, and did the checking. Andrew chose the questions and steered. **On a plain reading, AI-checked papers don't qualify, however many agents read them.** Disclosing the AI doesn't fix that. A paper can go up only if one of these is true:

- A named person checked the work themselves and takes responsibility for it. Usually that's a physicist who came through [PUBLISHING.md](../../../PUBLISHING.md).
- Zenodo has told Andrew in writing that this kind of work is acceptable. Log what they said and when at the bottom of this file, and change the rule here and in `tools/readiness.py` to match what they allow.

Never word a record to make Andrew's part sound bigger than it was.

Zenodo also [discourages](https://support.zenodo.org/help/en-gb/2-content/257-can-i-upload-my-paper-to-zenodo) using it to publish papers, and says it's mainly for people with verified research affiliations. Uploads from other accounts may rank lower.

## 2. Is the paper ready?

[READINESS.md](../../../READINESS.md) shows every paper. For one, run `python tools/readiness.py F06`. It lists what's missing. Do the missing work properly, then record it:

| Missing | What to do | Where to record it |
| --- | --- | --- |
| Full search | A separate agent searches as `CLAUDE.md` says, and opens the closest papers | `search`, `searched` and `closest` in `finds.toml` |
| Separate check | A fresh agent tries to break the result | `checked` in `results.toml` |
| Fresh read | A fresh agent reads the final PDF cold. Any later change needs reading too | `read` in `papers.toml` |
| A person's check | Only a real person can do this. Never write it for them | `human` in `papers.toml`, in words they've agreed |

If the last check is over a month old, search again first. If a check fails, stop and tell Andrew.

## 3. Prepare the draft

1. Rebuild the PDF and compare it with the one on `main`. Check that every source is real and says what we claim. Made-up references are a reason for removal.
2. Look for an existing record: `GET https://zenodo.org/api/deposit/depositions`. If there is one, it needs a new version, not a second record.
3. Show Andrew the title, authors, description and file. Create the draft once they agree.
4. Create it with `POST https://zenodo.org/api/deposit/depositions`, then `PUT` the PDF to the `links.bucket` address. Check the [API guide](https://developers.zenodo.org/) for the current format.

| Field | Value |
| --- | --- |
| `upload_type`, `publication_type` | `publication`, `workingpaper`. Use `preprint` only if it's going to a journal |
| `creators` | The people who take responsibility, as `Ward, Andrew Lee`. Never an AI |
| `description` | What it shows, in plain words. What the AI did, which AI, and what a person checked. "Not peer reviewed." The weakest point |
| `version` | `0.1` to start. `1.0` once a specialist has checked it |
| `license` | `cc-by-4.0`. If files include outside data, check `DATA.md` first |
| `related_identifiers` | The paper's folder on GitHub |

5. Read the draft back, then give Andrew its link and say plainly that nothing is public until they press **Publish**.

## 4. After Andrew publishes

- Put the overall DOI, the one for all versions, in `doi` in `papers.toml`. Then run the build and check scripts.
- **Mistakes:** within 30 days Andrew can swap the files or delete the record. After that, files are fixed and need a new version. Titles and descriptions can always be edited.
- **New version:** use it when results, proofs or credits change, not for typos. It gets its own DOI, and the overall DOI follows the latest one.
- **If the paper turns out to be wrong:** tell Andrew straight away, and suggest a new version or a public note that says so.

## What's on Zenodo now

- **The whole repo**, [10.5281/zenodo.25709345](https://doi.org/10.5281/zenodo.25709345), published 28 December 2026 through a GitHub release. We suggested it before reading the AI policy, and it may not meet it. Andrew knows that and decided on 28 December 2026 to keep it up, as a collection of working papers. Its description says that AI did most of the maths and checking: keep it that plain. Andrew can delete it until about 27 January 2027.
- **Single papers:** none. Andrew's plan is to give a paper its own record only after a physicist has picked it up and checked it.
- **What Zenodo has told us:** we haven't asked yet.
