---
name: draft-email
description: Draft an email from Andrew to a physicist, author or data team about something this project found, and save it in Andrew's Gmail with the paper attached. Use when an email is suggested, or when Andrew asks for one to be drafted, checked or changed. Never sends anything.
---

# Drafting an email for Andrew

Andrew decides, and Andrew sends. You only write drafts. Never use a send, reply or forward tool.

## 1. Should it exist?

Run `python tools/contacts.py` to see whether this person is already logged, how sure we are and what still needs doing. If they aren't, add them to `registry/contacts.toml`. Then read `OUTBOX.md`: who we've written to, and "Before we email anyone". The email must pass one of the two tests there. If it doesn't, say so and stop. If we're still waiting for a reply from that person, don't write again.

## 2. Check it before drafting

- Give a fresh agent the raw source, such as their data file or equation. Don't give it our answer. Ask it to work out the claim again and to explain it away.
- Have every number, quotation, file name and section number checked against their latest version. Round fairly: a lowest value of 0.065 isn't "0.07 to 0.15".
- Look for a correction, a newer version, or someone who got there first.
- Changed the wording after the check? Check the new part.
- Don't save a draft while a check is still running. If one is already saved, tell Andrew plainly not to send it yet.

## 3. Write it the way Andrew does

Andrew is friendly, modest and brief. They write as a curious outsider asking someone who knows better, never as an expert correcting them.

**Order that works**
1. "Dear [first name]," or the full name if you aren't sure which part is the first name. "Hello," for a team.
2. One or two sentences on what we may have found and where: the paper, section, equation, row or file.
3. The evidence, with something they can check in a few minutes. Number the points if there are three or more.
4. What doesn't fit, what isn't affected, and what we couldn't check.
5. The paper or notes: say it's attached, and give the link.
6. Who's asking: Andrew isn't a physicist, AI did the work and the checking, and no specialist has looked at it.
7. An easy way out: an apology if it's wrong or wastes their time. A question is good too, if a short answer would help.
8. "Thanks," then "Andrew".

**Style**
- Aim for under 250 words. Keep paragraphs to one to three sentences, with a gap between them.
- Say "I think", "may" and "seems to" where we're unsure. Don't say it where we aren't, such as a number they can look up.
- Apologise once, and lightly. Lines Andrew has used: "I'm sorry if I've misread anything", "So I do apologise if this is a complete waste of your time!", "If it isn't a problem, no worries at all".
- Never sound better informed than they are. No praise to soften them up, no "breakthrough", no telling them what to do, no pressing for a reply.
- Credit them for what they did. If a reader could think we're saying they're wrong, and we aren't, say so.
- Check every "it" and "this" once the paragraphs are split. It must be clear whose result you mean.
- Subject line: the finding and where it is, in plain words. Use "Possible…" if it's about an error.

## 4. Save it in Gmail

Use the Gmail connector's `create_draft`, if there is one. If not, give Andrew the text and say so.

- **Format:** use `htmlBody`, not plain text. Use simple `<p>` paragraphs, and `<b>` or `<ol>` only where they help.
- **Address:** use the one the person prints on their own paper or page. Old papers have dead addresses, so look for a newer one. If you can't find one, leave it blank and say so. One person or one team per email.
- **Attachment:** attach the PDF of any paper of ours that supports it. Build it again first, and check that it matches what's pushed.
- **Links:** write `<a href="https://…">https://…</a>` with the full address showing. The connector may still point the click through `google.com/url`, and hides that when you read the draft back normally. So don't tell Andrew that a link is clean. Ask them to hover over it, and to paste the address in again with "Change" if it shows google.com.
- **Does the link work?** The page must be on `main`. If it isn't yet, say "merge first".
- **Signature:** leave it out of the text. Andrew's own signature ends with an advert, so suggest removing that part for a physicist.
- **Existing drafts:** Andrew may have edited them. Read the draft before you say anything about it, never overwrite or delete it, and give any changes as text to paste in. Updating a draft also removes its attachment.
- Don't leave test drafts behind, and ask before you delete anything.

## 5. Tell Andrew

- The link to the draft, and the full text.
- Which test it passes, why it's worth the person's time, and what could be wrong with it.
- Who checked what, and what nobody has checked.
- Anything to do before sending.

Never put email addresses, or the text of anyone's reply, in this repo. It's public.

## 6. After Andrew sends it

Add it to `OUTBOX.md`, following "When you add a message" there. In `registry/contacts.toml`, set `stage` to `"sent"`, add the `message` number and add a `history` line. If a delivery fails, note that too, without the address.
