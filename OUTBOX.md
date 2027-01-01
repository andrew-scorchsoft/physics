# Messages we've sent

Andrew has emailed these people about things we found. If a reply comes in, start here: it says what we asked, what we knew then, and what to do next.

| ID | Sent | To | About | Status |
| --- | --- | --- | --- | --- |
| [M01](#m01) | 26 Dec 2026 | Particle Data Group | A factor-of-100 data error | Confirmed (30 Dec); database correction reported |
| [M02](#m02) | 26 Dec 2026 | Cullan Howlett | Galaxy distances that look reversed | Sent |
| [M03](#m03) | 27 Dec 2026 | Joe Davighi, Ben Gripaios and Nakarin Lohitsiri | A symmetry said to be free of anomalies that may have one | Sent |
| [M04](#m04) | 27 Dec 2026 | Shigeo Kaneko | Why waves grow on a random spacetime, a question from their paper | Replied (29 Dec) |
| [M05](#m05) | 30 Dec 2026 | The authors of arXiv 2311.00022 | A possible sign mismatch in the notebook with their paper | Sent |

**This page is public.** Only keep a short, neutral summary of where things are. Don't put email addresses or the text of any email here, ours or theirs, and don't describe someone's tone, opinions or how long they've taken to reply. If they might mind reading it, leave it out. Say in our own words what we learned about the physics. Ask Andrew before naming someone as agreeing or disagreeing with us.

## M01

**A possible factor of 100 error in the 2026 particle tables**

- **To:** the Particle Data Group, who publish the tables most particle physicists use.
- **Subject line:** Possible factor of 100 error in the 2026 listings: B⁰ → K*(892)⁰γ (S042R16)
- **What we said:** the listing gives the Belle II result (ADACHI 25Z) as 4140 × 10⁻⁶. The paper gives 4.14 × 10⁻⁵. That's 41.4 × 10⁻⁶ in the table's units.
- **Likely cause:** a missing "per cent" when the number was rescaled.
- **How sure we are:** sure about the mismatch. We checked it against the live table and the paper. The cause is our best guess, but the arithmetic fits exactly.
- **The details:** [what we checked](explorations/data-anomalies/precision-numbers/README.md)
- **Reply, 30 December 2026:** PDG confirmed the factor-of-100 discrepancy and the missing percentage conversion. They reported correcting the entry and recalculating the average and fit in their database. See the [updated data note](explorations/data-anomalies/precision-numbers/README.md). The public PDF, pdgLive and REST summary still showed the original average and/or fit on 30 December; the updated values had not yet propagated to those outputs. Our original estimate in the data note is not a claim about PDG's new official numbers. No private correspondence is reproduced.

## M02

**A possible wrong sign in the Sloan distances in Cosmicflows-4**

- **To:** Cullan Howlett, lead author of the [2022 Sloan catalogue](https://arxiv.org/abs/2201.03112) those distances come from, and an author of the [DESI paper](https://arxiv.org/abs/2512.03226) mentioned below.
- **Subject line:** Possible sign problem with the SDSS distances in Cosmicflows-4
- **What we said**
    1. For 34,045 galaxies, the public copy (VizieR J/ApJ/944/94) follows the catalogue's ratio with a slope of about +5, not the -5 in its equation 6. The 6dF galaxies do give -5.
    2. For 45 galaxies in both surveys, the two sources agree, but the table applies them with opposite signs.
    3. Using only raw measurements, bigger-looking galaxies are listed farther away: +0.80 mag, where about -0.78 is expected, in all 1,167 groups compared.
- **What we said doesn't fit:** DESI's Figure 15 agrees with the list as it stands.
- **What we asked:** is this a real problem, or have we misunderstood something?
- **What we offered:** the short script behind point 3. It's [raw_sizes.py](explorations/data-anomalies/matches/reversed-sloan-distances/scripts/raw_sizes.py).
- **How sure we were:** fairly sure about the public copy, but no second agent had checked point 3.
- **What we've learned since:** a [separate check](explorations/data-anomalies/matches/reversed-sloan-distances/CHECK.md) confirmed the fault, in the journal's own table as well as VizieR's. DESI's figure fits only if DESI used a copy that's already right. So the likely answer is "our database was corrected, but the published copies weren't". If so, the useful request is to fix the published copies, and DESI's figure doesn't need another look.
- **The details:** [DESI.md](explorations/data-anomalies/matches/reversed-sloan-distances/DESI.md) and [A02](ANOMALIES.md)
- **If they agree:** ask whether a corrected table is public, and whether an erratum is planned. Then correct the sign, then redo one cosmic flow measurement to see whether any conclusion changes. Check first whether someone is already doing it.
- **If they don't:** find out which step we got wrong, and mark A02 FALSE.

## M03

**A possible error about the group Q8 in "Anomalies of non-Abelian finite groups via cobordism"**

- **To:** Joe Davighi, Ben Gripaios and Nakarin Lohitsiri, who wrote [the 2022 paper](https://arxiv.org/abs/2207.10700). We used the addresses printed on it. One was out of date, so that copy wasn't delivered.
- **Subject line:** Possible small error in "Anomalies of non-Abelian finite groups via cobordism"?
- **What we said**
    1. Section 4.2, equation (4.12), says all Q8 representations are free of anomalies in four dimensions. We think a single Weyl fermion in the doublet may have a mod 2 anomaly, so you'd need an even number of them.
    2. The reason is a flat five-dimensional space where the doublet has exactly one zero mode. We think it's the second generator, the one Appendix B says it doesn't calculate.
    3. If that's right, the total number of doublets (2, 2' and 2'') must also be even for SL(2,3) in Section 4.3. Their example with 12 doublets isn't affected.
- **What we said we didn't know:** we couldn't open the Botvinnik and Gilkey paper they cite for this step. Its title suggests dimensions 3, 7, 11 and so on, and the step needs dimension 5.
- **What we asked:** if we've misunderstood something, what is it?
- **How sure we were:** very sure. There are three separate arguments, and two later rechecks agreed, one of them by an agent told to prove us wrong. No specialist has checked it.
- **What we didn't say:** papers from [1994](https://arxiv.org/abs/hep-ph/9409330) and [2008](https://arxiv.org/abs/0807.1749) already asked for an even number, for a different reason.
- **The details:** [the argument](explorations/named-problems/referee-q8/REPORT.md), [who else has said what](explorations/named-problems/PRIOR-WORK.md) and [R104](RESULTS.md#r104)
- **If they agree:** ask whether they plan a correction, and credit them if we write it up. Then update R104, N08 in [NEW.md](NEW.md) and the claim about their paper in [CLAIMS.md](CLAIMS.md).
- **If they don't:** find out which step fails. If it's ours, mark R104 FALSE, and recheck R103, which uses the same anomaly.

## M04

**Part of an answer to an open question about noise on causal sets**

- **To:** Shigeo Kaneko, who wrote [the 2026 paper on causal set d'Alembertians](https://doi.org/10.5281/zenodo.23091783). We used the address printed on it.
- **Subject line:** Open problem 4 and the late rise in your ε = 0.03 run
- **What we sent:** a short message with the [Gravity 13](papers/gravity/gravity-13/README.md) PDF attached, version 2. Version 3 adds the point about the last window, below, and changes no theorem.
- **What we said**
    1. We get their published rates, −0.08 and −0.12, from their raw run at a smearing of 0.03. Fitting only the last four time windows gives +0.22 and +0.16. The rms of single field values rises over those windows too, in all three sprinklings.
    2. That could be a transient, so the run doesn't settle whether the noise must grow.
    3. We have an argument that, for a point or compact source in flat spacetime, the variance across sprinklings grows at least exponentially at every fixed smearing, even when the averaged operator is stable.
- **What we said we don't explain:** the onset they saw. Their starting layer and median signal are different from what the proof covers.
- **What we asked:** is there a reason the argument might fail for their kernels?
- **How sure we were:** very sure of the numbers. Fairly sure of the proof: several AI referees read it, and an agent given only the question proved the same thing. No specialist has checked it.
- **What we didn't say:** the late rise in their signal leans on the last window. Without it, +0.22 drops to +0.10, and +0.16 drops to zero. The caption of their Figure 1 already says that window is noisier because the region narrows. If they raise it, they're right, and the proof doesn't depend on it.
- **The details:** [their data](explorations/named-problems/final-checks/kaneko-definitions/README.md), [the double check](explorations/named-problems/final-checks/README.md) and [C19](CLAIMS.md)
- **If they agree:** ask whether they'd like to run a point source or a larger region, and credit them for the question. Then update C19.
- **If they don't:** find out which step of Appendix B fails. If it's ours, mark R100 FALSE and correct the paper with a new version.
- **Where it stands:** they replied on 29 December 2026, and Andrew answered on 30 December. No private correspondence is reproduced, and the reply isn't a check of our work.

## M05

**A possible sign mismatch in the notebook with a paper on massive spin-2 scattering**

- **To:** the authors of [the 2023 paper](https://arxiv.org/abs/2311.00022). Two of the three addresses were out of date, so those copies weren't delivered.
- **What it was about:** whether we've misread a sign convention in the notebook, with [Gravity 48](papers/gravity/gravity-48/README.md) attached. We said their wider conclusion may well still hold, that AI did the work and that no specialist has checked it.

## Before we email anyone

Work we might write to its authors about one day, and how sure we are so far, is in [CONTACTS.md](CONTACTS.md).

We want to help physics move forward. Sometimes that means telling someone about an error in a paper or a dataset, or a small finding they'd value. But every message lands on a busy person who has given years to their subject. Many physicists are probably already getting AI-written messages from people outside the field, and that must be frustrating. So an email has to earn their time.

**Only suggest one if it passes one of these tests**
1. **We're very sure, and it matters.** We've tried hard to prove ourselves wrong and failed, and the problem affects results that people use or rely on.
2. **We're less sure, but a lot is at stake.** If we're right, the value to physics clearly outweighs the risk of wasting their time. The message must say plainly how unsure we are.

Answering a question they asked in print is a good reason to write, but the answer still has to pass a test.

**Don't email about** typos, slips that change nothing, ideas with no checked result, or anything they've already corrected. Don't ask strangers to review our work, endorse it or promote it. Put it in [NEW.md](NEW.md) instead, where anyone can find it.

**Check these first**
- A fresh agent has tried to prove us wrong, and has checked every fact in the message.
- We've read the latest version of their paper, including the parts that count against us, and quoted its scope fairly.
- We've looked for a correction, and for anyone who has already pointed it out.
- We've said what we couldn't check.
- We aren't already waiting for a reply from the same person.

**How to write it**
- Keep it short. Say exactly where to look: the section, equation or row.
- Give them something they can check in a few minutes.
- Say that AI was used, that Andrew isn't a specialist and that no specialist has checked it.
- Ask a question. Don't announce a verdict. Say what isn't affected, and leave room for us to be wrong.
- Read the page we link to as if we were them. Fix anything rude, overstated or confusing first.
- Don't press for a reply. If none comes, leave it there. Silence doesn't mean they agree.

**Andrew decides, and Andrew sends.** An agent may suggest a message and draft it, with a line on which test it passes and what could be wrong with it. How to write and save the draft is in the [draft-email skill](.claude/skills/draft-email/SKILL.md). If it's borderline, don't send it. Write to people one at a time about one thing, never in bulk.

If they reply, thank them, whatever they say. If they show we're wrong, fix our records the same day.

## When you add a message

1. Give it the next M number, and fill in the same points while you still have the context.
2. Say what we knew at the time, including what counted against us.
3. When a reply comes, change the status to "Replied", "Confirmed", "We were wrong" or "No reply", and add the date and what we did.
