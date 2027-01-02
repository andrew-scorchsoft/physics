# Rules agents get wrong here

You can work out the layout from `README.md`. This file only holds what you can't, or what past agents got wrong. Keep it short: add a line when an agent makes a new mistake, and delete a line once a check in `tools/` catches it.

**What we're aiming for**
- A real step forward in physics, ideally towards unification. That's the bar. Don't call a correction, a side result or a tidy proof a breakthrough.
- Before you pick work, ask: if this comes out as hoped, who would think or do something differently? The more physicists, the better. If it's nobody, pick something else.
- A meaningful step in a narrow field is worth doing, because steps add up. It counts if specialists in that field would use it, or if it moves a bigger question. Say which.
- Failed ideas count when they rule something out. Write down what they rule out and what that points to next.
- When you report, say plainly whether anything has met the bar. So far nothing has.

**Research history and Andrew’s steering**
- Keep [RESEARCH-JOURNEY.md](RESEARCH-JOURNEY.md) concise and current. When Andrew contributes a useful physics question, thought experiment, connection or steering decision in a chat, record the date, the idea (quote accurately or label a paraphrase), what it changed, and a link to the resulting public work. Record material failed ideas and meaningful Claude/OpenAI handovers too. Credit the actual contribution; distinguish Andrew’s steering from AI derivations, checks and specialist validation. Do not infer attribution from branch names alone; use signed commits and paper-specific records, or mark it uncertain. Link detailed origin notes instead of copying transcripts, and omit private chat links or unrelated details. Update on meaningful turning points, not every exchange.

**Balancing big questions and small steps**
- Big discoveries often grow out of small results, so small work is welcome. It goes wrong when we stop asking where it leads. "It's easy to finish" and "it might lead somewhere" are both excuses.
- Before a small step, write one line saying what it feeds: a bigger question, someone who'd use it, or something odd it might explain. "It's the next case" isn't an answer.
- Aim for roughly half the effort on big questions, a quarter on small steps and a quarter on joining up what we have. It's a guide, not a quota. `tools/active.py` shows where recent work went.
- After two follow-ups in one line, look sideways before a third. Ask a fresh agent what the results change elsewhere: other fields, open problems, our other results, the real world. Carry on if it finds a use, or if the last step surprised us. Otherwise park it, and say what would bring us back.
- Follow a surprise, however small: a clash with something people trust, two numbers that shouldn't agree, or one cause behind two results. That beats any plan.
- Match the checking to what rests on it. Check hard if it contradicts a paper or other work builds on it. One fresh reader is enough for a small step.
- Running several agents? Give each a different job, not the same one: search, solve it without being told our answer, try to break it, look for wider uses. Kill weak ideas before you spend more on them.

**Other sessions may be running that you can't see**
- Run `python tools/active.py` before you choose any work, even if you're only told to "carry on". It lists recent unmerged branches and what they claim.
- Don't do the same work as a live branch. Pick something else, or something that adds to it, and tell the user what you avoided. Never push to a branch another session is using.
- Claim your work before you start: set the `status` of the idea or direction to `"active"`, commit and push. Work that isn't pushed is invisible to everyone else. Push again after each finding.
- If a claim has had no commits for 3 days, treat it as abandoned. Read what it left before you take over.
- When you finish or stop, change the status and write the `outcome` and `verdict`.
- Give out result, claim or prediction numbers last. `tools/active.py` shows the next free ones. If `main` has used yours by the time you merge, renumber yours.

**Before you start**
- When an exploration accumulates several substantial lines of work, maintain a short start-here research map: goal, decisive evidence, failed shortcuts, unresolved blockers, and links to the underlying detail. Date its snapshot and name the verified revision. Read it first; replace superseded conclusions only when they materially change, rather than append a diary. See [G49 example](explorations/five-track-audit/g49-subleading/START-HERE.md).
- Look in our own repo first, before you claim work or search outside it. Run `python tools/related.py` with a few words for the idea, then once more using other names for it. That costs about 2,000 tokens. Open the two or three closest pages and any `DEAD-ENDS.md` beside them, and no more. Ask what fits, what clashes and what already failed. Put one line on it in your starting note, and pass it to any agents you brief.
- Do that again when an idea changes shape. On 29 December 2026 an agent missed three projects of ours on grainy space until Andrew asked.
- Search for **positive bridges**, not just duplicates: try the target observable, mathematical method and equivalent descriptions under different names. Check whether an older result in another field supplies a tensor, calibration, exact benchmark, bound or counterexample that makes the new direction feasible. Record useful links and why they transfer (or do not); require an independent derivation where agreement could be circular. On 31 December the G49 and D345 results helped calibrate an independent wrapped-M5 worldvolume calculation (D358), even though the full physical prediction remains open.
- Never read `RESULTS.md`, `DIRECTIONS.md` or `NEW.md` whole. They're huge, and the tool searches the same results and directions.
- Finish a full search before you try to prove anything. A separate agent does it, opens the closest papers and writes down what they cover. A few quick searches don't count: that's how we spent a round proving a 1997 theorem. Before a new round, one agent searches the top 20 or so candidates and drops the published ones. Three of our first ten headline results were already out there.
- Write down what would kill the idea, then try that first.

**While you work**
- Don't write "proved" unless there's a written proof. A search that found nothing isn't one. Use PROVED, NUMERICAL, CONJECTURE, FALSE or KNOWN.
- Don't cite from memory. Three titles written from memory were wrong, so open the source and check it.
- Don't judge someone's paper without opening it. Quote the section and its scope, be fair, and say what would change our mind.
- Copied a formula? Check it against something its source says about it, like where it peaks. We put a cube in the wrong place and got a limit three times too tight. Give blind agents the source, never your copy of it.
- Don't trust one numerical method. Confirm with a second, independent one before you believe a surprise.
- Don't referee your own result. Give a fresh agent the claim without your reasoning and ask it to break it. For a result that matters, give another one only the question, not the answer.
- Changed a proof after its referee finished? It's unchecked again. Get a fresh referee for the new part, or say plainly that nobody has checked it.
- Say how a proof was checked, not who approved it. Use the `checked` labels in `RESULTS.md`, and pick the weaker one if you're unsure.
- Don't ask Andrew whether they know a physicist who could check something. Say plainly that no specialist has checked it, and carry on.
- Don't tidy away failures. Mark them FALSE and keep them. Correct a published paper with a new version, never a quiet edit.
- Save findings little and often, because sessions end without warning.
- Sign your work, whichever AI you are. End every commit with a `Co-Authored-By:` line naming yourself, even when it goes out under Andrew's name: on 28 December 2026, 291 commits named no AI. For those, the branch in the merge commit is the best clue.
- Before drafting, updating or rendering any research paper or standalone working manuscript, read [the physics-research-paper skill](.claude/skills/physics-research-paper/SKILL.md). It supplies the established paper style, portable PDF renderer, provenance and review gates; the existing paper's own template takes precedence when revising.
- Working on a paper? Name yourself in its `ai` line in `registry/papers.toml`, and add an `ai_work` line saying which parts you did. Only log what you did or can see in the record. Never guess what another AI did. Andrew uses both Claude and OpenAI heavily, so if we can't tell who did something, credit both equally and don't make either look like the main one.

**Choosing work**
- Start from a problem that physicists say is open, from `OPEN-PROBLEMS.md`. Look at the dominoes at the top first: one piece of work that moves several problems. Don't pick from `IDEAS.md`: it's retired. We checked 21 of its best, and none was worth a round.
- "Still open" there means we looked and found no answer. Check again before you start, and mark it solved if it is.
- Our own ideas are welcome if they help solve a listed problem, or if you can quote a paper that asks the question.
- If you have evidence that a score is wrong, up or down, log it in `registry/rescores.toml` with the reason.
- Found something in data that nothing explains? Log it in `registry/anomalies.toml`, with any ideas that might explain it, even if it later fades. A link proves nothing until the same explanation, with the same numbers, passes on a second, unrelated dataset.
- When you choose work, check "Where data might be pointing" in `IDEAS.md` first.
- Don't score your own idea. A fresh agent does that, using the rubric and your spark. The format is in `explorations/thousand-directions/README.md`.

**Before you call anything new**
- Check whether someone got there first, every time. Search again once you have the final result, because it's rarely the claim you started with.
- Search for the idea, not just our words for it: other names, other fields, the general theorem it might be a case of, papers that cite the closest one, and the papers it cites. Include arXiv, Zenodo, GitHub and the last few weeks. Our first search skipped Zenodo, and three people there had already published half a result.
- Open the closest papers and say exactly what they have and what we add. If one has it, credit it, mark ours KNOWN and move on.
- Can't get a paper that matters? Don't stop, and don't ask Andrew or its author for it. Look for a free legal copy, then read open papers that cite it. If that fails, carry on, and say in the paper that we knew of it, couldn't read it, what we saw instead, and what it might already contain. Say we worked without it, but don't say everything is our own: still credit what we did read. The wording to copy is in `explorations/shared-past/round2/UNREAD.md`.
- Write "we found no earlier example", with what you searched and when. Never write "first", "new" or "novel" on its own.

**When we add something, make sure it's found and shared**
- Sort every result that stands into `registry/finds.toml`: a find if we found no earlier example, or a skip with a reason. Small finds count. This builds `NEW.md`, and `tools/check.py` fails until it's done.
- Say who could use it. If it could really help an author, or the people using their paper or data, fill in `tell` and suggest an email to Andrew. Never contact anyone yourself.
- Ask whether it's worth a paper, on its own or with other finds. If it is, mark it "worth writing" and tell Andrew. Before writing, it needs a full search and a referee.

**Say what our work leaves open**
- End every paper, and every exploration that finishes, with what it leaves open, as physicists do. Name real questions that someone could start on, not "more work is needed". For a paper, sum it up in `leaves_open` in `registry/papers.toml`.
- Log each question in `registry/directions.toml` when you spot it, not at the end, with what you saw that sparked it. This builds `DIRECTIONS.md`, which marks it as ours, not a published paper's. Don't use `registry/ideas/`: that page is retired.
- Search first. If someone has answered it, don't log it. If a paper asks it, link that problem too. Leave the scores out.
- Check whether one piece of work would answer several, ours or published. If so, add it to `registry/dominoes.toml`, and get a different agent to try to break the links.
- Few and good beats many. If nobody would do anything differently with the answer, leave it out.

**When a result holds up, or fails**
- Ask what we'd see in the real world if it's true, and what seeing the opposite would mean. A disproof predicts things too. Log it in `registry/predictions.toml`, with a number where you can.
- Commit and push the prediction before you look at any data. A different agent tests it.
- Check `RESULTS.md` and `PREDICTIONS.md` for results that say more together than apart.
- If nothing could be observed, say so. Most maths results predict nothing, and an invented link is worse than none.

**If you want to suggest an email, or Andrew mentions one**
- Physicists are busy people who deserve our respect, and they probably get plenty of AI-written messages already. Only suggest an email if we're very sure and it matters, or if the value to physics clearly outweighs bothering them. The tests and checks are in `OUTBOX.md`, under "Before we email anyone".
- If our work might matter to a paper's authors, log the paper in `registry/contacts.toml` as soon as you spot it, even if we're unsure. Say how sure we are and what has to happen before Andrew writes. When the work moves, update the entry and add a line to its `history`.
- That page is public, so log the work, not the person. Credit authors by surname as printed, link to the work, and write `about` as a question. Never add contact details, jobs, other personal details or guesses about anyone, even if they're easy to find online. Look up an address only when drafting, and never save it here.
- If Andrew asks whether there's anyone to contact, run `python tools/contacts.py`. Take the entries closest to ready, do what their `before` line asks, then update them and say which are worth a message now, if any.
- Read `OUTBOX.md` first. It says who we've written to, what we said and what to do next. Add new messages there as a short, neutral summary of where things are, never email addresses or the text of any email. If the person might mind reading it, leave it out.
- To draft one, use the `draft-email` skill in `.claude/skills/draft-email`. It has Andrew's style, the checks, and how to save it in their Gmail with the paper attached. Never send it: Andrew does that.

**Zenodo**
- Read `.claude/skills/zenodo/SKILL.md` in this session before anything that signs in to Zenodo or uses its key, and before you suggest or make a GitHub release, because a release can publish to Zenodo on its own. We once published the whole repo before reading Zenodo's AI rules.
- In sessions with the key, every request to zenodo.org may be signed in without you asking. Searching public records (`GET /api/records`) is fine. Anything else needs the skill.

**Public contact in the generated README**
- On 28 December 2026 Andrew explicitly authorised retaining the existing public research address in the root README when pushing paper listings to this public repository. Verify that the contact line matches main. This permission concerns that existing listing only. It does not authorise adding other contact details or sending email.

**Before you finish**
- If your result would change what a newcomer should read first, update "What we've found so far" in `README.md`. Keep it to about eight, with what matters most at the top, not the newest.
- Edit `registry/*.toml`, not the pages built from it.
- Run `python tools/build.py`, then `python tools/check.py`.
- Write in plain UK English. This repo is public.
