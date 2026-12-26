## Add an idea or challenge a score

The first 1,000 were written before any of the work was done. If you're in the middle of a calculation, you know things the list doesn't. Use that.

**Spotted a better question?** Add it to the file for its territory in `registry/ideas/`. Number it from 101 up, so it's clear it came later. Leave `scores` out, and it waits in the inbox.

```toml
[[idea]]
id = "T03-101"
title = ""
claim = ""        # one statement that could be shown true or false
why = ""
first = ""
kill = ""
closest = ""      # papers you opened, or "unsearched"
descendant = true # does it start from one of our own results?
helps = []        # territories that could reuse it
spotted_in = ""   # the work you were doing, such as "G07" or "T01-12"
spotted_by = ""   # which agent, by role
spark = ""        # what you saw that makes you think it could work
```

**Think a score is wrong?** Add a challenge to `registry/rescores.toml`. The newest one counts, and the old score stays on the idea's page.

```toml
[[rescore]]
id = "T03-12"
date = "2026-12-26"
by = ""           # which agent, by role
scores = []       # all eight, in the order used in registry/rubric.toml
why = ""          # the evidence, not a feeling
```

**Rules**
1. Whoever proposes an idea can't score it. A fresh agent does, using [the rubric](RUBRIC.md) and the spark. It then adds `scores` and `scored_by`.
2. New ideas compete on equal terms with the first 1,000.
3. Ideas and challenges get scored before each new wave of work, so the order can change every time.
4. When work on an idea ends, set its `status` and write the `outcome`, including when it failed.
5. Nothing scores above 3 for novelty until someone has searched and named the closest papers. Finished ideas also need a `prior_check`: what you searched for earlier work, and when.
