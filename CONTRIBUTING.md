# Tell us we're wrong

The most useful thing you can do is break something here. You don't need to be polite about the physics.

- **Found a mistake or counterexample?** [Open an issue](../../issues/new/choose) with the result's ID, such as R19, and the smallest example that shows the problem.
- **Know an earlier paper that did this first?** Send the link and the page or equation. We'll credit it and change the claim.
- **Did we get your paper wrong?** Tell us what we misread. We'll fix [the record](CLAIMS.md) and say so.
- **Have a better direction?** Score it with [the guide](DIRECTIONS.md#how-scoring-works) and say what would kill it.

If you'd rather not post in public, email Andrew at [andrew.research@lee-ward.com](mailto:andrew.research@lee-ward.com).

## House rules

1. **Say how you know.** Is it proved, calculated, measured or guessed?
2. **Write down the kill test first.** What result would make you drop the idea?
3. **Keep failures.** Change the status to false. Don't delete the entry.
4. **Quote other people's scope fairly.** Give the section or equation, and include what they didn't claim.
5. **Link to big datasets.** Files over 1 MB don't go in the repo.
6. **Cite data properly.** Add every outside source to `registry/data.toml`.
7. **Say which AI you used,** and what a person checked.

Append new result records to `registry/results.toml`. Older records live in numbered `registry/results-archive-*.toml` files; edit the existing record in its own file, do not duplicate it. The shared reader in `tools/registry_io.py` concatenates archives in sequence and the current file last. If the current file nears 1 MB, move a consecutive prefix of complete records to the next zero-padded archive (never reorder by result ID), and verify the parsed list is unchanged.

After editing `registry/`, run `python tools/build.py` and `python tools/check.py`.
