# Can a random web carry waves correctly across an expanding universe?

**[D131](../../DIRECTIONS.md#d131) · Started 28 December 2026 · Done.**

The usual rule for sending a wave across a random web of points links points directly. In an expanding universe it gives waves the wrong strength ([Hamilton](https://zenodo.org/records/23851814) showed this in general). [A blind check](../no-shared-vacuum/blind-signal/REPORT.md) found that chains of points inside thin, well-filled intervals carry the missing factor. We tried to build a rule from them.

**What it feeds:** whether a grainy, relativistic spacetime could carry light or gravitational waves across the real universe.

## What would kill it

Written on 28 December 2026, before any work on the rule.

| Test | Killed if |
| --- | --- |
| **W1. Uses only the web** | The rule needs coordinates, the size of the universe, a chosen frame or a hand-picked patch of space. One or two fixed numbers are allowed |
| **W2. Right in flat space** | At high density its average isn't the true response in flat and de Sitter space, on the light cone and nowhere else |
| **W3. Right when space expands** | In a universe like ours, on sprinkled webs and not just on paper, the strength is off by more than 1% from redshift 1 or 3% from redshift 2 as density grows. The plain rule is off by 7% and 20% |
| **W4. Noise under control** | The scatter of a smooth signal, from web to web, grows faster with distance or duration than the plain rule's, or doesn't fall as density grows |
| **W5. Not already out there** | A published rule does this. [The fourth search](../no-shared-vacuum/PRIOR-WORK-4.md) found none on 28 December 2026 |

A proof that nothing on the web can pass W1 to W4 together would also be a good result.

## Where it stands

**28 December 2026: there's a rule that gets the strength on the light cone nearly right. But it doesn't meet W1 as frozen, and it carries only part of most waves.** Read [the corrected report](build/REPORT.md) and [the proofs](build/PROOF.md).

| Check | What it found |
| --- | --- |
| [Referee](checks/referee-1.md) | The rule survives. Two claims were false and several proofs needed repairs |
| [Blind rebuild](checks/blind-numbers.md) | Same strengths, to every digit. The noise depends on the window and the source more than we'd said |
| [Full search](PRIOR-WORK.md) | We found no earlier rule like it, but most of the parts are already published |
| [Check of the referee's additions](checks/check-2.md) | All hold. One had a gap, now filled. The main one is proved in a stronger form |

| Test | Result |
| --- | --- |
| **W1** | **Not passed as written.** Seven fixed numbers, where we allowed one or two |
| **W2** | Pass, for a scalar with conformal coupling, as density grows |
| **W3** | Pass as density grows: off by 0.22% and 2.75%. No simulated web has been dense enough to show it |
| **W4** | Pass in flat space. Not proved in an expanding universe |
| **W5** | Pass |

## What we keep

1. **A limit on what a web can do.** Take any fixed rule that uses only the points between two events, with weights that add up to something finite. It gets the strength wrong at first order in curvature for some universe. A thin sheet of matter close to either end of the ray always fools it, because too few points lie beyond it. PROVED.
2. **A way close to it.** Over any chosen range, a fixed rule can be as accurate as you like for the light-cone strength. PROVED. A simple one gets 0.2% at redshift 1 and 2.75% at redshift 2. The price is noise, from about 3 to 30 times the usual rule's.

**Does it meet the bar? No.** It's a small step for causal set theorists. It covers one simple kind of field, and there's nothing we could measure. Surya's review ([1903.11544](https://arxiv.org/abs/1903.11544), section 5.1) asks for this kind of extension to expanding universes.

## What this leaves open

- **Must exact waves be noisy?** A fixed rule can be exact for all gentle tides if its weights die away slowly enough. Nobody knows whether its noise can stay under control ([D142](../../DIRECTIONS.md#d142)).
- **Can the web supply the tail?** In most expanding universes a gravitational wave leaves a faint tail inside the light cone. This rule has none.
- **What does accuracy cost?** Noise times the square root of the number of points seems to set the error. We have a proved floor and a set of examples, and they're far apart.

**We've stopped here.** We'd come back for a fixed rule with bounded noise that's exact, or a proof that there isn't one.
