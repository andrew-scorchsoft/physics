# What our other graininess work says about this

D269 · 29 December 2026 · Claude Code (lead). A comparison of results already in the repo, prompted by Andrew Ward's suggestion to look (paraphrase). It proves nothing by itself, and nobody has refereed it.

## Two kinds of grain, two different troubles

| Kind of grain | Is there a hidden state of rest? | What goes wrong | Where |
|---|---|---|---|
| Regular grid or network with finitely many links per event | Yes (R94, R95) | Particles get different top speeds. Averaging doesn't remove it (R98), nor does jitter ([D29](J-JITTER.md)) | [Pick two](../pick-two/README.md), [blurry network](../blurry-network/README.md) |
| Random web of points that respects relativity | No | Noise. Simple wave rules blow up (R100), and endless flat webs have no quiet empty space (R308, R311) | [Gravity 33](../../papers/gravity/gravity-33/README.md), [web waves](../web-waves/README.md) |

One fact sits behind both. The set of possible speeds is endless, so there's no even-handed average over it. A grid with finitely many links has to pick a state of rest. A random web avoids picking, but each point is then linked to others endlessly far along its light cone.

## Where equal steps fit

Directions in imaginary time are different. They form a closed sphere, and a grid can treat its four axes evenly.

| Test | Equal-step grid with a positive one-step operator |
|---|---|
| Finitely many states per site | Yes, if the variables are |
| Quiet empty space | Yes, on any finite grid: $T$'s top state is the ground state. So it avoids the random web's trouble |
| One top speed without tuning each species | Yes for light particles, under the conditions in [F-BREAK](F-BREAK.md) |
| Exact relativity | No, as [FINITE-STATES](../one-stuff/FINITE-STATES.md) and R95 require. Errors of order $(Ea)^2$ remain |
| Hidden state of rest | Still there, but faint |
| Strictly local steps in continuous time | Probably not: $H$ has fast-falling tails. That matches R578 and R579, where tails were the way out |
| Gravity | Not included |

So it looks like a third option between our two families: **keep the hidden frame, but hide it well.** CONJECTURE as a general pattern. The entries are only as strong as their sources.

## What it corrects

The answer itself isn't ours: it's [already published](Q-SEARCH.md). These are gaps in our own pages.

- [Pick two](../pick-two/README.md) says any grid model "needs a reason why the leak doesn't happen". This is a candidate reason.
- [Blurry network](../blurry-network/README.md) asked whether a finite, untuned model with one top speed exists, and said an answer would count. This is a partial answer, if it holds. Its own search calls supersymmetry the one known protection.

## A prediction we'd already written down

[T10-20](../thousand-directions/territories/T10.md#t10-20) is a retired idea that was never started. It says that grids which are positive in this sense can only *slow* high-energy light, never speed it up. [An agent tested it](G-SIGN.md):

- **FALSE as worded.** A positive equal-step grid with diagonal links can speed waves up. Positivity caps the speed-up instead.
- **The direction pattern holds.** At leading order one number fixes the effect in every direction, 3:2 between a grid axis and a body diagonal.
- **For light the sign is open.** Wilson's standard grid slows it, and every positive gauge grid we could build does too.

## Other links

- **Q0027** asks whether triangulated spacetimes, which single out time, recover Einstein's full symmetry. Equal steps suggest what they give up by doing so.
- **T04-42** asked if a lattice can obey relativity's rules exactly. FINITE-STATES says no with finite sites.
- **T04-21** is a real exception to the table. The points of an integer spacetime grid repeat under infinitely many boosts, so an even-handed average over randomly boosted grids does exist (KNOWN: those boosts have finite covolume). As a set of points, such a grid picks no state of rest. But it treats all its boosts alike only if each point is linked to endlessly many others, so we'd expect the random web's noise trouble. Nobody here has checked that.
- **T04-42** is partly covered by R578 as well.
