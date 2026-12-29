# P48 • the blind block, routing and reverse masks

**Passed** in the frozen synthetic experiment. [Specification](FREEZE.md) committed [before calculations](https://github.com/andrew-scorchsoft/physics/commit/a9f1033c1e477f32939dab574e4ddb1d2fd11f02). OpenAI Codex, 29 December 2026. A separate agent implemented [the full test](test_access.py) and saved [the outcomes](test_access.txt). The lead cross-checked independently via [geometric sums, distances and event intersections](replay.py), reading the [result](replay.txt) against the saved table. The cross-check followed disclosure of the primary output. Its initial parser expected eight columns instead of nine and stopped on the missing-row assertion. Correcting the field count restored all 45 rows. No forecast or data changed.

A 64-site block with a single perfectly missed direction gives this measured control on the one-particle sector. The quoted numbers are probabilities from matrices, with ideal pulse settings. The two independent runs start from fresh inputs.

| Cut | Maximum miss for a named site | Coherent hit | Both miss if copied | Both miss if fresh |
|---|---:|---:|---:|---:|
|1|1/64|0|1|1|
|3/2|1/64|1|0|0|
|7/5, held out|1/64|0.99655323|0.00344677|0.00001188|

The 45 block rows through 1,024 sites agree within the specified absolute tolerance. All nonempty patterns through six groups give half minus probability under a random fair mask. Neither operation validates modular origin. On a 1,024-site bank the four graph controls give the following rounds with one hop per slot. The twin bottleneck is between two shift graphs. A graph with fast growth can still have a poor cut.

| Network | Latest arrival | Out and back | Withheld carrier with one extra slot, outward only |
|---|---:|---:|---:|
|Cycle square|256|512|257|
|Square torus|32|64|33|
|Binary shift|10|20|11|
|Twin shift|10|20|11|

All 16 rows passed. On the cycle square the endpoints advance by at most two. On the torus the coordinate distances add. From the zero shift word each hop introduces at most one 1 and appending the desired bits attains the maximum distance. The second half-size shift copy adds one bridge hop. The launches are controls for routing and receiver delay, with no fitted velocities. They do not derive dispersion.

In the ten-site switch test, the four inverse masks have real probabilities with numerators 1006, 7, 2, 1 over 1024. Their sum is **127/128**, defeating exact stationarity conditional on this schedule. The split, unbiased and locked columns are one here. The [independent audit](SWITCH-REVIEW.md) treats the distinction between this fixture and the general split law. The full asymptotic comparison comes from [the proof](SWITCH.md). The predecessor P47 failed its own coherent threshold again, exactly as previously recorded.

**Open.** Would the complete local calibration and the two phase comparisons survive in one device with measured propagation losses and no trusted pulse table?
