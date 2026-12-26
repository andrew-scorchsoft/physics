# Log

One agent, 26 December 2026. No git was used by it. No referee yet.

## Plan, before any numbers

Kill test (already committed): one blur length, with any allowed noise strength, that passes the sodium, LIGO, X-ray, short-range force and wave-energy limits together. Do the wave energy first, because it's the likeliest to decide.

## Literature

Searched arXiv's listing, the web, GitHub and Semantic Scholar's citation lists on 26 December 2026.

- Terms: postquantum or classical-quantum gravity with smearing, blur, form factor, cut-off, wave energy, expansion, dark energy, overclosure. Also Karolyhazy, gravitational decoherence with waves, collapse models with LISA Pathfinder, stochastic gravity, high-frequency waves, torsion balance with smearing.
- Citing papers checked: 2511.10738, 2605.05375, 2603.29230, 2603.26075. The service refused the rest, so papers that cite 2611.38148 or gr-qc/9302028 weren't listed.
- GitHub: one project on this theory, a 2024 coding of the original idea. Nothing on blur or wave energy.
- Closest: gr-qc/9302028, which has the same squeeze in outline for Karolyhazy's model. All papers in the README's table were opened.
- Not opened: 1706.02312 (dark energy in classical channel gravity), title only.

## Set-up

- Everything is written with R(k), what's left of the pull, and N(k), the noise over plain noise. Loss is R²/N times the plain theory's.
- The least noise comes from the inequality between the two constants (alpha at least 3 beta), as in `classical/`.
- Naive mix-up avoided: blur the field one way only and cut the noise by the same g squared, and the loss isn't blurred at all.
- Energy made per Hubble time over critical density: q = D R_H³/(18 pi²) times the integral of 3 k² N. Most allowed, from `classical/`: 1.28 if waves add energy, 3.58 if only their pressure counts.
- Pathfinder: the loss shakes each cube. Noise 1.74 fm/s²/rtHz between the cubes, cubes of 1.928 kg and 46 mm.

## Checks

| Check | Result |
| --- | --- |
| Unblurred cluster against `classical/scripts` | Pass, 0.3% |
| Sodium: sum over k against ordinary space | Pass, better than 0.2% |
| Pathfinder: sum over k against a blurred cube in space | Pass, 0.1% at 37 micrometres, 3% at 1 mm |
| Published collapse limit from Pathfinder, 3e-8 per s (1606.04581) | Pass, 2.98e-8. First try missed by 20%, from a coarse grid |
| X-ray edge at LIGO's limit against `classical` claim 9 | Pass |
| Wave energy, mode by mode through the real expansion | Pass, 0.1% |
| Best N(k): blind search against Cauchy-Schwarz | Pass, and 300 random N(k) don't beat it |
| Planted: noise length twice the blur length | Infinite loss, as it should be |
| Force: Newton's chi-squared against the thesis | 275.5 against 275.0 (`fat-graviton/`) |
| Force: published kind of blur | 28.3 micrometres here, 27 published |
| Force: two ways to work out the torque | Agree to 1 part in 10,000 near 52 micrometres |
| Force: 60 fakes with no blur | None prefers blur. Median limit 41 micrometres |
| Force: 60 fakes with 37 micrometres planted | Median fit 37. Never wrongly excluded |
| Force: 60 fakes with 45 micrometres planted | Found in 86%. Wrongly excluded in 1% |
| Any shape: best found against a floor from duality | Agree to 0.1%, at 40 and at 160 steps |
| Any shape: families put through the full fit | All above the floor |

## What changed on the way

- The 39 micrometre upper edge in `classical/README.md` claim 9 came from a limit on extra attraction. For blur the published number is 27, and it applies to one shape only. That file hasn't been edited.
- Pathfinder turned out to matter far more than sodium. It wasn't in the plan as the main limit.
- The any-shape numbers fell as the steps got finer: 3.79, 3.11, 2.80, 2.74 times 10^16 at 24, 40, 60 and 160 steps. Sodium: 9.3, 5.8, 4.5, 4.3 times 10^4. The README quotes the 160-step floor.
- With no blur at all, the same Pathfinder sum asks for about 10^30 times more noise than LIGO allows. Unchecked, and in `proposals.jsonl`.

## For the referee

1. Does the loss term really shake Pathfinder's cubes at millihertz, in this theory and not only in collapse models? If not, use the sodium figures.
2. Is the noise in travelling waves tied to the loss for still matter at each wavelength? Everything rests on it.
3. Is R²/N the right loss when matter is blurred and the noise isn't the same shape?
4. Is q at most 3.58 the right limit for energy this large and this short in wavelength?
