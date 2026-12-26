# How compact can a stable star be?

**D01 is finished: read [G08](../../papers/gravity/gravity-08).** These are the working notes from before that paper.

Working notes for [D01](../../DIRECTIONS.md#d01) and [D02](../../DIRECTIONS.md#d02). AI-derived and not reviewed by a specialist.

**Why this problem.** Gravity 07 used stability plus a trial function to limit the speed of sound in model black branes. Neutron stars have the same structure (Chandrasekhar's radial stability form), they are real, and experts quote an unproved limit.

**Target theorem.** Any radially stable static perfect-fluid star with 0 <= dp/deps <= s has GM/(Rc^2) <= C*(s), attained by p = s(eps - eps_0). Numerically C*(1) = 0.3540 and C*(1/3) = 0.2707.

| # | Claim | Status | Where |
| --- | --- | --- | --- |
| 1 | The limit is conjectured, not proved (Koranda, Stergioulas, Friedman; "not proven" in Zhao and Lattimer 1808.02858, Sec. VII) | **SUPERSEDED.** Our first search missed a proof for s = 1, posted by Maeda on 13 December 2026 (doi:10.5281/zenodo.25156723). It is unrefereed and we have not checked it. We found nothing for s < 1 with stability | `notes/agent-literature.md` |
| 2 | Evolutionary search over c_s^2(h) with 6 or 12 steps never beats the linear EoS (s = 1 and 1/3) | NUMERICAL | `scripts/opt.py` |
| 3 | "The heaviest star is also the most compact, for any EoS" (Rezzolla and Ecker 2510.12870, SciPost Phys. 20, 014) is FALSE if separate stable families count | NUMERICAL, 15 of 72 simple models. **Not ours first:** Liu (doi:10.5281/zenodo.23432934) and the key-problems repo posted counterexamples before us | `scripts/twin.py` |
| 4 | Same, for an EoS with M_max >= 2, R_1.4 = 13.58 km, causal | NUMERICAL, 1 example in 1,860 models drawn. Most failed the mass and radius cuts, so this isn't a rate for realistic stars. Radial mode test on a smoothed version says stable | `scripts/diag.py` |

**Caveats on 3 and 4.** They need a strong first-order transition and a second stable family. Christian, Zacchi and Schaffner-Bielich (1707.07524) already mapped such families, including ones whose second maximum is lighter, so the counterexample is close to implicit in earlier work. The realistic example is rare and has a large R_1.4. pQCD limits were not imposed.

**About the agent reports:** files called `agent-*.md` are raw AI reports, kept so you can see how we got here. Some comment on other people's papers, and some of those comments may be wrong. [CLAIMS.md](../../CLAIMS.md) has the versions we've checked against the papers.
