# Log

## 26 December 2026: written before running anything

Andrew's question, split into versions that can each fail:

| | Version | What would kill it |
| --- | --- | --- |
| A | Gravity between two bits of matter switches off closer than some length | A lab test that sees normal gravity at that length. Whatever is left is the allowed window |
| B | Matter has to be touching, or nearly, for gravity to act | Any normal gravity across an empty gap |
| C | Only objects above some size feel gravity | A single particle that falls |
| D | Sparse matter gravitates differently from packed matter, and that explains galaxies | (1) The effect has the wrong sign. (2) Something other than density sorts the galaxy data better. (3) The Solar System would show it |
| E | One force looks different at different scales, in steps | Steps that would have been seen, or a clash with how known forces behave |

**Galaxy test, fixed in advance.** SPARC rotation curves. Quality 1 or 2, inclination at least 30 degrees, speed error under 10%, starlight mass-to-light ratios 0.5 (disc) and 0.7 (bulge). For each point take the mass discrepancy, observed pull over pull from visible matter. Sort the points by g/R^p, where g is the visible pull and R the radius.

- p = 0 sorts by pull. p = 1 sorts by average density inside R. p = -1 sorts by depth of the gravity well. Radius alone is run separately.
- Score: scatter of log discrepancy about a smooth curve, fitted with whole galaxies left out.
- Error bars: resample whole galaxies.
- **Density version survives** if the best p is within its error of 1. **It fails** if p = 1 is excluded at 95%.
- **Control:** fake galaxies with a density rule planted, and with a pull rule planted, using realistic errors. The method must recover p near 1 and near 0.
- We expect p near 0, because this is close to a known result (McGaugh 2004). This is a check, not a discovery.

**Solar System test, fixed in advance.** Use the published threshold density and formula of refracted gravity. If measured densities at Saturn give a change in the Sun's pull larger than the tracking limits, the version that uses the raw local density fails.

## First results (not refereed)

- **Galaxies:** best p = 0.0, range -0.1 to 0.1. Density (p = 1) is excluded and never won in 200 resamples. Planted density rules came back as 0.6 to 1.0, planted pull rules as -0.9 to 0.0, so the method leans slightly low.
- **Sign:** in all 149 galaxies the outermost point is pulled harder than visible matter allows, 4.3 times harder in the middle case. Gravity that fades in sparse regions would do the opposite.
- **Solar System:** with raw local density, Saturn would feel a Sun 11% to 120% heavier than Earth does. Densities and limits still need checking against sources.

## Version F, from Andrew mid-session: two kinds of gravity. Written before running

"Maybe above some threshold it isn't gravity, it's a second, distinct force."

Take the pull that visible matter can't explain and call it the second force. If it's an ordinary force made by visible matter, it adds up: at a given radius, twice the mass gives twice the force. That holds for **any** range or law of distance.

- Test: SPARC, points beyond 3 disc scale lengths, same quality cuts as before. Fit log(extra pull) = a log(visible mass) + smooth function of radius. Resample whole galaxies for errors.
- **An ordinary second force survives** if a is within its 95% range of 1. **It fails** if 1 is excluded.
- a near 0.5 would mean a force that doesn't add up: four times the mass for twice the pull. Tully and Fisher's rule already suggests this, so expect it.
- Controls: plant a = 1 and a = 0.5 with realistic errors and recover both.
- Second method: compare pairs of galaxies at matching radii, with no fitted curve.

## Results for F and the Solar System (refereeing under way)

- **Second force:** extra pull grows as mass^0.42 (0.34 to 0.48); matched pairs give 0.40 (0.32 to 0.47). A planted additive force came back as 0.89 +- 0.06 and a planted 0.5 as 0.41 +- 0.05, so the method reads about 0.1 low. An additive force from visible matter is excluded. A square-root rule fits.
- **Solar System, with sourced densities:** galaxy fits applied point by point change the Sun's pull at Saturn by 10^-5 to a factor of 3.8. The cluster fits pass if dust counts, but fail on gas alone. The 2016 paper already speculated about averaging over "tens of astronomical units or larger". A sharp averaging ball must reach past Saturn (9.6 AU); a bell curve needs only 1 to 2 AU.

## Blind check of the galaxy test

A fresh agent got the question but not our method or answer, and wrote its own code (`blind-check/`). It agrees: pull predicts missing mass best (typical miss 0.113 +- 0.007 dex), then enclosed density (0.153), local starlight density (0.154) and radius (0.223, nearly useless). Its best exponent is -0.09 +- 0.07, but moves between -0.26 and +0.23 with different choices, so trust the ranking more than the number.

Its best objection: pull is itself a kind of packing. GM/R^2 is mass per unit **area**, up to a constant. So we've ruled against packing by volume, not packing in every sense.

## The referee's report: two corrections

A fresh agent was asked to break the second-force and Saturn results, with its own code (`referee/`).

**Second force: we claimed too much. Corrected.**
- FALSE as we put it: "any ordinary second force made by visible matter is excluded". What fails is one force that treats all visible mass the same.
- Two escapes survive in SPARC. A force that couples differently to gas and stars does nearly as well as the square-root rule (scatter 0.160 against 0.143), and so does an additive force plus a constant pull that ignores mass (0.150). Both use many more free numbers.
- The power depends on how you fit: 0.39 +- 0.04 one way, 0.55 +- 0.03 treating both sides equally, 0.77 the other way. "About 0.4 to 0.8, not 1" is fair. "0.42" on its own isn't.
- KNOWN: the argument is Milgrom's and Sanders', and appears in Aguirre et al. (hep-ph/0105083).

**Saturn: the main point holds, our averaging widths were FALSE.**
- With raw density the published galaxy fits still miss badly. "At least 10^-5" isn't a strict floor: three times more dust gives 2x10^-7 for discs, still far above the limit of about 2x10^-10 from Saturn's orbit.
- We said averaging over 9.6 AU (sharp ball) or 1 to 2 AU (bell curve) was enough. We'd left out Saturn's own mass. With it, 9.6 AU is necessary but not enough.
- The referee's model needs roughly 1,000 AU for a sharp ball and 30 AU for a bell curve. Our rough scaling, (distance/width)^4, matches its trend for the ball. Nobody has checked the bell curve figure.
- The covariant version of the theory escapes this argument, but hasn't been shown to be safe.
