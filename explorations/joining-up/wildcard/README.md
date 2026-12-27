# The unexpected link: what positivity adds to supersymmetry's equation

**Short answer.** This does not meet the bar for a breakthrough. It is a tidy link between known results in a narrow field. In theories with the most supersymmetry, in ten and nine flat dimensions, the first correction to graviton scattering obeys a known equation, and unitarity makes it positive. Together these prove, *for the cutoff defined by that correction*, statements that string theorists conjecture for the true cutoff. Most of the parts were already published. We found no earlier example of the two being combined.

**How it was checked.** A referee read the first version (`REFEREE.md`), a separate solver worked from the question alone (`blind/REPORT.md`), and a separate searcher checked prior work (`SEARCH.md`). Several statements were added after that, and nobody has refereed them. No specialist has checked anything.

## The two facts

Neither is ours.

- **Supersymmetry** makes the correction, E, obey an equation on the space of vacua. Derived by Green and Sethi, and by Wang and Yin.
- **Unitarity**, which says probabilities add up to one, makes E positive in nine and ten dimensions (2102.02847, 2612.37743).

A bigger E means a lower cutoff, the energy where gravity as we know it stops working. R40 and R89 in this repo prompted the idea, but they are not the source of either fact.

## What survives

Every row takes the physics inputs in `PROOF.md` as given.

| Claim | Label | Read by a referee? |
|---|---|---|
| D = 10, IIB type: the space of vacua is not compact. This needs only the equation and a non-zero E, not positivity | PROVED from the inputs | Yes |
| D = 10: within distance d of every vacuum there is one with a cutoff lower by exp(-d/sqrt(72)), up to a fixed factor. This is the minimum rate conjectured in 2306.16450 | PROVED from the inputs | Yes |
| The same along one direction from every vacuum | PROVED from the inputs | **Not yet** |
| D = 10: the cutoff never changes faster than 1/sqrt(8), in any vacuum. The mathematics is KNOWN (Borbely 1998), and so is the number in far limits (2506.03253) | PROVED from the inputs | Yes |
| D = 10, finite area: E is a positive mix of Eisenstein series, with no assumption about growth | PROVED from the inputs | Yes |
| E is unique up to a constant exactly when the area is finite and there is one cusp (finitely generated groups). The cutoff then falls at exactly the string rate in the far limit | PROVED from the inputs | **Not yet** |
| D = 10, infinite area: the cutoff falls no faster than 1/sqrt(72) in almost every direction (finitely generated groups) | PROVED from the inputs | **Not yet** |
| D = 9: not compact; slope at most 1/sqrt(7); guaranteed fall at rate sqrt(2/63) | PROVED from three equations whose *numbers were fixed by matching to string theory* (1505.05861) | **Not yet** in this form |
| D = 8: not compact. D = 3 to 7, finite volume: E must be negative somewhere | PROVED from an equation its source says has no general proof | **Not yet** |
| E has a floor above zero in every case | **Withdrawn.** Its extra assumption is FALSE in string theory | The referee broke it |

In D = 10 the inputs do not assume string theory, though Wang and Yin used a string calculation to fix one number. In D = 9 string theory was used to fix all five.

`scripts/verify.py` checks the formulas, with planted failures. All checks pass.

## Who would use it

Specialists on the distance conjecture and the species scale who use these equations. They now assume an exponential form at large distance. The closest paper, 2506.03253, says an independent reason for that form would help "motivate the Distance Conjecture". In ten dimensions positivity supplies much of it. It predicts nothing we could observe, because our world does not have this much supersymmetry.

## Weakest points

1. It is about the cutoff defined from E. It does not show that light particles appear.
2. It covers only theories where string theory is already the only known example.
3. The string *rate* needs finite area, which is assumed.
4. The nine-dimensional numbers rest on string theory for now.

## What this leaves open

- **Sixteen supercharges.** Is there any coupling there that is both protected by supersymmetry and given a sign by unitarity? The blind solver argues that the obvious candidates have one or the other, but not both. A proof either way would settle how far this method goes.
- **Finite area.** Can unitarity show that the cutoff falls strictly faster than 1/sqrt(72) in every far direction? With Theorem 6, that would give finite area instead of assuming it.
- **A floor on E.** With several cusps, or infinite area, can E tend to zero in a consistent theory? Graviton scattering would have to fade away at fixed Newton's constant. Our first argument against it failed.
- **Nine dimensions without string theory.** Do supersymmetry identities, or dimensional reduction, fix the five numbers in eq. (5.40) of 1505.05861?
- **From cutoff to particles.** When E grows without limit, does the same dispersion relation force an endless tower of light states, or could a few do?

Other links tried, and what failed, are in `DEAD-ENDS.md`. Prior work is in `PRIOR-WORK.md`.
