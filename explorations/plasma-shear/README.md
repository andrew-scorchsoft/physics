# Do hot gluons lose energy the way a black hole does?

**Status: closed on 26 December 2026. Idea T19-108. We get a modest cap on the viscosity of hot gluons, but it can't test the gravity picture.**

## What we found

1. **The pattern is real in the gravity models.** Slow shear dissipates least, relative to frequency, in a wide class of them and in any number of dimensions. The short proof is below.
2. **It gives a cap, but a loose one.** Suppose the shear response divided by frequency is never lower than at zero frequency. Then at 1.5 Tc the 2022 data allow viscosity over entropy up to about 0.40, and the 2026 data up to about 0.52. The gravity value is 1/4π, about 0.080, so nothing here conflicts with it.
3. **Better data alone wouldn't reach the gravity value.** We invented a plasma that follows the pattern exactly, with data good to 0.01%. With the background known to 2% above 10T, the cap was still 0.21. Knowing the background to 2% down to 5T brings that to 0.14. You'd need to control the spectrum well below 10T, which is the part nobody can calculate reliably.
4. **The data don't need a peak and don't rule one out.**

The largest viscosity over entropy allowed, for different amounts of background above 10T, as a share of the free-gluon formula:

| Data | Temperature | None assumed | At least 70% | 80% | 90% | 100% |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| [2211.08230](https://arxiv.org/abs/2211.08230) | 1.5 Tc | 0.49 | 0.40 | 0.38 | 0.36 | 0.33 |
| [2601.14967](https://arxiv.org/abs/2601.14967) | 1.125 Tc | 0.73 | 0.59 | 0.57 | 0.54 | 0.51 |
| | 1.27 Tc | 0.63 | 0.51 | 0.49 | 0.47 | 0.44 |
| | 1.5 Tc | 0.64 | 0.52 | 0.50 | 0.47 | 0.44 |
| | 1.9 Tc | 0.61 | 0.52 | 0.50 | 0.48 | 0.46 |
| | 2.25 Tc | 0.60 | 0.51 | 0.49 | 0.47 | 0.44 |

NUMERICAL. Every point may move by two of its published error bars. Trusting 90% of the formula down to about 6.7T lowers the caps to between 0.20 and 0.38, but the lattice papers say perturbation theory fits the shear data badly.

**Why 70% to 100%?** The next-order correction lowers the free formula by about 6% to 9% at 10T. The fits in the 2026 paper put the background at about 75% of the formula at 10T and 97% at 20T, for 1.5 Tc. At 2.25 Tc they give about 68% to 75% at 10T.

## Did the stopping rule fire?

Only partly, and we should be plain about it. The 0.48 came from the 2022 paper, and that paper's own data give caps of 0.33 to 0.40, which are below it. The newer, less precise data don't. We stopped because of the second test we wrote down before extracting the data. The cap does hold for every shape that obeys the rule, which the published fits don't offer. But it's looser than those fits, it doesn't conflict with 1/4π, and better data of the same kind wouldn't change that.

## Why it was worth trying, and what's already known

- [Kajantie, Krššák and Vuorinen (2013)](https://arxiv.org/abs/1302.1432) already compared a gravity model of hot gluons with lattice data and perturbation theory. Comparing the two isn't our idea.
- [Meyer (2007)](https://arxiv.org/abs/0704.1801) already got viscosity over entropy below 1.0 from positivity and an assumed peak width.
- The peak-free fits in 2211.08230 give 0.15 to 0.22. Ours is an upper limit over every peak-free shape, so it's looser by design.
- [Casalderrey-Solana, Grozdanov and Starinets (2018)](https://arxiv.org/abs/1806.10997) saw a peak appear in a related plasma as the coupling gets weaker. So the no-peak pattern belongs to the simplest gravity models, not to every plasma with a gravity description.
- We found no earlier example of this particular cap in five web searches on 26 December 2026. We don't claim more than that.

## What this rules out, and what it points to

It rules out one route to confirming or refuting the gravity value: imaginary-time shear data, plus the no-peak rule, plus a background known only above about 10T. It doesn't touch methods that assume a definite shape, or that use real-time or moving-plasma data. A sharper test would need something that isolates low frequencies directly.

## The short proof

**What it assumes.** Einstein gravity in at least four dimensions, written in the frame where the gravity term is standard. A static, flat horizon that looks the same in every direction along it. Matter that focuses light, coupled so that the shear wave h obeys (A h')' + ω² A h = 0. Anti-de Sitter space far away. Here z is light travel time inwards and A is the area density of the horizon directions.

**A falls all the way in.** Focusing means the radius R obeys d²R/dλ² ≤ 0 along an ingoing light ray. It's already shrinking at the boundary, so it keeps shrinking to the horizon. A is a power of R.

**The bound.** Write the ingoing wave F, equal to exp(iωz) at the horizon. For any real phase θ let u = Re(exp(iθ) F). Then

(u² + u'²/ω²)' = −2 (A'/A) u'²/ω² ≥ 0,

and the bracket equals 1 at the horizon. So |F| ≤ 1 at the boundary. The flux A Im(F* F') = ω A_h is the same at every depth, and F stays finite at the boundary, so the divergent local terms don't matter. The dissipative response over frequency is therefore A_h/|F(boundary)|², times 1/(16πG). That is at least A_h/(16πG).

**It's reached at zero frequency.** As ω goes to 0 the regular solution becomes constant, so |F(boundary)| goes to 1.

This is the argument in Section 8 of [G12](../../papers/gravity/gravity-12/) with the dimension left open. It fails if the shear wave gains a mass, if the horizon directions aren't alike, or with higher-derivative terms.

**How it was checked.** One separate agent read the proof and found no error, only missing assumptions, which are now listed. The same agent recomputed the 1.5 Tc caps with its own code, re-read every data point and got the same numbers. The assumptions, the zero-frequency line and this wording were added afterwards, and nobody else has read them. No specialist has checked any of it.

## Run it

`extract.py` reads the points and error bars from the published vector figures into `correlators.csv`. `cap.py` finds the caps in two ways: a linear programme over all shapes, and a one-point bound by direct integration, which can never be lower. `precision.py` asks what better data would buy. They need numpy and scipy, and `extract.py` also needs pymupdf.

**Weak points**
- The published errors are correlated and we don't have the correlations.
- If every 2022 point may move by only one error bar, no spectrum fits once 70% or more of the background is assumed. That may be the correlations, or a problem with the background.
- The entropies for the 2026 data are backed out from that paper's own tables. At 1.5 Tc that gives 4.87, against 5.098 in the 2022 paper.
- Both lattice papers print a free-gluon formula 16 times larger than their own normalised correlator implies. Their fitted scale factors, about 1/16, absorb it. We use the version that matches the correlator.
- "No peak" here means the response over frequency is never lower than at zero frequency. Bumps elsewhere are allowed. Forbidding those too lowers the no-background caps by about 0.02 or less.
- The 0.21 and 0.14 depend on the plasma we invented. The referee's other choices gave up to 0.27 where we got 0.21.

## The stopping rule, written before the lattice data were extracted

In Einstein-like gravity models, slow shear always dissipates least relative to its frequency (from [G12](../../papers/gravity/gravity-12/)). Many weakly interacting fluids do the opposite. If hot gluons followed the gravity pattern, published lattice data would cap their viscosity.

We stop if, with a fair range for the high-frequency background, the cap on viscosity over entropy isn't clearly below 0.48. That is the top of the range published by [Altenkort et al.](https://arxiv.org/abs/2211.08230).

**What we had already seen:** that paper's abstract, its entropy value s/T³ = 5.098 and its lower estimate of viscosity from a smoothing method (η/T³ ≥ 0.81). We had also read Meyer's 2007 paper, including its midpoint correlators at 1.24 and 1.65 Tc. We had not extracted the correlator in 2211.08230. A free-gluon estimate gave a cap near 0.53 with no background removed.

**Added before extracting the correlator, after reading the paper's text.** Its peak-free fits already give η/T³ between about 0.77 and 1.10, or 0.15 to 0.22 as a ratio to entropy. The 0.48 comes only from its fit with a peak. So getting below 0.48 by assuming no peak is a weaker achievement than we thought when we set the rule. We now also need the result to say something those fits don't: a cap that holds for every peak-free shape, or a conflict with the gravity value of 1/4π (0.080). None of its perturbative backgrounds fits the shear data well, which is a warning about the background.
