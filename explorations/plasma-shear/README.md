# Do hot gluons lose energy the way a black hole does?

**Status: stopped by its own rule on 26 December 2026. Idea T19-108. The answer is that today's data can't tell.**

## What we found

1. **The pattern is real in the gravity models.** Slow shear dissipates least, relative to frequency, in a wide class of them and in any number of dimensions. The short proof is below.
2. **It doesn't cap the viscosity usefully.** The table shows the largest viscosity over entropy that still fits the data with no peak. With a fair range for the background, the newest data allow 0.44 to 0.57. That isn't clearly below 0.48, so we stop.
3. **More precise data of this kind wouldn't get to the interesting question.** The gravity value is 1/4π, about 0.080. We invented a plasma that follows the gravity pattern exactly, with data good to 0.01% and the background known to 2% above 10T. The cap still came out at 0.21, more than twice the true value.
4. **The data don't need a peak and don't rule one out.** Both kinds of plasma still fit.

| Data | Temperature | No background removed | Background at least 80% of theory above 10T | Same, 90% | Same, 100% |
| --- | --- | ---: | ---: | ---: | ---: |
| [2211.08230](https://arxiv.org/abs/2211.08230) | 1.5 Tc | 0.50 | 0.38 | 0.36 | 0.33 |
| [2601.14967](https://arxiv.org/abs/2601.14967) | 1.125 Tc | 0.73 | 0.57 | 0.54 | 0.51 |
| | 1.27 Tc | 0.63 | 0.49 | 0.47 | 0.44 |
| | 1.5 Tc | 0.64 | 0.50 | 0.47 | 0.44 |
| | 1.9 Tc | 0.61 | 0.50 | 0.48 | 0.46 |
| | 2.25 Tc | 0.60 | 0.49 | 0.47 | 0.44 |

NUMERICAL. Every point is allowed to move by two of its published error bars. "Theory" is the leading-order formula for free gluons. Assuming it holds down to about 6.7T lowers the caps to between 0.20 and 0.38, but that trusts perturbation theory where the lattice papers say it fits badly.

**Why 80% to 100%?** The next-order correction lowers the free formula by roughly 4% to 9%. The 2026 fits, which let the background bend, put it near 82% at 10T and 105% at 20T for 1.5 Tc.

## Why it was worth trying, and what's already known

- [Kajantie, Krššák and Vuorinen (2013)](https://arxiv.org/abs/1302.1432) already compared a gravity model of hot gluons with lattice data and perturbation theory. Comparing the two isn't our idea.
- [Meyer (2007)](https://arxiv.org/abs/0704.1801) already got viscosity over entropy below 1.0 from positivity and an assumed peak width.
- The peak-free fits in 2211.08230 give 0.15 to 0.22. Ours is an upper limit over every peak-free shape, so it's looser by design.
- [Casalderrey-Solana, Grozdanov and Starinets (2018)](https://arxiv.org/abs/1806.10997) saw a peak appear in a related plasma as the coupling gets weaker. So the no-peak pattern belongs to the simplest gravity models, not to every plasma with a gravity description.
- We found no earlier example of this particular cap in five web searches on 26 December 2026. We don't claim more than that.

## What this rules out, and what it points to

It rules out using imaginary-time shear data by themselves, with positivity, no peak and a floor on the background, to confirm or refute the gravity value. It doesn't touch methods that assume a definite shape, or that use real-time or moving-plasma data. A sharper test would need something that isolates low frequencies directly.

## The short proof

Take a static, flat horizon in gravity with two derivatives, where a shear wave h obeys (A h')' + ω² A h = 0. Here z is light travel time inwards and A is the horizon-direction area density. If light rays are focused by the matter and space is anti-de Sitter far away, A falls all the way in to its horizon value A_h.

Write the ingoing wave F, equal to exp(iωz) at the horizon. For any real phase θ let u = Re(exp(iθ) F). Then

(u² + u'²/ω²)' = −2 (A'/A) u'²/ω² ≥ 0,

and the bracket equals 1 at the horizon. So |F| ≤ 1 at the boundary. The conserved flux A Im(F* F') = ω A_h then makes the dissipative response over frequency equal to A_h/|F(boundary)|², which is at least A_h. That is its value at zero frequency. The number of dimensions only changes how A grows near the boundary. This is the argument in Section 8 of [G12](../../papers/gravity/gravity-12/) with the dimension left open.

It fails if the shear wave gains a mass, or if the theory has higher-derivative terms.

## Run it

`extract.py` reads the points and error bars from the published vector figures into `correlators.csv`. `cap.py` finds the caps in two ways: a linear programme over all shapes, and a one-point bound by direct integration, which can never be lower. `precision.py` asks what better data would buy. They need numpy and scipy, and `extract.py` also needs pymupdf.

**Weak points.** The published error bars are correlated and we don't have the correlations. Entropies for the 2026 data are backed out from that paper's own tables. Reading points from figures is good to about 0.001.

## The stopping rule, written before the lattice data were extracted

In Einstein-like gravity models, slow shear always dissipates least relative to its frequency (from [G12](../../papers/gravity/gravity-12/)). Many weakly interacting fluids do the opposite. If hot gluons followed the gravity pattern, published lattice data would cap their viscosity.

We stop if, with a fair range for the high-frequency background, the cap on viscosity over entropy isn't clearly below 0.48. That is the top of the range published by [Altenkort et al.](https://arxiv.org/abs/2211.08230).

**What we had already seen:** that paper's abstract, its entropy value s/T³ = 5.098 and its lower estimate of viscosity from a smoothing method (η/T³ ≥ 0.81). We had also read Meyer's 2007 paper, including its midpoint correlators at 1.24 and 1.65 Tc. We had not extracted the correlator in 2211.08230. A free-gluon estimate gave a cap near 0.53 with no background removed.

**Added before extracting the correlator, after reading the paper's text.** Its peak-free fits already give η/T³ between about 0.77 and 1.10, or 0.15 to 0.22 as a ratio to entropy. The 0.48 comes only from its fit with a peak. So getting below 0.48 by assuming no peak is a weaker achievement than we thought when we set the rule. We now also need the result to say something those fits don't: a cap that holds for every peak-free shape, or a conflict with the gravity value of 1/4π (0.080). None of its perturbative backgrounds fits the shear data well, which is a warning about the background.
