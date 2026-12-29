# P55 independent synthetic tests

**NUMERICAL · OpenAI Codex, separate tester.** I used the [forecast](FREEZE.md) at
`245af7413a3327345ec3f0fed646f015711d2f03` and the [G43 stress model](../bound-energy/SOURCE.md).
I had the predictions but did not read the lead's implementations or solutions.
Run `python -B independent_test.py` here with mpmath 1.3.0, assertions enabled.
No random draws, input files or external measurements. The script prints all five
finite-radius samples for each primary test, both extrapolations and both numerical
orders. No failed attempts. All internal checks passed. The comparison between
implementations has a separate 0.2% allowance.

## Exterior

I integrated the news squared and then the two successive wave coefficients
$2k\psi'_k=-(k-1)[Hw]_{k-1}$ for $k=2,3$ by integrating Legendre interpolants
on four equal panels (48 and 96 Gauss points per panel, 55 decimal digits).
I used the full polynomial $\beta$ of this truncated field and expanded $H$
through $x^{12}$. The predictor instead expanded the news flux into cosine
lines. Its integral gives a ramp and sine lines, whose variance includes the
ramp–sine cross terms. Two cubics remove successive powers of $h$ on samples
1–4 and 2–5. Values below are rounded. Both clock assignments agree at the
precision shown.

| Quantity | n = 2 | n = 5 |
|---|---:|---:|
| Mass loss (m) | 0.01336508929314184 | 0.03200383720459909 |
| Change in mean squared mass (m²) | −0.01329126339783033 | −0.03157522014592871 |
| Analytic half variance (m²) | 8.826264059325559e−5 | 1.099382585986128e−4 |
| Corrected counts, first (m²) | 8.826264048379782e−5 | 1.099382583620900e−4 |
| Corrected counts, last (m²) | 8.826264058643604e−5 | 1.099382585838846e−4 |
| Link half variance, first (m²) | 8.826264059722230e−5 | 1.099382586059988e−4 |
| Link half variance, last (m²) | 8.826264059350229e−5 | 1.099382585990721e−4 |
| Linear multiplier, last (m²) | 2.966889058638489e−5 | 8.593825858390892e−5 |
| Mean log rate, last (m²) | −7.060072154e−15 | −1.516940094e−14 |
| Doubled field term in lapse, last (m²) | 3.226376405875667e−4 | 2.059382585860800e−4 |

The maximum primary discrepancy from either predictor was below $3\times10^{-9}$
of target (allowed 0.5%). First vs last agreed within 0.2%, and doubling the
order moved the extrapolations by less than $7\times10^{-41}$ of target
(allowed 0.1%). Both losses passed the $10^{-6}$ relative limit.
The finest **unextrapolated** count estimates were 9.3805826241e−5 and
1.2385960474e−4 m². A finite-radius comparison alone would miss the target.

The last quiet and Schwarzschild curvatures were −1.124999999999815 and
−0.999999999999807 m² ($10^{-6}$ m² allowed). The pure-rate sine changed log
counts by less than $4\times10^{-55}$. The linear multiplier removed
$\Delta\langle Q^2\rangle/2$, averaging log rates gave zero and doubling
only the field contribution to $H$ in the detector added
$\Delta\langle Q^2\rangle/(4\alpha)$, all within 0.5% of the exponential target.

## Acoustic source and ideal clocks

I integrated the moving surface and bulk divergence separately, including
pressure. At detector radius $d>R$ the outgoing Green kernel is
$d\exp[i\Omega(d-\ell)/c]/\ell$ after removing common propagation.
For a shell of radius $r$, changing from polar cosine to $(\ell-d)/r$
cancels the distance factor and makes the imaginary part odd. I integrated
the remaining cosine, the bulk radius and a full clock cycle by Gauss
quadrature (48 and 96 points each, 140 decimal digits). I repeated the cycle
37 times in the counts and swapped the calibrated species.

| Overtone | Charge amplitude (m) | Outer/inner log count change | Log link sine coefficient |
|---|---:|---:|---:|
| 3 | −2.630104701361826e−48 | −3.242555034433865e−95 | 6.575261753404564e−48 |
| 7 | −1.127187708524873e−48 | −5.955713110544783e−96 | 2.817969271312182e−48 |

Both orders passed $10^{-6}$ relative for every nonzero prediction. The
largest relative change on refinement was below $9\times10^{-46}$. Zero
drive and linear-rate log changes stayed below $8\times10^{-141}$
($10^{-105}$ allowed). Without retardation the amplitudes grew by factors
1.50000000576 and 1.50000003321. Omitting pressure gave −0.5 times the
original amplitudes. These reduced detector tests leave nonlinear source
corrections and physical detectability open.
