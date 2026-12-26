# How much horizon entropy can shear measurements reveal?

**Gravity 12 · Version 2, 26 December 2026 · Research draft for review**

[Read the paper](horizon-entropy-from-shear.pdf) · [Single-pulse calculation](pulse.py) · [Frequency calculation](probes.py) · [Supporting proofs and exact checks](../../../explorations/stable-shear)

A black brane is an idealised black hole with a spatially extended horizon. We work per unit transverse area. In these models the entropy density is proportional to the horizon area density. Imagine applying a small shear at the boundary and recording the energy dissipated. How much of the entropy could that tell you?

**The choice of experiment matters.** Two charged branes can agree in mass, charge, chemical potential and every entry on a preselected finite list of early optimised work readings, yet differ in entropy density by 3.0689%. We construct such a pair for each list in the specified window. One sufficiently long prescribed strain ramp separates these same states.

> [!IMPORTANT]
> **What changed in version 2.** Version 1 didn't say how much of this was already in [Mohsenvand's paper](https://arxiv.org/abs/2612.01537). Its Sections XVIII to XXIII already have:
> - horizons with different areas that finite shear readings can't tell apart, with gaps of about 59% and 65% (and as large as you like if the theory may vary)
> - one fixed theory, with two neutral scalars, that contains such examples
> - two-sided area estimates from finite readings, including the two-reading estimate in our Section 10
> - frequency readings that leave the area uncertain, even at a known temperature
> - the remark that a thermometer would settle it
>
> The finite-pulse examples there have no charge, and it shows that every one with a varying scalar field is unstable. It then asks what happens in a charged theory with stable states. We take up part of that, along with the single fixed pulse, the frequency results and the sampling limits. No theorem, proof or number has changed. [Version 1](horizon-entropy-from-shear-v1.pdf) is kept for the record.

**Temperature settles the question.** In these models the entropy follows from the temperature and the quantities we assume are known. The ambiguity is only there because temperature is left out.

## The measurement to try

Use a cosine **rate** on an interval of length $2d$, zero outside. This is a ramp in strain with net change one before multiplying by a small amplitude. Subtract reversible work, then divide the dissipated work per unit area by squared amplitude and by the integral of squared rate. Multiply by $16\pi G_4$ to obtain the normalised reading. Section 8 explains the required stress convention.

For the two model states with $d=600$ and $q_h\le 1.002$, the following are analytic bounds. The margin is deliberately shown at higher precision than the assumed measurement error.

| Quantity in model units | Branch I | Branch II |
|---|---:|---:|
| True area density | 1 | 40000/38809 |
| Normalised work before error | at most 1.010461 | at least 1.030688 |
| Recorded value with absolute error at most 0.010 | at most 1.020461 | at least 1.020688 |

A threshold of **1.02055** separates the two hypotheses. The duration is sufficient, with no claim that it is shortest. The alternatives share the bound on the radial coefficient $q_h$ and have $g=0.12$. These values have no laboratory calibration.

The cosine minimises the leading bias of the normalised work in the long-duration limit on each fixed geometry. This does not minimise raw work at fixed strain. With fixed absolute error on raw work, the normalisation amplifies the error linearly in duration. A longer pulse can eventually make the estimate worse.

## What else the paper establishes

| Sections | Question and result |
|---|---|
| 1–4 | How can different horizons agree? One common analytic two-scalar action can support a pair for each chosen finite list through $s=2.7$. The smooth variant can match a whole early interval. The 3.0689% gap concerns this work experiment. |
| 5–6 | Does spectroscopy remove the ambiguity? Any finite list of nonzero frequencies and derivatives can also be matched, with a possibly much smaller gap. Exact complex data at **any infinite set** of distinct frequencies in the closed upper half-plane fix the profile under radial analyticity. This uniqueness statement is silent about numerical stability. |
| 7–8 | Can a finite experiment be accurate anyway? One real tone, two Laplace values or one finite cosine ramp give quantitative intervals with stated geometric information. The all-frequency minimum and the upper area bound hold without the cap on $q_h$. |
| 9 | How many optimised work settings help? At fixed small timing error two well-placed readings eventually match the leading worst-case precision of the full noisy record. With exact data and a common derivative bound of order $r\ge3$, the exponential rate improves through $r+1$ readings. |
| 10 | A worked example, a stronger analyticity prior and what remains open. |

The action may depend on the work and spectral list. It is shared *within* each pair. We do not establish that a preassigned microscopic theory has the same ambiguity. Temperatures differ. The certificates test local thermodynamics and linear growing modes under the stated source and gauge conditions. They do not decide nonlinear stability, dominance of a thermal phase or the existence of a quantum dual. The pulse bounds use the massless shear equation and monotone area profile independently of the mode argument.

## Run the checks

From the repository root, use Python 3.10 or later with NumPy, SciPy, SymPy and ReportLab. Leave assertions enabled.

```sh
python explorations/stable-shear/verify.py
python explorations/stable-shear/recheck.py
python explorations/stable-shear/jrr/check.py
cd papers/gravity/gravity-12
python probes.py
python pulse.py
python figure.py
pdflatex -halt-on-error -jobname=horizon-entropy-from-shear manuscript.tex
pdflatex -halt-on-error -jobname=horizon-entropy-from-shear manuscript.tex
```

A standard TeX Live installation with Latin Modern, microtype, titlesec and the packages in [manuscript.tex](manuscript.tex) suffices. Figure 1 shows the two input splines. Smoothing and the exact finite-data transfer are mathematical arguments. The scripts do not construct the final analytic action for an arbitrary input list.

The interval functions also work without the numerical packages. For example, in this directory, use the following synthetic reading.

```python
from pulse import ramp_interval
print(ramp_interval(d=600, E=1.005, C0=14.955531, g=0.12, Kq=1.002, error=0.010))
```

The code reports floating-point endpoints. The separation test itself uses exact fractions. See [pulse.tex](pulse.tex) for the proof and units, [limits.tex](limits.tex) for the two-frequency interval and [timing.tex](timing.tex) for the timing protocol. Timing and raw work have different error models.

## Review and prior work

- The [earlier review record](../../../explorations/stable-shear/REVIEW.md) documents the independent 56 sign checks, tensor identities, deliberately wrong signs and the mode-domain caveats. The two exact methods use Bernstein coefficients and real-root isolation.
- Separate AI readers checked the spectral variation, continuation, endpoint expansion, local shooting and timing arguments. A reader given only the finite-pulse question independently derived the spectral comparison and leading fixed-shape optimum. Another checked the proof allowing the shape to vary with duration. A further read checked the final cosine constant and error threshold.
- [probes.py](probes.py) compares the canonical wave with the radial admittance, checks a solvable example and tests charged profiles. [pulse.py](pulse.py) checks spectral weights, their second moments, the rational decision threshold and the Reissner–Nordström response. It compares quadrature along real frequencies against a separate imaginary-frequency calculation at two cutoffs. These are cross-checks of parts of the paper. No specialist has reviewed it.
- We searched arXiv, the web and indexed GitHub pages on 26 December 2026 for finite-time shear reconstruction, transport bounds at nonzero frequency, horizon area from work, Weyl asymptotics, truncated spectral problems and minimax extrapolation. We found no earlier example combining the common analytic action, stability tests, matched work and spectral data and a controlled opposite bound from a prescribed finite cosine ramp. This is a targeted search. The ingredients have substantial precedents.
- [Mohsenvand, sections XVIII and XX and Appendix E](https://arxiv.org/html/2612.01537v2) gives the optimised work identity, a one-sided area comparison, the two-exponential pulse interpretation and truncation. Sections XXII and XXIII give the finite-record examples and intervals listed at the top of this page. The new claims to examine most closely are the **opposite** bound with $q_h$ controlled, the strict real-frequency minimum, its use for a compact cosine ramp and the leading infimum for normalised work. [Iqbal and Liu](https://arxiv.org/abs/0809.3808) give the horizon transport law. [Yan et al.](https://arxiv.org/abs/2004.12112) and [Fan and Yang](https://arxiv.org/abs/2511.12886) study metric reconstruction. See the paper for the differences in hypotheses and data.

The most consequential open check is to test the bounds in a fixed model with an independently established microscopic interpretation. A violation of the lower dissipation inequality would require revisiting the shear equation, source calibration or geometric assumptions. We have no observed violation.
