# When can one strain ramp distinguish the two input splines?

**NUMERICAL.** These are the two piecewise polynomial inputs to [Gravity 12](../../papers/gravity/gravity-12/), before smoothing and analytic transfer. Treat their identities as the only two possibilities. In the units of that paper, take an absolute error at most 0.010 on each normalised work value. A gap strictly above 0.020 separates the possibilities even at opposite error limits.

For half-duration $d$, put $x=\pi t/(2d)$. Use the unit-integral strain rate

$$
j(t)=\frac{\pi}{4d(1+a/3)}(\cos x-a\cos 3x),\qquad |t|\le d,
$$

zero elsewhere. Both choices below are nonnegative since the factor in brackets is $\cos x(1+3a-4a\cos^2 x)$. We chose the third harmonic after an exploratory scan on the same pair. There is no optimality claim.

| $d$ | $a$ | Work I | Work II | Gap | Gap in raw work times $16\pi G_4$ |
|---:|---:|---:|---:|---:|---:|
| 6 | 0 | 1.246246 | 1.259219 | 0.012973 | 0.001334 |
| 10 | 0 | 1.134956 | 1.153916 | 0.018960 | 0.001170 |
| 10.8 | 0 | 1.123124 | 1.142884 | 0.019760 | 0.001129 |
| 10.8 | 0.15 | 1.123478 | 1.143695 | 0.020217 | 0.001071 |
| 12 | 0 | 1.108478 | 1.129283 | 0.020805 | 0.001069 |

At $d=10.8$ the cosine intervals overlap. For $a=0.15$ the threshold 1.1336 lies between the intervals. A plain cosine at $d=12$ also works, with threshold 1.1189. [G12's bound](../../papers/gravity/gravity-12/pulse.tex) at $d=600$ covers a wider class, including the analytic replacements under its stated hypotheses. These calculations give no such guarantee.

**Which error is fixed matters.** For fixed absolute error on raw work, compare the last column. The conversion factor is $\|j\|_2^2=\pi^2(1+a^2)/(16d(1+a/3)^2)$. At $d=10.8$ the added harmonic actually reduces the raw contrast.

## Independent checks

Run [causal.py](causal.py) with assertions enabled. The two solvers share the input data and normalisation.

1. Propagate the retarded wave from the boundary on characteristics, using only the potential through optical depth $d$. For $m(\omega)=i\omega+\int_0^\infty r(t)e^{i\omega t}dt$ in the upper half-plane, the cosine transform of the power spectrum is the normalised rate autocorrelation $C(t)$. G12 gives $R=\omega\,\mathrm{Im}\,m$, hence $\mathcal E=\|j'\|_2^2/\|j\|_2^2-\int_0^{2d}r(t)C'(t)dt$. The script uses the characteristic problem for the kernel in [Avdonin, Mikhaylov and Rybkin, section 2](https://doi.org/10.1007/s00220-007-0315-2). It halves the spacing twice and extrapolates the leading quadratic error.
2. Shoot the ingoing wave from the horizon. Integrate its real-frequency dissipation against the Fourier power of each rate, with analytic leading high-frequency terms. Double the cutoff from 8 to 16 and change the quadrature order from 20 to 32.

All five pairs of normalised work values agreed between methods to within $10^{-7}$. The two calculations put the crossings of 0.020 in the bracket $10\le d\le12$ at approximately 11.05850 and 10.56279 respectively. Neither a crossing in a bracket nor numerical convergence proves a globally shortest duration. No interval arithmetic was used. [Mohsenvand](https://arxiv.org/html/2612.01537v2) already studies the optimised work problem and prescribed pulses. The figures here concern these two specific waveforms and input splines.
