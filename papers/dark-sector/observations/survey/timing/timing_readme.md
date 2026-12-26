# Galactic scalar pressure and pulsar timing

Run `python timing_test.py > timing_results.csv` (standard library, Python 3).
An optional upstream check is `python timing_test.py --verify-upstream`. It needs
network access to raw.githubusercontent.com. The compact CSV contains only
the three numeric columns named in the header, retains the original decimal
text, and follows the order of INCLUDE statements in J1909-3744_all.tim.
The manifest stores the seven Git blob SHA-1s. Commit
`e2806fcb2c238ec38dd80784dfcb1e6c82f54728` identifies the [Indian Pulsar
Timing Array DR2 release](https://github.com/inpta/InPTA.DR2/tree/e2806fcb2c238ec38dd80784dfcb1e6c82f54728/J1909-3744).
SHA-256 of j1909_timing.csv: 31e38066cff57b4fcefb1ec7549227efc97e0379be5ffe2730ea55c3a1effc07.

The bound is an envelope under a specified independent-white-error covariance,
using reported sub-band uncertainties and fixed endpoint densities. It is
neither an empirical posterior nor an assertion about an entire PTA. Using
the separate sub-band uncertainties optimistically treats nearly
simultaneous channels as independent. Finite integration or fitting out
timing/noise terms is not credited with improving that result. The
frequency and amplitude calculation is the weak-field fast scalar mode
of [Khmelnitsky and Rubakov](https://doi.org/10.1088/1475-7516/2014/02/019).
Pressure line frequency equals twice the particle oscillation frequency.
At low mass the issue is timing-polynomial degeneracy; the S/N envelope
must not be interpreted as evidence for sensitivity to an actual signal.

For the published likelihood searches see [Smarra et al., 2023, Results and
Fig. 1](https://arxiv.org/pdf/2306.16228) and [Hu et al., 2026, Figs. 2 and 4
and Appendix B](https://arxiv.org/html/2605.02172v1). The CSV fraction
column gives two rounded mass bands quoted in the former; the latter's
limits allow the full reference local density. The blank cells indicate
that no quoted band value was assigned. No gravitational-wave
free-spectrum likelihood is used.
