# What the calculations actually tested

29 December 2026. All numerical cases below are synthetic. The [solar and galaxy comparisons](BUDGET.md) are separate retrospective benchmarks. No fit, random sample, telescope or laboratory data enter the line forecasts.

## Two freezes and the timing of publication

The [first protocol](FREEZE.md) was committed locally as 2ac9f99a before either numerical solver ran. The initial claim and this protocol reached GitHub later, after permission to publish arrived and the GitHub connection was used for writing. The [remote copy](https://github.com/andrew-scorchsoft/physics/commit/6024475e920efef2f7eb4ba88ff1e8874002bf8d) has identical contents. This was a local advance specification, **not** a public preregistration. The GitHub commits have different IDs from the original local commits.

For the [second protocol](SECOND.md) we froze different parameters, another discrete line and a separate core shift [on GitHub](https://github.com/andrew-scorchsoft/physics/commit/aa6da19c40e478c82cd782643e4489caeccb0333) before evaluating them. The tester verified the posted file. No outcome changed the rules. The lead implemented numerical shooting. A separate OpenAI Codex agent used exact exterior functions, higher precision and a different normalisation. Neither is a human reviewer.

## Controls, including a false shortcut

Zero coupling, the absence of a negative free eigenvalue at zero well, off-resonance attenuation, the normalised temporal integral at unity and its first zero passed. The two solvers also verified the change in sign of the exterior squared momentum. Independent time integration met the $10^{-10}$ normalised-amplitude tolerance. In an adiabatic scaling $q(t)=Q(t/T)$ with $Q'$ integrable, the integral of $\dot q$ at any fixed positive frequency tends to zero by Fourier decay. A short finite drive need not be band limited.

**Qualification to the first freeze.** The scripts checked the momentum classification, not a physical threshold flux. The words “zero flux limit” apply for fixed asymptotic outgoing coefficient as $k\downarrow0$ where current is $k|A|^2$. As an unconditional inference for a fixed source in this attractive Coulomb tail it fails. At threshold $u''+2b u/r=0$, and $u=\sqrt r\,H^{(1)}_1(\sqrt{8br})$ has $\operatorname{Im}(\bar u u')=1/\pi$ by the Bessel Wronskian. This outgoing solution is not a square-integrable population. [The current check](window.py) retains the counterexample. We report the original energy forecasts and kinematic controls separately from that failed generalisation.

## First line at eight cycles

In paper units $\dot q(0)=v_0$ and $q=v_0\sin(\Omega t)/\Omega$ at leading order. At an integer number of cycles the bare displacement vanishes. The [finite-time formula](WINDOW.md) gives $E_1/E_0=\alpha Y+o(\alpha)$ for fixed parameters and observation time. This is the first nonzero coefficient, with $w=4\pi C\alpha$. It is not a measured efficiency or a claim that the excitation stays in that field coordinate.

| $s$ | $C$ | Detuning in cycles | $Y$ | $Y/Y_{\rm pt}$ | $D$ observed / forecast |
|---:|---:|---:|---:|---:|---:|
| .03 | .000003 | 0 | 7.95140e−26 | .9999947343 | .17784297 / .17784321 |
| .05 | .000010 | +.5 | 1.15359e−22 | .9999798514 | .18083668 / .18083765 |
| .08 | .000020 | −.5 | 1.65594e−20 | .9999673606 | .18813488 / .18813659 |
| .05 | .000010 | +1 | 7.46131e−44 | — | normalised lifted zero 1.74923e−22 |

All four energy forecasts passed. The largest relative deficit error was $9.12\times10^{-6}$. All three non-null $\kappa$ lay above 0.999999 and below one. The normalised lifted zero was positive and below $10^{-18}$. Matching the finite source uses a known effect. The near-origin wave correction in [Eides, Grotch & Shelyuto, (349)–(350)](https://arxiv.org/pdf/hep-ph/0002158#page=184) is minus the inverse Bohr length times mean distance to the charge distribution. The unit ball gives $3/4+r^2/2-r^4/20$ inside and $6/5$ at the edge by angular integration. Applying the moving-boundary trace to this expansion gives the forecast. The near-null residual is much smaller than ordinary uncertainties in modelling a real body.

## Public second-line test

Keep the material mode fixed. Let $n=2$ denote the first excited **radial field** line. In the point problem $|\psi_n(0)|^2=b^3/(\pi n^3)$. The first-order core energy shift is
$8b^4 n^{-3}\int_0^1 [r-r^2(3-r^2)/2]dr=4b^4/(5n^3)$ in squared frequency. This gives the $0.8$ target. At the temporal zero the first nonzero amplitude has an additional factor from binding detuning proportional to $1/n^2$.

| $s$ | $C$ | Detuning | $Y_2/Y_1$ | Forecast | $Q_2$ against .8 |
|---:|---:|---:|---:|---:|---:|
| .08 | .00020 | 0 | .12499999973 | 1/8 | .799987166 |
| .10 | .00030 | +.5 | .12499998290 | 1/8 | .799966041 |
| .07 | .00012 | +1 | .00781249994 | 1/128 | .799992538 |

**Passed.** Maximum relative errors were $1.37\times10^{-7}$ in the energy ratio and $4.25\times10^{-5}$ in the shift against a 1% tolerance. The radial node lay near $br=2$. The matching solution independently uses positivity of the second derivative of the exterior Tricomi function and its signs to count exactly one exterior zero. There is no core zero. These tests address line projections at one time. They do not test the high-mass theorem.

## Solver checks and failures kept

* [Matching](match.py) and [its second line](second.py) use a regular core series, the decaying exterior Tricomi function and the derivative of the boundary log slope for the exterior norm. At 40 and 60 decimal places relative changes were below $4\times10^{-29}$ in the first deficit, below $4\times10^{-36}$ in the lifted zero and below $4\times10^{-31}$ for both second tests.
* [Ground shooting](radial.py) and [one-node shooting](shooting.py) integrate factored radial equations and the volume norm. Ground settings refine $br=32$ to 45 and relative tolerance $2\times10^{-11}$ to $3\times10^{-13}$. The second test uses 48 to 68 and $2\times10^{-10}$ to $5\times10^{-13}$. The first double-precision run evaluated the sine near $\pi$ before removing the integer cycle. The resulting normalised zero was $1.74925467\times10^{-22}$, a relative discrepancy of $1.41\times10^{-5}$, within 0.5%. The original second ratio at +1 was .00781249954958, also within tolerance. Removing the integer first fixes this cancellation. It does not change a pass decision.
* The [cross-check](compare.py) now finds relative differences below $3.1\times10^{-8}$ in the first deficit, $2\times10^{-13}$ in $Y$ and the lifted zero, and $2\times10^{-12}$ in both refined second quantities. All $\kappa$ differences are below $10^{-8}$ absolute. There is no interval arithmetic guarantee.
* [Material checks](elastic_checks.py) independently differentiate a moving volume, with maximum absolute discrepancy $1.13\times10^{-10}$ in units of $3M/R$. A first list-times-float error in the harness was fixed by array conversion. Zero coupling, the energy ledger, the transfer inequalities and the commensurate two-coordinate example passed. The latter transfers 0.9999999999999996 numerically.

## Retrospective check of the coupled high band

[The finite box calculation](spectral.py) sets $C=.003,s=.2,w=.005,W=1$ to resolve levels numerically. It integrates a difference of resolvents along two vertical lines. A direct dense diagonalisation at mass 48 agreed to $2\times10^{-10}$ relative or better. Ratios below divide by the analytic limits $5.93366007\times10^{-5}$ and $9.32251821\times10^{-6}$ respectively, using box radius 16, spacing $1/(2m)$.

| Mass | $m^3p$ / limit | $m^7p_h$ / limit |
|---:|---:|---:|
| 128 | 2.08725 | 2.09276 |
| 512 | 1.29969 | 1.30197 |
| 2048 | 1.07227 | 1.07292 |
| 8192 | 1.01974 | 1.01990 |

Across the four masses doubling mesh density changed ratios by at most .00045, doubling radius by .0135 and halving log-quadrature step with extended lower limit by less than $10^{-9}$ at displayed precision. No pole within $10^{-10}$ of the finite-box upper cut was found. A box loses levels accumulating at threshold. These checks give numerical sensitivity, with no bound on the missing tail or proof of the limiting coefficients. The exact supremum uses the [spectral argument](persistent.pdf#page=5).
