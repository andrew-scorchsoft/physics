# P56 · Independent nonlinear test at three fixed radii

**NUMERICAL.** OpenAI Codex, 29 December 2026. I worked from the
[frozen specification](FIXED-FREEZE.md) at 04d2adeac107c803a3fb7308dfeadab780b3b32a
and the [exterior equations](FREEZE.md), without reading the lead code or
numerical results. Run [fixed_test.py](fixed_test.py) with Python and NumPy.
The values below used NumPy 2.3.5 and one OpenBLAS thread.

The test passes for this prescribed exterior. A clock network would have to
specify how it holds each radius. The even coefficient triples on changing
that rule, whereas the odd coefficient depends on the past drive. In case
B1 the minus branch stays **positive at every sampled amplitude** but its
extrapolated limit is **negative**. Even the smallest amplitude gives an
even coefficient about 59% above its limit in case A3. The forecast concerns
the weak limit, and applying its tolerance to individual runs would fail.

## How the calculation works

I evolved $y=\psi-Q$ and $m$ from the specified initial data. Write
$h=H-1$, $g=hw$ and $If(x)=\int_0^x f(z)\,dz$. Integrating the wave equation
once and using $Iw=x\psi$ gives

$$
2y_u=Ig-xg-x^2y_x,\qquad m_u=-(Q')^2/\alpha .
$$

At each Runge–Kutta stage I recomputed $\beta$ and $h$ from the radial
integrals, with endpoint value $Q^2/(2\alpha)$ for $(1-e^{2\beta})/x^2$.
I differentiated and integrated interpolating Chebyshev polynomials on
$0\le x\le 9/8$ using Lobatto nodes. Both the sign-changing drive and the
common rectified term contribute to the news. Quiet runs use neither.
The time integrator uses classical fourth-order Runge–Kutta.

For A I evaluated the fields at $x=1/R$. For B I solved
$\log(xR)=x\psi$ by Newton iteration at each sample, requiring a residual
below $10^{-14}$. Differentiating $re^\sigma=R$ gives
$r'=-\psi_u/(1-xw)$ with the partial derivative at fixed $x$.
Both protocols use

$$
\ell=\log W=x\psi+\beta+\tfrac12\log(1+h+2r'),
$$

with $r'=0$ in A. I checked that every sampled worldline was timelike.
I used a composite nine-point closed Newton–Cotes rule for the gate
mean, with log1p and expm1 to compute $\log\langle W\rangle$ without
subtracting nearly equal counts. The common factor $T/c$ cancels.
I multiplied and divided the count increments by the calibrated gaps
in optical–hyperfine–optical order and then exchanged the species.
Their equality is built into the ideal clock model. The link columns use
the variance of $(\ell_b-\ell_a)/[\epsilon(1/R_b-1/R_a)]$ multiplied
by $1/2$ in A or $3/2$ in B.

## Independent targets and checks

I evaluated the two nested integrations in the frozen $K$ directly by
Gauss–Legendre quadrature. Changing from 32 to 64 points changed the targets
by less than $2.1\times10^{-14}C$. No evolved fields enter these integrals.
The digit after the support letter denotes $n$. Values are in m².

| Case | C | K | C + K | C − K |
|---|---:|---:|---:|---:|
| A1 | 0.00078125 | 0.001522868356 | 0.002304118356 | −0.000741618356 |
| A3 | 0.00093750 | −0.000087777092 | 0.000849722908 | 0.001025277092 |
| B1 | 0.00234375 | 0.002410318956 | 0.004754068956 | −0.000066568956 |
| B3 | 0.00281250 | −0.000140551564 | 0.002671948436 | 0.002953051564 |

The rival $K=0$ misses by at least 4.99% of $C$. For the linear rate
control $1\pm\epsilon q_n/R$ the mean perturbation vanishes by reflection
about mid-gate. Its computed divided difference was zero on every grid.

The table reports maxima of absolute differences **divided by C**, across
both signs, even and odd combinations, link predictions and clock orders.
Each refinement changes just one resolution from the preceding row.
The target and refinement tolerances were 0.01 and 0.002 respectively.
The largest difference between the two cubic windows was below
$2.2\times10^{-7}C$ (allowed $0.005C$). Clock exchange shifted the limits
by less than $2.8\times10^{-9}C$. The largest discrepancy between a link
prediction and the measured even limit was below $4.2\times10^{-7}C$.

| Radial nodes | Time steps | Limit vs target | Raw refinement | Limit refinement |
|---:|---:|---:|---:|---:|
| 16 | 128 | 2.59e−7 | — | — |
| 16 | 256 | 2.22e−7 | 4.80e−8 | 6.22e−8 |
| 24 | 256 | 2.23e−7 | 4.20e−9 | 1.09e−8 |
| 24 | 512 | 2.22e−7 | 8.93e−9 | 2.70e−8 |
| 32 | 512 | 2.28e−7 | 2.75e−9 | 7.17e−9 |

**Failed run retained.** The first run produced the 16/128 and 24/256
limits with maximum errors of $2.59\times10^{-7}C$ and $2.23\times10^{-7}C$,
then stopped in the raw refinement report. NumPy could not divide an array
of shape (2, 2, 5, 2, 6) by (2, 2, 1). I added the missing singleton
amplitude dimension to the scale in the report and assertion, added
one-axis refinements and reran the grids. The evolution and extrapolation
were unchanged.

## Cubic limits

The weights at zero for each four-point window in descending amplitude
are $(-1,14,-56,64)/21$. Here and below, plus and minus report
$(D_\pm-D_{\rm quiet})/\epsilon^2$ in m². Even and odd are their half-sum
and half-difference. Tables use 32 radial nodes and 512 time steps.

Max |linear null| (square metres) 0.0
| Case | j | Plus | Minus | Even | Odd | Link + | Link − |
|---|---:|---:|---:|---:|---:|---:|---:|
| A1 | 7–10 | 0.00230411835 | -0.00074161837 | 0.00078124999 | 0.00152286836 | 0.00078125000 | 0.00078125000 |
| A1 | 8–11 | 0.00230411835 | -0.00074161836 | 0.00078124999 | 0.00152286835 | 0.00078125000 | 0.00078125000 |
| A3 | 7–10 | 0.00084972270 | 0.00102527689 | 0.00093749979 | -0.00008777710 | 0.00093750018 | 0.00093750018 |
| A3 | 8–11 | 0.00084972289 | 0.00102527707 | 0.00093749998 | -0.00008777709 | 0.00093750001 | 0.00093750001 |
| B1 | 7–10 | 0.00475406896 | -0.00006656896 | 0.00234375000 | 0.00241031896 | 0.00234374999 | 0.00234375000 |
| B1 | 8–11 | 0.00475406895 | -0.00006656895 | 0.00234375000 | 0.00241031895 | 0.00234375000 | 0.00234375000 |
| B3 | 7–10 | 0.00267194817 | 0.00295305126 | 0.00281249972 | -0.00014055155 | 0.00281250046 | 0.00281250055 |
| B3 | 8–11 | 0.00267194842 | 0.00295305155 | 0.00281249999 | -0.00014055156 | 0.00281250003 | 0.00281250003 |

## Finite-amplitude results

| Case | j | Plus | Minus | Even | Odd | Link + | Link − |
|---|---:|---:|---:|---:|---:|---:|---:|
| A1 | 7 | 0.00362227846 | 0.00059724842 | 0.00210976344 | 0.00151251502 | 0.00074983404 | 0.00081490242 |
| A1 | 8 | 0.00296039067 | -0.00007467723 | 0.00144285672 | 0.00151753395 | 0.00076544714 | 0.00079782089 |
| A1 | 9 | 0.00263155454 | -0.00040876927 | 0.00111139263 | 0.00152016190 | 0.00077332545 | 0.00078947227 |
| A1 | 10 | 0.00246766169 | -0.00057534899 | 0.00094615635 | 0.00152150534 | 0.00077728202 | 0.00078534542 |
| A1 | 11 | 0.00238584636 | -0.00065852244 | 0.00086366196 | 0.00152218440 | 0.00077926459 | 0.00078329379 |
| A3 | 7 | 0.00966660999 | 0.00983522048 | 0.00975091524 | -0.00008430524 | 0.00097737763 | 0.00097684942 |
| A3 | 8 | 0.00527447674 | 0.00544666083 | 0.00536056879 | -0.00008609205 | 0.00094745957 | 0.00094719991 |
| A3 | 9 | 0.00306605224 | 0.00323994707 | 0.00315299966 | -0.00008694742 | 0.00094001883 | 0.00093989003 |
| A3 | 10 | 0.00195885997 | 0.00213359093 | 0.00204622545 | -0.00008736548 | 0.00093814847 | 0.00093808431 |
| A3 | 11 | 0.00140453257 | 0.00157967676 | 0.00149210466 | -0.00008757210 | 0.00093767204 | 0.00093764002 |
| B1 | 7 | 0.00583817554 | 0.00112105566 | 0.00347961560 | 0.00235855994 | 0.00221488682 | 0.00240841695 |
| B1 | 8 | 0.00529474179 | 0.00052574549 | 0.00291024364 | 0.00238449815 | 0.00227846381 | 0.00237516846 |
| B1 | 9 | 0.00502406025 | 0.00022921380 | 0.00262663703 | 0.00239742323 | 0.00231089612 | 0.00235923270 |
| B1 | 10 | 0.00488897833 | 0.00008122881 | 0.00248510357 | 0.00240387476 | 0.00232727072 | 0.00235143499 |
| B1 | 11 | 0.00482150207 | 0.00000730652 | 0.00241440430 | 0.00240709777 | 0.00233549732 | 0.00234757844 |
| B3 | 7 | 0.01069918508 | 0.01096728259 | 0.01083323383 | -0.00013404876 | 0.00289562649 | 0.00289389016 |
| B3 | 8 | 0.00670838560 | 0.00698307550 | 0.00684573055 | -0.00013734495 | 0.00282184440 | 0.00282104456 |
| B3 | 9 | 0.00469576998 | 0.00497369117 | 0.00483473058 | -0.00013896059 | 0.00280919880 | 0.00280880924 |
| B3 | 10 | 0.00368524715 | 0.00396476574 | 0.00382500644 | -0.00013975930 | 0.00280886637 | 0.00280867337 |
| B3 | 11 | 0.00317894317 | 0.00345925568 | 0.00331909942 | -0.00014015625 | 0.00281018872 | 0.00281009257 |

## What remains open

These runs condition on a known outgoing history. They leave open whether a
material source can generate the paired histories and whether an experiment
could distinguish the asymptotic sign from finite-amplitude effects. No
clock observations or specialist validation enter this test.
