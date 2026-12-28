# Referee report: charged boson stars in arXiv:2209.07978 (Lambda=-1/6, alpha=0.1, mu=eta=1)

Written 27 December 2026. All code is mine (`code/`), written from the paper's equations. No other work was opened.

## Verdicts

| Claim | Verdict | My number | Comment |
|---|---|---|---|
| 1. e=0.45 ends in an endless throat at x=7.348 | CONFIRMED (NUMERICAL) | psi(0) max 1.7403 at Omega=1.6445; x=7.347753; Q_N=163.269; M=51.4257 (M/alpha=514.257); Omega=4.49961 | two relaxation calculations agree to 8 digits |
| 2. e=0.5 and e=1 grow without limit | CONFIRMED (NUMERICAL) | followed to Q_N about 3e5; Q_N/Omega^2 settles at 6.2046 (e=0.5) and about 1.066 (e=1) | infinite size is an extrapolation |
| 3. e=0.4 spiral, plus separate throat family | CONFIRMED (NUMERICAL) | x=3.691391 | a coarse grid falsely joins the two families, see Failures |
| 4. Throat radii | Five of six CONFIRMED; **0.46 is WRONG** | 4.5383, 5.1262, 5.9565, 7.3478, 8.6081, **11.2493** | 11.06 is 1.7% low; 8.60 should be 8.61 |
| 5. x goes to infinity at e^2/alpha=13/6 | CONFIRMED at alpha=0.1 (NUMERICAL + ARGUED, not proved) | followed to x=609, with 13/6-e^2/alpha=1.6e-5 | not general: it fails for alpha of about 0.107 or more |
| 6. Switch between e=0.415 and 0.42 | CONFIRMED (NUMERICAL) | between 0.4186 and 0.4187 | |
| 7. Plotted Q_N off by up to about 9% | CONFIRMED (NUMERICAL) | e=0.25: +9.3% and -8.6% at fixed Omega (about +10% at fixed psi(0)); e=0.4: +7.1% and -4.4% | also about +13% on the e=0 curve; no convention found that explains it |

## Method

- Variables: r, w=sqrt(N), psi, psi', b=(omega-eV)/h, field E=(omega-eV)'/h, k=(ln h)', in proper distance. The lapse h drops out, so a deep throat causes no loss of accuracy in it.
- Fourth-order finite-difference (Hermite-Simpson) relaxation, Newton and pseudo-arclength continuation. No shooting, except for the first weak star and a coarse scan.
- Second calculation: the core alone, from the regular centre to exact AdS2 x S2, with no exterior.
- Checks: 400, 800 and 1600 points agree to about 1e-9 in Omega at psi(0)=0.3; Q_N from Gauss's law equals the integral; dM=alpha Omega dQ_N holds to 3e-4 or better for e=0.25, 0.4 and 0.45 (3e-3 for the coarser e=0.5 run).

## The near-horizon solution

With psi=0 (a constant non-zero psi is not allowed with a non-zero electric field, because Maxwell's equation then has a source):

    alpha E^2 = 1/x^2 - Lambda,   1/L2^2 = 1/x^2 - 2 Lambda
    nu^2 = 1/4 + L2^2 (1 - e^2 E^2 L2^2)

- At any e, every radius solves the near-horizon equations. nu^2 >= 0 is needed for an endless throat without nodes. For e=0.45 this means x >= 6.005 (or tiny x).
- The exact radius is then fixed by the core: psi must have only its faster-decaying mode. That is one condition, so isolated radii.
- At e=0.45 the full solution matches: scalar goes to 0, eE=0.61237840 against 0.61237840 exact, k=0.59317406 against 0.59317406 exact.
- ARGUED: outside the throat the limit is exact extremal RN-AdS, so M=x(1+x^2/9) and Q_N follow from x. The numbers agree.

## Claim 5

nu^2=0 for an infinitely large (planar) throat gives e^2/alpha = 2 mu^2 - Lambda = 13/6. The self-interaction drops out here, because only the mass term matters at psi=0.

The family reaches this in two stages:

1. For e < 0.463930 (e^2/alpha=2.15231) the radius is set by the core, as above. At e=0.463930, x=20.288, this condition meets nu=0.
2. For 0.463930 < e < 0.465475 the throat ends exactly on nu=0, so x has a closed form: s=2[(B-1)-sqrt((B-1)^2-B/6)], x=(s-1/3)^(-1/2), B=e^2/alpha. This gives x -> sqrt(6/(13/6-B)).

| e | end of throat | evidence |
|---|---|---|
| 0.463 | x=16.091 | core alone; full star reached 16.048 and still rising |
| 0.464 | x=20.772 | full star reached 20.43 at N_min=5e-27 |
| 0.465 | x=36.773 | full star reached 33.85 at N_min=4e-27 |
| 0.466 | none | grows past x=325, Q_N=2.9e5 |
| 0.467 | none | grows past x=321, Q_N=2.8e5 |

- In stage 2 the depth follows a half-wave rule, kappa x length = pi minus end phases (kappa^2=-nu^2). My prediction for the length at e=0.465 is 146.738; the full star has 146.736. Four shallower depths agree to 0.001. The predicted length diverges as x -> 36.773.
- Convergence there is very slow, so a shooting run at e=0.464 or 0.465 will report a radius that is too small.
- Above 13/6, nu^2<0 for all x above 0.5, so a nodeless endless throat needs x<0.5 (ARGUED). A coarse scan of cores at e=0.5 and 1 found none.

**Do nearby values fit as well?** With the six claimed radii alone, yes. Free power-law fits give e*=0.4672 (all six) or 0.4665 (last four), and with an offset 0.4639 and 0.4655 fit equally well (rms 0.009 and 0.010). The six radii do not pick out 13/6. The marginal-line calculation does.

**It is not general.** Changing alpha at fixed e^2/alpha (the same as rescaling the self-interaction), the radius goes to infinity at:

| alpha | limit of e^2/alpha |
|---|---|
| 0.10 | 2.16667 (13/6) |
| 0.12 | about 2.1635 |
| 0.15 | about 2.1348 |

So the self-interaction does matter, and alpha=0.1 sits only just on the 13/6 side (the change is near alpha=0.107).

## Claim 7

- Read from the vector figure. Omega against psi(0) agrees with mine to about 2e-4, so the parameters and the solutions match.
- Q_N agrees to 0.2% for small psi(0), then runs high past the peak and low further on.
- The ratio crosses 1, so no constant factor explains it. I tried other powers of N and sigma, omega or Omega in place of omega-eV, M/alpha and M/(alpha Omega): none fits.
- It is present at e=0 too, so it is not a gauge convention. For e=0.45, 0.5 and 1 the plotted end points agree to 0.5%.
- Most likely a numerical error in evaluating Q_N, but I CAN'T TELL which. The paper's conclusions about spirals are not affected.
- Fairness on claim 1: the plotted e=0.45 curve ends at Omega=1.752, psi(0)=1.720, which is already past the maximum on my curve. A straight segment hides the turn.

## Also found

- Throats exist only for e above about 0.3585. Near e=0.3626 that curve itself spirals, so there are several throat radii at one e.

## Failures

- With 800 even grid points, the e=0.4 and 0.415 main families appeared to turn back at psi(0) about 5 and join the throat family. FALSE: the grid could not resolve the core. A graded grid removes it.
- Large steps near the switch jumped between families at e=0.4186 and 0.4187. Small steps fixed it.
- Direct full-star runs stop being reliable below N_min of about 1e-27.

## Not tested

- Stability in time, stars with nodes, other Lambda.
- That no further nodeless families exist: my scan was coarse, and only at e=0.5 and 1.
- No written proof of anything here. No literature search on whether the 13/6 condition or this mechanism is already known.
- The alpha results use the core alone, on one grid.
