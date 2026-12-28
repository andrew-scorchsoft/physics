# Amplitude against horizon size for exactly extremal hovering black holes (n = 8 profile)

Einstein-Maxwell theory in AdS4, action (1/16 pi G) int sqrt(-g)[R + 6 - F^2], L = 1, T = 0, flat boundary, mu(r) = a(1+r^2)^(-4). Conventions agree with arXiv 1412.1830 (its profile I_2) and 1709.07880.

Labels: NUMERICAL = computed here with convergence tests; ARGUED = a derivation or scaling argument, not a proof; KNOWN = published. Nobody else has checked this work.

**Independence.** Everything was written from scratch. I listed the file names in the hover/ folder but opened none of the files, because its report and logs might contain answers. I did not open the parent README or any prediction file.

## Which family this is

At T = 0 an extremal hole can sit at any constant potential, so "extremal" alone gives a two-parameter family. The curve below is the T -> 0 limit of equilibrium: the potential difference between the hole and the Poincare horizon is zero. That is the family in the main text of 1412.1830; its note added in proof says holes with a non-zero difference also exist. With zero difference, a is fixed by R_h.

## Results (NUMERICAL)

| R_h | a | error |
|---|---|---|
| 0.10 | 7.03903 | 0.00002 |
| 0.20 | 7.22058 | 0.00004 |
| 0.40 | 7.93629 | 0.00001 |
| 0.549 | 8.70800 | 0.00001 |
| 0.6215 | 9.13736 | 0.00002 |
| 0.642 | 9.26402 | 0.00002 |
| 0.663 | 9.39596 | 0.00001 |
| 0.7067 | 9.67720 | 0.00002 |
| 0.8621 | 10.73928 | 0.00004 |
| 1.0 | 11.74545 | 0.00003 |
| 1.284 | 13.94660 | 0.00001 |
| 1.442 | 15.22382 | 0.00001 |
| 2 | 19.91245 | 0.00001 |
| 3 | 28.6594 | 0.0004 |

Errors are my estimates from the change between the last grids. They are not rigorous bounds.

**Small holes (NUMERICAL).**

| R_h | 0.0078 | 0.0105 | 0.014 | 0.0205 | 0.025 | 0.03 | 0.05 |
|---|---|---|---|---|---|---|---|
| a (N = 20) | 6.98855 | 6.98841 | 6.98838 | 6.98875 | 6.98934 | 6.99031 | 6.99753 |

N = 24 at 0.0105, 0.03 and 0.05 gives 6.98839, 6.99030 and 6.99753. Errors are about 0.00003.

- As R_h -> 0, a -> 6.9894(1). Two calculations agree: extrapolating the holes gives 6.98947. The background with no hole, using the condition that the minimum of sqrt(-g_tt) - A_t on the axis is zero, gives 6.98943. Published value: 6.99 (KNOWN, 1412.1830 Table 1).
- The fit is a = 6.9895 - 0.169 R_h + 6.5 R_h^2 + ..., so a dips. **The smallest a is 6.9884(1), at R_h about 0.013**, 0.0011 below the zero-size limit.
- So a(R_h) is not strictly monotonic. It falls for R_h below about 0.013 and rises at every larger value computed, up to 3.55. In the window 6.9884 < a < 6.9894 there are two holes for one a. 1412.1830 describes the onset as second order with the size starting from zero; its plots could not have shown a dip of 0.016 per cent. If the dip is right, the onset is a very weak jump. This rests mainly on one discretisation (three grids at one point, two at the others) and needs an independent check before anyone relies on it.
- No largest a was found.

**Large holes.** ARGUED: for a slowly varying mu, each patch looks like a planar extremal hole with charge density mu^2/sqrt(3). The flux through the hole equals the boundary charge, so sqrt(3) R_h^2 = a^2/(28 sqrt(3)), which gives a^2 = 84 R_h^2 and **a -> sqrt(84) R_h = 9.165 R_h**. Gradient terms should correct a^2 by a constant plus a logarithm (ARGUED; coefficients not derived).
NUMERICAL: a^2 - 84 R_h^2 = 54.0, 60.5 and 65.4 at R_h = 1, 2 and 3. Leaving the coefficient of R_h^2 free over R_h = 2 to 3.25 gives 84.2 to 84.3 with a logarithm included. At R_h = 3, a/R_h is still 9.55. The limit itself is not proved.

## Method

1. Einstein-DeTurck, Newton's method, spectral collocation on 14 to 20 conforming patches. The spatial reference metric is conformally flat, with the hole at a marked point on the axis.
2. The throat is infinite. The last patch uses x = rho^gamma, where rho is the AdS2 radial coordinate and gamma is the slowest (l = 2) approach exponent:
   gamma = [sqrt(5 + 24/(1+6R^2) - 4 sqrt(1 + 24(1+3R^2)/(1+6R^2)^2)) - 1]/2.
   gamma is 1 at R_h = 0, 0.69 at 0.3, 0.12 at 1 and 0.0036 at 3. The formula is published (2210.02473); linearising my own equations gave the same numbers.
3. No condition is imposed at x = 0 apart from regularity. The unknown a is fixed by requiring the flux through the hole to be R_h sqrt(1+3R_h^2). A length rescaling is fixed by removing an l = 1 relabelling of the horizon sphere. Leaving that relabelling free instead at R_h = 2 changed a by 0.00007 on the N = 16 grid.

## Checks

**DeTurck vector.** Largest norm anywhere:

| R_h | N = 12 | 16 | 20 | 24 |
|---|---|---|---|---|
| 0.1 | 2e-2 | 2e-3 | 3e-4 | 7e-5 |
| 0.549 | 8e-3 | 9e-4 | 7e-5 | 7e-6 |
| 1.0 | 3e-2 | 2e-3 | 2e-4 | 4e-5 |
| 2 (refined corner) | 2e-2 | 3e-3 | 4e-4 | 5e-5 |
| 3 (refined corner) | - | 1e-1 | 3e-2 | 7e-3 |

**Grids for key values of a.**

| R_h | N = 12 | 16 | 20 | 24 |
|---|---|---|---|---|
| 0.1 | 7.04276 | 7.03896 | 7.03904 | 7.03903 |
| 0.4 | 7.93596 | 7.93632 | 7.93628 | 7.93629 |
| 0.549 | 8.70783 | 8.70803 | 8.70800 | 8.70800 |
| 0.663 | 9.39593 | 9.39599 | 9.39596 | 9.39596 |
| 1.0 | 11.74690 | 11.74527 | 11.74547 | 11.74545 |
| 1.284 (refined corner) | - | 13.94662 | 13.94660 | 13.94660 |
| 1.442 (refined corner) | - | 15.22382 | 15.22382 | 15.22382 |
| 2 (refined corner) | 19.91274 | 19.91241 | 19.91244 | 19.91245 |
| 3 (refined corner) | - | 28.66012 | 28.65969 | 28.65954 |

The other requested values (0.2, 0.6215, 0.642, 0.7067, 0.8621) have N = 12, 16 and 20.

**Second method: cold, non-extremal holes.** The throat is cut by a regular horizon at a finite coordinate, a is prescribed, and the area and charge are outputs. No extremal data or flux condition is used. The Poincare horizon stays at T = 0. It shares the bulk equations and patch code with the first method, so it tests the horizon treatment and the determination of a, not the equations.

| a put in | R_h from area | R_h from charge | extremal curve at that a |
|---|---|---|---|
| 7.220538 | 0.19999 | 0.19999 | 0.19998 |
| 9.395991 | 0.66300 | 0.66300 | 0.66300 |
| 11.745271 | 0.99997 | 0.99997 | 0.99998 |

A cold hole also exists at a = 6.98875, below the zero-size limit (R_h = 0.0207, against 0.0205 on the extremal curve). A second cold run, on the small side of the dip, did not converge fully.

**Published hovering-hole data.** 1412.1830 plots entropy (pi R_h^2) against a/a_star for this profile. I read about 170 points out of the figure file. Spacing and start match a = 7.08 + 0.04k if the plot was scaled with a_star = 6.970; that is my inference, as the table says 6.99. Example, a = 9.88: figure S = 1.708, mine 1.708. Agreement is about 0.0002 in S up to R_h of about 0.8, drifting to 0.3 per cent at R_h = 1.2. If the plot used 6.99 instead, the curves would differ by 0.3 per cent in a. This is the only test against a wholly separate code.

## Test charged scalar

Mass m^2 = Delta(Delta-3), D = grad - iqA. Near the horizon the l = 0 mode is stable if

m^2 x/(1+6x) + 1/4 >= q^2 x(1+3x)/(1+6x)^2, with x = R_h^2 (the AdS2 bound; exact given the horizon geometry).

- **Delta = 8, q = 8.16:** stable near the horizon for R_h < 0.1041 and R_h > 0.6842. Unstable between, which is a = 7.044 to 9.531.
- **Delta = 2, q = 2:** stable near the horizon only for R_h < 0.2516 (a < 7.363). Unstable for every larger hole.

This is necessary, not sufficient. I also computed the smallest charge q_min with a static mode anywhere outside the hole (NUMERICAL, N = 14, good to about 1 per cent):

| R_h | 0.05 | 0.1 | 0.2 | 0.4 | 0.6215 | 0.7067 | 0.8621 | 1 | 2 |
|---|---|---|---|---|---|---|---|---|---|
| q_min, Delta = 8 | 7.90 | 7.80 | 7.27 | 7.55 | 8.05 | 8.20 | 8.41 | 8.55 | 8.9 |
| q_min, Delta = 2 | 1.75 | 1.74 | 1.66 | 1.2 | 0.6 | 0.3 | unstable at any charge | same | same |

- Small holes are therefore unstable too, through a cloud outside the hole. With Delta = 8 and q = 8.16 only R_h > 0.684 passes both tests. With Delta = 2 and q = 2 no size tested passes.
- For Delta = 8 and R_h >= 0.2 the two thresholds coincide within the error.
- These are static-mode tests, not time evolutions.
- For Delta = 2 the R_h = 0.05 result gives q_min/Delta = 0.88 at a = 7.0, in line with the no-hole curve in 1709.07880 by eye.

## Limits

- R_h below 0.0078 and above 3.55 did not converge. The refined-corner grid at R_h = 3 still has a DeTurck norm of 7e-3, though a is stable to about 1 part in 10^5.
- 1709.07880 has no hovering-hole amplitudes to compare with.

## What this leaves open

- Is the dip real in an independent code, and does the sign of its linear term follow from the self-energy of a small extremal hole?
- What sets the coefficient of the logarithm at large R_h?
- What does the family with a non-zero potential difference look like?
