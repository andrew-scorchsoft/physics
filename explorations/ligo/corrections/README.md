# Are the published limits on gravity corrections strong enough to mean anything?

AI-assisted work, not checked by a physicist. December 2026. Ideas T15-25 and T15-48.

## Short answer

- **We cannot yet say whether the scalar Gauss-Bonnet ringdown limits lie inside the theory's valid range.** One reasonable causality test puts them outside by a factor of 2 to 10 in frequency. Another puts most of them inside by 2 to 9.
- **The published bound that would have settled it looks about 60 times too tight.** Nie et al. (arXiv:2410.10973) quote alpha below 1.1e-5. At their own settings we get 6.6e-4.
- **T15-48 is FALSE as worded.** At the light event's quartic limit, a 60-sun remnant still shifts by 0.013 to 0.028 per cent, not under 0.01 per cent.

## The main finding

Nie et al. ask that waves passing a black hole never arrive early by more than one wave cycle, for any frequency up to the cut-off. Their coupling is alpha = 1/(GM Lambda)^2.

The tightest bound comes from scalar waves mixing with gravitational waves. They expand the mixing to second order in alpha. That works only while alpha J is well below 1, where J = l(l+1), because the two waves see almost the same potential (they differ by 4A0/x^3). At the point that sets their bound (l about 1600), alpha J is 30.

Once the mixing beats that small difference, the time advance grows as alpha, not alpha squared.

| l | alpha J | Direct solution | Second-order formula | First-order mixing |
|---|---|---|---|---|
| 30 | 1 | -0.228 | -0.059 | -0.233 |
| 30 | 10 | -2.33 | -5.95 | -2.33 |
| 100 | 30 | -2.10 | -16.2 | -2.12 |
| 212 | 30 | -0.999 | not run | -1.001 |

Numbers are frequency times time advance. The last row is our corrected crossing point.

| Claim | Status |
|---|---|
| Their 1.1e-5 follows from the second-order formula (we get 1.13e-5) | NUMERICAL |
| That formula fails at the point that sets the bound | NUMERICAL, direct integration |
| Same settings (gamma 0.9, frequency up to Lambda, one cycle) give 6.6e-4 | NUMERICAL, two methods |
| Scalar-graviton mixing gives a delay linear in the coupling | KNOWN, Serra et al. 2205.08551, section on scalar-tensor interactions |
| The corrected bound still depends strongly on gamma: 0.08 at 0.5, 6.6e-4 at 0.9 | NUMERICAL |
| Bound with a packet narrow enough to stay under the barrier: about 0.2 to 0.4 for gamma 0.8 to 0.95 | NUMERICAL for the delay, CONJECTURE as the right criterion |

Two slips in print that do not drive this result:

- One denominator in their scalar potential should read 2(J-2)x+3. Their quoted number matches the corrected form, so their code was probably right.
- In Serra et al. the last eigenvalue looks a factor of 4 smaller than their own matrix entries imply. The entries agree with our result.

## The limits, event by event

"Cut-off over used" is the highest frequency the theory can keep, divided by the frequency the event used. Above 2 is inside, below 0.5 is outside. The two columns are the one-cycle test and the packet test, both at gamma 0.9.

| Event | Theory | Limit (km) | One cycle | Packet |
|---|---|---|---|---|
| GW230927 ringdown | sGB, axial / polar | 14.3 / 9.1 | 0.10 / 0.25 | 2.0 / 4.9 |
| GW230927 ringdown | dCS, axial / polar | 17.0 / 21.0 | 0.28 / 0.18 | 5.6 / 3.6 |
| GW250114 ringdown | dCS, axial / polar | 32.2 / 40.1 | 0.23 / 0.15 | 4.5 / 2.9 |
| GW250114 ringdown | sGB, axial / polar, our rough rescaling | 17.8 / 11.3 | 0.18 / 0.46 | 3.7 / 9.2 |
| GW230529 inspiral | sGB | 0.28 | 13 | 270 |
| GW230627 inspiral | sGB | 1.11 | 3.6 | 72 |
| GW190814 inspiral | sGB | 0.64 | 8.7 | 170 |
| GW150914 inspiral | sGB | 11.44 | 0.73 | 15 |

Sources are in `results/scalar_limits.csv`. We found no published scalar Gauss-Bonnet ringdown limit from GW250114. The dCS rows assume the same mixing strength as sGB, which we argued from the wave limit but did not integrate (CONJECTURE).

This table fixes the coupling and asks how high in frequency the theory survives. The stricter reading, Lambda set by the coupling with waves allowed up to Lambda, puts every limit outside even the corrected one-cycle bound, by 5 to 28 in length.

**Fair to the authors.** The GWTC-5 paper (2607.19293) says its mapped values "should not be interpreted as statistical constraints or exclusions". It also drops inspiral mappings that break the small-coupling condition. Nie et al. note that others have questioned infrared causality in some settings, and argue those doubts do not cover black holes. Our point is different: it is about the expansion, not the principle.

**Cubic and quartic terms.** The ringdown limits sit 5 to 6 times above the causality cap for cubic terms and near the cap for quartic ones (`results/higher_curvature_limits.csv`). Comparing events with causality caps here is KNOWN: de Rham, Tolley and Zhang (2112.05054, "Observability and Outlook") and Melville (2401.05524, observational figure).

## T15-48

- No event under 10 suns has a published quartic limit that we found. The lightest is GW230627_015337 at 14.1 suns: 18.3 km (2610.36728).
- For a 60-sun, spin 0.7 remnant that gives 0.013 to 0.028 per cent in frequency and up to 0.10 per cent in damping rate. The kill test fired: **FALSE**, by a factor of 1.3 to 3.
- But 18.3 km is 2.2 GM of the smaller black hole, so the expansion is not under control there. If the length must stay below 0.6 GM of that hole (5 km), the shift falls to about 1e-5 per cent.

## What a future event needs

If the coupling is small in units of the remnant's own size, the precision needed does not depend on mass: sigma = alpha_max^2 / c, where the ringdown shift is c times zeta and zeta = alpha^2. This is a one-line scaling result.

| Theory | Packet test: precision (rough SNR) | One-cycle test: precision |
|---|---|---|
| sGB axial | 2.3 per cent (68) | 1.4e-7 |
| sGB polar | 14 per cent (11) | 8.9e-7 |

The SNR scales from GW230927 (SNR 20, width 0.077).

## Limits of this work

- **The biggest gap is the choice of test.** The delay grows without limit as gamma nears 1, so a one-cycle bound at fixed gamma is a convention. Our packet test is one alternative, not a derived theorem.
- The published limits have alpha of 0.1 to 0.5 and use low l. Our delay formula is for high l and small alpha, so the event table is an estimate.
- The direct runs keep mixing at first order in alpha. Second-order terms should be smaller by about alpha, but we did not include them.
- Black holes do not spin here.
- No fresh agent has refereed the main finding. That must happen before anyone writes to the authors.

## Worth a paper?

A short comment or note, yes, if an independent check agrees. The point is narrow: a published bound uses an expansion outside its range, and the corrected value is weaker. The event comparison alone is not a paper.

We found no earlier example of this correction. We searched arXiv and the web on 26 December 2026 for infrared causality, scalar Gauss-Bonnet time delay, eikonal mixing, comments and errata on 2410.10973.

## Check it

`python3 scripts/verify.py` takes about 40 seconds and needs numpy and scipy. `scripts/sgb_delay.py` holds the potentials and `scripts/coupled.py` the direct integration.
